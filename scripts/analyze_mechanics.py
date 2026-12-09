"""Validate archived production output and export effective mechanical properties."""
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import yaml

ROOT = Path(__file__).resolve().parents[1]
FIELDS = "step atoms temp pe etotal pxx pyy pzz lx ly lz vol density".split()
COLORS = {"bulk": "#203a5d", "gyroid_80": "#087e83", "gyroid_20": "#ba501d"}


def read_log(path):
    stages = {}
    reference = None
    in_table = False
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields[:1] == ["STAGE"]:
            stage = fields[1]
            stages[stage] = []
        elif fields[:1] == ["REFERENCE"]:
            reference = np.array(fields[1:], dtype=float)
        elif fields[:2] == ["Step", "Atoms"]:
            in_table = True
        elif in_table:
            if len(fields) == len(FIELDS) and fields[0].isdigit():
                stages[stage].append([float(value) for value in fields])
            else:
                in_table = False
    return {key: np.array(rows).T for key, rows in stages.items() if rows}, reference


def read_frames(path, expected_steps, count, species):
    initial = None
    steps = []
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.strip() != "ITEM: TIMESTEP":
                raise ValueError(f"Invalid trajectory header in {path}")
            step = int(next(stream))
            steps.append(step)
            if next(stream).strip() != "ITEM: NUMBER OF ATOMS" or int(next(stream)) != count:
                raise ValueError(f"Unexpected atom count in {path}, step {step}")
            if next(stream).strip() != "ITEM: BOX BOUNDS pp pp pp":
                raise ValueError(f"Unexpected boundary in {path}")
            bounds = np.array([next(stream).split() for _ in range(3)], dtype=float)
            if next(stream).strip() != "ITEM: ATOMS id type x y z":
                raise ValueError(f"Unexpected trajectory columns in {path}")
            atoms = np.array([next(stream).split() for _ in range(count)], dtype=float)
            if not np.isfinite(atoms).all() or not np.array_equal(atoms[:, 0], np.arange(1, count + 1)):
                raise ValueError(f"Invalid atom records in {path}, step {step}")
            if not np.array_equal(atoms[:, 1], species):
                raise ValueError(f"Unexpected atom types in {path}, step {step}")
            if step == 0:
                initial = atoms[:, 2:] - bounds[:, 0], np.diff(bounds, axis=1).ravel()
    if steps != expected_steps:
        raise ValueError(f"Unexpected trajectory steps in {path}: {steps}")
    return initial


def spatial_geometry(positions, box):
    tree = cKDTree(positions % box, boxsize=box)
    pairs = tree.query_pairs(3.0, output_type="ndarray")
    adjacency = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(positions), len(positions)))
    _, labels = connected_components(adjacency, directed=False)
    grid = (np.indices((32, 32, 32)).reshape(3, -1).T + .5) / 32 * box
    distances = tree.query(grid)[0]
    return np.bincount(labels).max() / len(positions), distances


def geometry(positions, box):
    largest, distances = spatial_geometry(positions, box)
    return largest, np.mean(distances > 4), distances.max()


def properties(strain, stress):
    elastic_limit = .02
    elastic = strain <= elastic_limit + 1e-9
    slope, intercept = np.polyfit(strain[elastic], stress[elastic], 1)
    observed = stress[elastic]
    variance = np.sum((observed - observed.mean()) ** 2)
    r2 = 1 - np.sum((observed - (slope * strain[elastic] + intercept)) ** 2) / variance if variance else 0
    modulus = slope if slope > 0 and r2 >= .90 else None
    peak = int(np.argmax(stress))
    uts = float(stress[peak])
    yield_stress = None
    if modulus is not None:
        smoothed = np.convolve(stress, np.ones(5) / 5, mode="valid")
        center = strain[2:-2]
        gap = smoothed - (intercept + slope * (center - .002))
        for index in range(1, len(gap) - 2):
            if center[index - 1] < elastic_limit - 1e-9 or center[index] > strain[peak]:
                continue
            if gap[index - 1] > 0 and np.all(gap[index:index + 3] <= 0):
                fraction = gap[index - 1] / (gap[index - 1] - gap[index])
                crossing = center[index - 1] + fraction * (center[index] - center[index - 1])
                offset_stress = float(intercept + slope * (crossing - .002))
                yield_stress = offset_stress if offset_stress > 0 else None
                break
    limits = np.array([.20, .25])
    interior = (strain > limits[0]) & (strain < limits[1])
    flow = np.trapezoid(
        np.r_[np.interp(limits[0], strain, stress), stress[interior], np.interp(limits[1], strain, stress)],
        np.r_[limits[0], strain[interior], limits[1]],
    ) / .05
    softening = 100 * (uts - flow) / uts if uts > 0 and strain[peak] < .20 else None
    return dict(young_gpa=modulus, elastic_r2=r2, yield_gpa=yield_stress,
                uts_gpa=uts, observed_peak_gpa=uts, observed_peak_strain=strain[peak],
                flow_gpa=flow, softening_pct=softening)


def write_csv(path, headings, rows):
    with path.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(headings)
        writer.writerows(["N/A" if value is None else value for value in row] for row in rows)


def save_figure(figures, name, xlabel, ylabel, plot):
    fig, axis = plt.subplots(figsize=(7, 4.4), layout="constrained")
    plot(axis)
    axis.set(xlabel=xlabel, ylabel=ylabel)
    axis.grid(alpha=.25)
    if axis.get_legend_handles_labels()[0]:
        axis.legend(loc="best")
    fig.savefig(figures / f"{name}.png", dpi=160)
    plt.close(fig)


def validate_stages(stages, ref, count, stage_lengths, interval, name):
    if ref is None or not np.isfinite(ref).all() or np.any(ref <= 0):
        raise ValueError(f"Invalid reference for {name}")
    for stage in ("MINIMIZE", *stage_lengths):
        values = stages[stage]
        if not np.isfinite(values).all() or np.any(values[1] != count):
            raise ValueError(f"Invalid {stage} thermo for {name}")
        if stage in stage_lengths:
            start = int(values[0, 0])
            end = start + stage_lengths[stage]
            expected = [start, *range((start // interval + 1) * interval, end, interval), end]
            if not np.array_equal(values[0], expected):
                raise ValueError(f"Missing {stage} samples for {name}")


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    models = json.loads((ROOT / "results/models.json").read_text())
    csv_dir, figures = ROOT / "results/csv", ROOT / "figures"
    for folder in (csv_dir, figures):
        folder.mkdir(parents=True, exist_ok=True)
    curves, metrics, checks = {}, {}, {}
    for name, model in models.items():
        stages, ref = read_log(ROOT / f"results/logs/{name}.log")
        count = model["atoms"]
        stage_lengths = {"NVT": config["nvt_steps"], "NPT": config["npt_steps"],
                         "TENSILE": config["tensile_steps"]}
        validate_stages(stages, ref, count, stage_lengths, config["thermo_every"], name)
        tensile = stages["TENSILE"]
        if not np.allclose(tensile[8:11, 0], ref, rtol=1e-10):
            raise ValueError(f"Tensile origin does not match equilibrated box for {name}")
        strain = (tensile[10] - ref[2]) / ref[2]
        target = tensile[0] * config["timestep_ps"] * config["strain_rate_per_ps"]
        np.testing.assert_allclose(strain, target, atol=1e-9, rtol=0)
        stress = -tensile[7] / 10000
        curves[name] = strain, stress
        metrics[name] = properties(strain, stress)

        expected_frames = list(range(0, config["tensile_steps"] + 1, config["trajectory_every"]))
        original = np.loadtxt((ROOT / f"models/{name}.data").read_text().split("Atoms # atomic")[1].splitlines())
        positions, box = read_frames(
            ROOT / f"results/trajectories/{name}.lammpstrj.gz", expected_frames, count, original[:, 1]
        )
        np.testing.assert_allclose(box, ref, atol=1e-9, rtol=0)
        original_box = np.full(3, model["box_angstrom"])
        largest0, void0, pore0 = geometry(original[:, 2:], original_box)
        largest1, void1, pore1 = geometry(positions, box)
        tail = stages["NPT"][:, stages["NPT"][0] >= stages["NPT"][0, -1] - 500]
        checks[name] = dict(
            atoms=count, frames=len(expected_frames), min_iterations=int(stages["MINIMIZE"][0, -1]),
            initial_pe_ev=stages["MINIMIZE"][3, 0], minimized_pe_ev=stages["MINIMIZE"][3, -1],
            nvt_final_k=stages["NVT"][2, -1], npt_tail_mean_k=tail[2].mean(),
            npt_tail_mean_pressure_bar=tail[5:8].mean(), npt_tail_volume_cv=tail[11].std() / tail[11].mean(),
            lx0_a=ref[0], ly0_a=ref[1], lz0_a=ref[2],
            density_before_g_cm3=stages["MINIMIZE"][12, 0], density_after_g_cm3=tensile[12, 0],
            volume_ratio=box.prod() / original_box.prod(), connected_fraction_before=largest0,
            connected_fraction_after=largest1, void_fraction_before=void0,
            void_fraction_after=void1, max_void_distance_before_a=pore0, max_void_distance_after_a=pore1,
            tension_mean_pxx_bar=tensile[5].mean(), tension_mean_pyy_bar=tensile[6].mean(),
        )
        write_csv(csv_dir / f"{name}_thermo.csv", ["stage", *FIELDS],
                  ([stage, *row] for stage, data in stages.items() for row in data.T))
        write_csv(csv_dir / f"{name}_stress_strain.csv", ["step", "engineering_strain", "stress_gpa"],
                  zip(tensile[0].astype(int), strain, stress))

    bulk = checks["bulk"]
    for name, check in checks.items():
        for phase in ("before", "after"):
            key = f"density_{phase}_g_cm3"
            check[f"relative_density_{phase}"] = check[key] / bulk[key]
        check["geometry_status"] = (
            "changed substantially" if check["connected_fraction_after"] < .99
            or check["volume_ratio"] < .75
            or (check["void_fraction_before"] > .001
                and check["void_fraction_after"] < .5 * check["void_fraction_before"])
            else "connected; pore-loss screen passed"
        )
        if check["geometry_status"] == "changed substantially":
            for key in ("young_gpa", "yield_gpa", "uts_gpa", "flow_gpa", "softening_pct"):
                metrics[name][key] = None

    bulk_modulus = metrics["bulk"]["young_gpa"]
    for name, row in metrics.items():
        rho = checks[name]["relative_density_after"]
        row.update(relative_density_before=checks[name]["relative_density_before"],
                   relative_density_after=rho, density_squared=rho**2,
                   normalized_young=row["young_gpa"] / bulk_modulus
                   if bulk_modulus and row["young_gpa"] is not None else None)
    for filename, table in [("stability", checks), ("mechanical_properties", metrics)]:
        headings = list(next(iter(table.values())))
        write_csv(csv_dir / f"{filename}.csv", ["model", *headings],
                  ([name, *(row[key] for key in headings)] for name, row in table.items()))

    density_grid = np.linspace(0, max(1, *(row["relative_density_after"] for row in metrics.values())), 200)
    write_csv(csv_dir / "gibson_ashby_reference.csv", ["relative_density", "density_squared"],
              zip(density_grid, density_grid**2))

    def stress_curves(axis):
        for name, (strain, stress) in curves.items():
            changed = checks[name]["geometry_status"] == "changed substantially"
            label = f"{name} (changed geometry)" if changed else name
            axis.plot(strain, stress, label=label, color=COLORS[name], linewidth=1.3,
                      linestyle="--" if changed else "-")

    def points(axis, key, *, categorical=False):
        unavailable = []
        for index, (name, row) in enumerate(metrics.items()):
            value = row[key]
            x = index if categorical else row["relative_density_after"]
            if value is not None:
                axis.scatter(x, value, color=COLORS[name], label=name, s=55, zorder=3)
            elif categorical:
                axis.text(x, .05, "N/A", transform=axis.get_xaxis_transform(), ha="center")
            else:
                unavailable.append(name)
        if unavailable:
            axis.text(.02, .97, "N/A: " + ", ".join(unavailable), transform=axis.transAxes, va="top")
        if categorical:
            axis.set_xticks(range(len(metrics)), list(metrics))

    def normalized(axis):
        axis.plot(density_grid, density_grid**2, "--", color="#555555", label="Density-squared reference")
        points(axis, "normalized_young")

    save_figure(figures, "stress_strain", "Engineering strain (Å/Å)", "Effective tensile stress (GPa)", stress_curves)
    save_figure(figures, "young_modulus", "Equilibrated relative density", "Young’s modulus (GPa)",
                lambda axis: points(axis, "young_gpa"))
    save_figure(figures, "ultimate_strength", "Equilibrated relative density", "Ultimate tensile strength (GPa)",
                lambda axis: points(axis, "uts_gpa"))
    save_figure(figures, "strain_softening", "Model", "Strain softening (%)",
                lambda axis: points(axis, "softening_pct", categorical=True))
    save_figure(figures, "gibson_ashby", "Equilibrated relative density", "Normalized Young’s modulus",
                normalized)


if __name__ == "__main__":
    main()
