"""Compare matched porous Cu–Ni models at identical loading."""
import argparse
import json

import numpy as np
import yaml
from scipy.spatial import cKDTree

from analyze_mechanics import FIELDS, ROOT, plt, properties, read_log, validate_stages
from analyze_mechanics import write_csv
from analyze_microstructure import collect

MODELS = ("gyroid_80", "gyroid_20")
COLORS = {"sheet": "#39658c", "network": "#b74828", "stochastic": "#237c64"}


def spanning_axes(positions, box, cutoff=3.0):
    """Find directions wound by periodic cycles in the largest solid component."""
    positions = positions % box
    pairs = cKDTree(positions, boxsize=box).query_pairs(cutoff, output_type="ndarray")
    shifts = -np.rint((positions[pairs[:, 1]] - positions[pairs[:, 0]]) / box).astype(int)
    neighbors = [[] for _ in positions]
    for (a, b), shift in zip(pairs, shifts):
        neighbors[a].append((b, shift))
        neighbors[b].append((a, -shift))
    images = np.zeros((len(positions), 3), dtype=int)
    visited = np.zeros(len(positions), dtype=bool)
    largest = 0
    wraps = np.zeros(3, dtype=bool)
    for start in np.flatnonzero(~visited):
        if visited[start]:
            continue
        visited[start] = True
        pending = [start]
        size = 0
        component_wraps = np.zeros(3, dtype=bool)
        while pending:
            a = pending.pop()
            size += 1
            for b, shift in neighbors[a]:
                image = images[a] + shift
                if visited[b]:
                    component_wraps |= image != images[b]
                else:
                    visited[b] = True
                    images[b] = image
                    pending.append(b)
        if size > largest:
            largest, wraps = size, component_wraps
    return "".join(axis for axis, spans in zip("xyz", wraps) if spans) or "none"


def save_table(path, rows):
    fields = list(rows[0])
    write_csv(path, fields, ([row[field] for field in fields] for row in rows))


def read_protocol(directory, name, config, source):
    stages, ref = read_log(directory / "logs" / f"{name}.log")
    lengths = {"NVT": config["fixed_box_nvt_steps"], "TENSILE": config["tensile_steps"]}
    if set(stages) != {"MINIMIZE", *lengths}:
        raise ValueError(f"Unexpected stages for {directory.name}/{name}")
    validate_stages(stages, ref, source["atoms"], lengths, config["thermo_every"], name)
    np.testing.assert_allclose(ref, source["box_angstrom"], rtol=0, atol=1e-9)
    for stage in ("MINIMIZE", "NVT"):
        np.testing.assert_allclose(stages[stage][8:11].T,
                                   np.tile(ref, (stages[stage].shape[1], 1)), rtol=0, atol=1e-9)
    tensile = stages["TENSILE"]
    np.testing.assert_allclose(tensile[8:10].T, np.tile(ref[:2], (tensile.shape[1], 1)),
                               rtol=0, atol=1e-9)
    strain = (tensile[10] - ref[2]) / ref[2]
    expected = tensile[0] * config["timestep_ps"] * config["strain_rate_per_ps"]
    np.testing.assert_allclose(strain, expected, rtol=0, atol=1e-9)
    return stages, strain, -tensile[7] / 1e4


def plot_comparison(output, collected, topologies):
    fig, axes = plt.subplots(4, 2, figsize=(11, 10), sharex=True, layout="constrained")
    for column, name in enumerate(MODELS):
        axes[0, column].set_title(name.replace("gyroid_", "") + "% relative density")
        for topology in topologies:
            frames, _, initial, stress = collected[name, topology]
            x = [row["strain"] for row in frames]
            color = COLORS[topology]
            axes[0, column].plot(stress[:, 1], stress[:, 2], label=topology, color=color)
            axes[1, column].plot(x, [100 * row["void_fraction_gt_4_a"] for row in frames], color=color)
            axes[1, column].scatter(0, 100 * initial["void_fraction_gt_4_a"], color=color,
                                    marker="x", zorder=3)
            axes[2, column].plot(x, [100 * row["cna_fcc_atoms"] / row["atoms"] for row in frames],
                                 color=color)
            axes[3, column].plot(x, [row["dxa_total_length_a"] for row in frames], color=color)
        axes[0, column].legend()
        axes[3, column].set_ylim(bottom=0)
        axes[3, column].set_xlabel("Engineering strain (Å/Å)")
        for axis in axes[:, column]:
            axis.grid(alpha=.23)
    for axis, label in zip(axes[:, 0], ("Axial stress (GPa)", "Grid points >4 Å (%)",
                                       "FCC by CNA (%)", "Detected DXA length (Å)")):
        axis.set_ylabel(label)
    fig.suptitle("Matched porous Cu–Ni models · fixed transverse dimensions")
    fig.savefig(output / "comparison.png", dpi=150)
    plt.close(fig)


def plot_geometry(output, collected, topologies):
    fig, axes = plt.subplots(4, 3, figsize=(11, 12), subplot_kw={"projection": "3d"})
    fig.subplots_adjust(top=.94, bottom=.02, hspace=.15, wspace=.05)
    for row, (name, topology) in enumerate((name, kind) for name in MODELS for kind in topologies):
        snapshots = collected[name, topology][1]
        box_limit = snapshots[-1][2]
        for column, (axis, index) in enumerate(zip(axes[row], (0, 1, -1))):
            _, positions, _, _, _ = snapshots[index]
            axis.scatter(*positions.T, s=2, linewidths=0, color=COLORS[topology],
                         alpha=.65, depthshade=False)
            axis.set(xlim=(0, box_limit[0]), ylim=(0, box_limit[1]), zlim=(0, box_limit[2]),
                     xticks=[], yticks=[], zticks=[])
            axis.set_box_aspect(tuple(box_limit))
            axis.view_init(elev=22, azim=35)
            if row == 0:
                axis.set_title(("As generated", "After NVT", "25% strain")[column])
            if column == 0:
                axis.text2D(0, .91, f"{name[-2:]}% · {topology}", transform=axis.transAxes)
    fig.savefig(output / "geometry.png", dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stochastic-porous", action="store_true",
                        help="Compare network gyroids and stochastic porous structures")
    args = parser.parse_args()
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    results = ROOT / "results"
    datasets = {
        "sheet": (results / "fixed_box", ROOT / "models", results / "models.json"),
        "network": (results / "network_gyroid", ROOT / "models/network_gyroid",
                    results / "network_gyroid/models.json"),
        "stochastic": (results / "stochastic_porous", ROOT / "models/stochastic_porous",
                       results / "stochastic_porous/models.json"),
    }
    topologies = ("network", "stochastic") if args.stochastic_porous else ("sheet", "network")
    control_topology, candidate = topologies
    output = datasets[candidate][0]
    csv_dir = output / "csv"
    csv_dir.mkdir(exist_ok=True)
    manifests = {topology: json.loads(datasets[topology][2].read_text()) for topology in topologies}
    collected, summary, geometry, all_frames = {}, [], [], []
    for name in MODELS:
        for topology in topologies:
            directory, model_dir, _ = datasets[topology]
            source = manifests[topology][name]
            control = manifests[control_topology][name]
            for key in ("atoms", "Cu", "Ni", "relative_density", "box_angstrom"):
                np.testing.assert_allclose(source[key], control[key], atol=1e-9, rtol=0)
            stages, strain, stress = read_protocol(directory, name, config, source)
            tensile = stages["TENSILE"]
            if topology == candidate:
                write_csv(csv_dir / f"{name}_stress_strain.csv", ["step", "engineering_strain", "stress_gpa"],
                          zip(tensile[0].astype(int), strain, stress))
                write_csv(csv_dir / f"{name}_thermo.csv", ["stage", *FIELDS],
                          ([stage, *row] for stage, data in stages.items() for row in data.T))
            frames, snapshots, initial, raw_stress = collect(name, config, source, directory,
                                                            model_dir=model_dir)
            np.testing.assert_allclose(raw_stress[:, 1:], np.column_stack((strain, stress)), atol=1e-9, rtol=0)
            collected[name, topology] = frames, snapshots, initial, raw_stress
            all_frames.extend({"topology": topology, **frame} for frame in frames)
            stage_names = ("as_generated", "after_nvt", "at_25_percent")
            metrics = (initial, frames[0], frames[-1])
            wrap = []
            for stage, frame, snapshot in zip(stage_names, metrics, (snapshots[0], snapshots[1], snapshots[-1])):
                span = spanning_axes(snapshot[1], snapshot[2])
                wrap.append(span)
                geometry.append({
                    "model": name, "topology": topology, "stage": stage,
                    "connected_fraction": frame["connected_fraction"], "spanning_axes": span,
                    "void_fraction_gt_4_a": frame["void_fraction_gt_4_a"],
                    "max_void_distance_a": frame["max_void_distance_a"],
                    "fcc_fraction": frame["cna_fcc_atoms"] / source["atoms"] if stage != "as_generated" else None,
                })
            nvt = stages["NVT"]
            tail = nvt[:, nvt[0] >= nvt[0, -1] - 500]
            response = properties(strain, stress)
            summary.append({
                "model": name, "topology": topology, "relative_density": source["relative_density"],
                "atoms": source["atoms"], "frames": len(frames),
                "min_iterations": int(stages["MINIMIZE"][0, -1]),
                "nvt_tail_mean_k": tail[2].mean(),
                "residual_axial_stress_gpa": stress[0], "spanning_axes_after_nvt": wrap[1],
                "apparent_axial_slope_gpa": response["young_gpa"], "elastic_r2": response["elastic_r2"],
                "offset_yield_gpa": response["yield_gpa"],
                "observed_peak_gpa": response["observed_peak_gpa"],
                "peak_strain": response["observed_peak_strain"], "flow_gpa": response["flow_gpa"],
                "post_peak_softening_pct": response["softening_pct"],
                "frames_with_dxa_lines": sum(frame["dxa_line_count"] > 0 for frame in frames),
                "max_detected_dxa_length_a": max(frame["dxa_total_length_a"] for frame in frames),
            })
    save_table(csv_dir / "comparison.csv", summary)
    save_table(csv_dir / "geometry.csv", geometry)
    save_table(csv_dir / "frames.csv", all_frames)
    plot_comparison(output, collected, topologies)
    plot_geometry(output, collected, topologies)
    print(f"Compared {len(all_frames)} frames across {len(summary)} trajectories")


if __name__ == "__main__":
    main()
