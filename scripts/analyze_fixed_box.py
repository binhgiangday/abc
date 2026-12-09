"""Compare fixed-box gyroids with the archived pressure-controlled runs."""
import csv
import json

import numpy as np
import yaml

from analyze_mechanics import (
    COLORS, FIELDS, ROOT, properties, read_frames, read_log, save_figure,
    spatial_geometry, validate_stages, write_csv,
)

FIXED = "fixed x/y strain (NVT)"
PRESSURE = "zero x/y pressure target (NPT)"
GYROIDS = ("gyroid_80", "gyroid_20")


def read_table(path):
    with path.open(newline="") as stream:
        return {row["model"]: row for row in csv.DictReader(stream)}


def summarize_geometry(connected, distances, initial_distances):
    initial_mask = initial_distances > 2.5
    mask = distances > 2.5
    union = np.count_nonzero(mask | initial_mask)
    return {
        "connected_fraction": connected,
        "void_fraction_gt_2_5_a": mask.mean(),
        "void_fraction_gt_4_a": np.mean(distances > 4),
        "max_void_distance_a": distances.max(),
        "void_overlap_jaccard_gt_2_5_a": np.count_nonzero(mask & initial_mask)
        / union if union else None,
    }


def write_records(path, rows):
    headings = list(rows[0])
    write_csv(path, headings, ([row[key] for key in headings] for row in rows))


def mechanics_row(model, protocol, condition, source, status, observed=None):
    observed = source if observed is None else observed
    return {
        "model": model, "equilibration": protocol, "transverse_tension": condition,
        "geometry_assessment": status,
        "initial_axial_slope_gpa": source["young_gpa"],
        "elastic_r2": source["elastic_r2"],
        "offset_yield_gpa": source["yield_gpa"],
        "uts_gpa": source["uts_gpa"],
        "flow_gpa": source["flow_gpa"],
        "post_peak_softening_pct": source["softening_pct"],
        "observed_peak_gpa": source["observed_peak_gpa"],
        "observed_peak_strain": source["observed_peak_strain"],
        "observed_flow_gpa": observed["flow_gpa"],
        "observed_post_peak_softening_pct": observed["softening_pct"],
    }


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    models = json.loads((ROOT / "results/models.json").read_text())
    results = ROOT / "results"
    archived = read_table(results / "csv/mechanical_properties.csv")
    old_checks = read_table(results / "csv/stability.csv")
    fixed = results / "fixed_box"
    csv_dir, figures = fixed / "csv", fixed / "figures"
    for folder in (csv_dir, figures):
        folder.mkdir(parents=True, exist_ok=True)

    baseline_density = float(old_checks["bulk"]["density_before_g_cm3"])
    mechanics = [mechanics_row("bulk", "NVT + NPT", PRESSURE, archived["bulk"],
                               old_checks["bulk"]["geometry_status"])]
    diagnostics, curves = [], {}
    steps = list(range(0, config["tensile_steps"] + 1, config["trajectory_every"]))
    for name in GYROIDS:
        model = models[name]
        count = model["atoms"]
        path = ROOT / "models" / f"{name}.data"
        original = np.loadtxt(path.read_text().split("Atoms # atomic")[1].splitlines())
        initial_box = np.full(3, model["box_angstrom"])
        initial_connected, initial_distances = spatial_geometry(original[:, 2:], initial_box)
        initial_geometry = summarize_geometry(initial_connected, initial_distances, initial_distances)
        initial_density = float(old_checks[name]["density_before_g_cm3"])
        diagnostics.append({
            "model": name, "state": "initial", **initial_geometry,
            "lx_a": initial_box[0], "ly_a": initial_box[1], "lz_a": initial_box[2],
            "volume_ratio": 1.0, "density_g_cm3": initial_density,
            "relative_density_initial_bulk": initial_density / baseline_density,
        })
        for protocol, condition, directory in [
            ("NVT + NPT", PRESSURE, results),
            ("3000-step NVT", FIXED, fixed),
        ]:
            log_path = directory / "logs" / f"{name}.log"
            stages, ref = read_log(log_path)
            archive = directory / "trajectories" / f"{name}.lammpstrj.gz"
            positions, box = read_frames(archive, steps, count, original[:, 1])
            np.testing.assert_allclose(box, ref, atol=1e-9, rtol=0)
            geometry = summarize_geometry(*spatial_geometry(positions, box), initial_distances)
            volume_ratio = box.prod() / initial_box.prod()
            tensile = stages["TENSILE"]
            density = tensile[12, 0]
            diagnostics.append({
                "model": name, "state": protocol, **geometry,
                "lx_a": box[0], "ly_a": box[1], "lz_a": box[2],
                "volume_ratio": volume_ratio, "density_g_cm3": density,
                "relative_density_initial_bulk": density / baseline_density,
            })
            equilibrium = stages["NPT" if directory == results else "NVT"]
            tail = equilibrium[:, equilibrium[0] >= equilibrium[0, -1] - 500]
            diagnostics[-1].update({
                "tail_mean_temp_k": tail[2].mean(), "tail_sd_temp_k": tail[2].std(),
                "tail_mean_pxx_bar": tail[5].mean(), "tail_mean_pyy_bar": tail[6].mean(),
                "tail_mean_pzz_bar": tail[7].mean(), "step0_temp_k": tensile[2, 0],
                "step0_pxx_bar": tensile[5, 0], "step0_pyy_bar": tensile[6, 0],
                "step0_pzz_bar": tensile[7, 0],
                "tensile_mean_pxx_bar": tensile[5].mean(), "tensile_mean_pyy_bar": tensile[6].mean(),
                "min_iterations": int(stages["MINIMIZE"][0, -1]),
                "minimized_pe_ev": stages["MINIMIZE"][3, -1], "frames": len(steps),
            })
            if directory == results:
                mechanics.append(mechanics_row(name, protocol, condition, archived[name],
                                               old_checks[name]["geometry_status"]))
                continue

            stage_lengths = {"NVT": config["fixed_box_nvt_steps"], "TENSILE": config["tensile_steps"]}
            if set(stages) != {"MINIMIZE", *stage_lengths}:
                raise ValueError(f"Unexpected fixed-box stages in {log_path}")
            validate_stages(stages, ref, count, stage_lengths, config["thermo_every"], name)
            for stage in ("MINIMIZE", "NVT"):
                np.testing.assert_allclose(stages[stage][8:11].T,
                                           np.broadcast_to(initial_box, (stages[stage].shape[1], 3)),
                                           atol=1e-9, rtol=0)
            np.testing.assert_allclose(tensile[8:10], np.broadcast_to(ref[:2, None], tensile[8:10].shape),
                                       atol=1e-9, rtol=0)
            strain = (tensile[10] - ref[2]) / ref[2]
            expected = tensile[0] * config["timestep_ps"] * config["strain_rate_per_ps"]
            np.testing.assert_allclose(strain, expected, atol=1e-9, rtol=0)
            stress = -tensile[7] / 10000
            curves[name] = strain, stress
            response = properties(strain, stress)
            changed = (geometry["connected_fraction"] < .99
                       or geometry["max_void_distance_a"] > 1.5 * initial_geometry["max_void_distance_a"]
                       or (geometry["void_overlap_jaccard_gt_2_5_a"] is not None
                           and geometry["void_overlap_jaccard_gt_2_5_a"] < .5)
                       or (initial_geometry["void_fraction_gt_4_a"] > .001
                           and geometry["void_fraction_gt_4_a"] < .5 * initial_geometry["void_fraction_gt_4_a"]))
            status = "substantial pore or connectivity change" if changed else "geometry screen passed"
            observed = response.copy()
            if changed:
                for key in ("young_gpa", "yield_gpa", "uts_gpa", "flow_gpa", "softening_pct"):
                    response[key] = None
            mechanics.append(mechanics_row(name, protocol, condition, response, status, observed))
            write_csv(csv_dir / f"{name}_thermo.csv", ["stage", *FIELDS],
                      ([stage, *row] for stage, values in stages.items() for row in values.T))
            write_csv(csv_dir / f"{name}_stress_strain.csv", ["step", "engineering_strain", "stress_gpa"],
                      zip(tensile[0].astype(int), strain, stress))

    headings = list(dict.fromkeys(key for row in diagnostics for key in row))
    write_csv(csv_dir / "geometry_comparison.csv", headings,
              ([row.get(key) for key in headings] for row in diagnostics))
    write_records(csv_dir / "mechanical_comparison.csv", mechanics)

    def compare(axis):
        for name in ("bulk", *GYROIDS):
            old = np.loadtxt(results / "csv" / f"{name}_stress_strain.csv", delimiter=",", skiprows=1)
            axis.plot(old[:, 1], old[:, 2], color=COLORS[name], linestyle="--",
                      label=f"{name}, pressure target x/y")
            if name in GYROIDS:
                axis.plot(*curves[name], color=COLORS[name], label=f"{name}, fixed x/y")
        axis.axhline(0, color="#666666", linewidth=.6)

    save_figure(figures, "stress_strain_comparison", "Engineering strain (Å/Å)",
                "Effective axial stress (GPa)", compare)


if __name__ == "__main__":
    main()
