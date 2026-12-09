"""Analyze the two archived fixed-box gyroids without running LAMMPS."""
import json
from itertools import product

import numpy as np
import yaml

from analyze_mechanics import ROOT, plt, spatial_geometry, write_csv
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from ovito.io import import_file
from ovito.modifiers import (
    CommonNeighborAnalysisModifier,
    DislocationAnalysisModifier,
    IdentifyFCCPlanarFaultsModifier,
    PolyhedralTemplateMatchingModifier,
)

MODELS = ("gyroid_80", "gyroid_20")
CNA = ("other", "fcc", "hcp", "bcc", "ico")
PLANAR = ("non_hcp", "indeterminate", "intrinsic", "twin", "multilayer")
BURGERS = {
    "shockley": "1/6<112>", "perfect": "1/2<110>", "stair_rod": "1/6<110>",
    "hirth": "1/3<100>", "frank": "1/3<111>", "other": "other",
}
COLORS = ("#7c8691", "#27738a", "#e98931", "#8b5fa5", "#31a082")


def count_types(values, classes, prefix):
    values = np.asarray(values)
    if not np.isin(values, np.arange(len(classes))).all():
        raise ValueError(f"Unexpected {prefix} classification")
    return {f"{prefix}_{kind}_atoms": int(np.count_nonzero(values == index))
            for index, kind in enumerate(classes)}


def collect(model, config, source, fixed, *, model_dir=ROOT / "models"):
    archive = fixed / "trajectories" / f"{model}.lammpstrj.gz"
    cna = import_file(archive, sort_particles=True)
    planar = import_file(archive, sort_particles=True)
    dxa = import_file(archive, sort_particles=True)
    cna.modifiers.append(CommonNeighborAnalysisModifier(
        mode=CommonNeighborAnalysisModifier.Mode.AdaptiveCutoff
    ))
    planar.modifiers.append(PolyhedralTemplateMatchingModifier(output_orientation=True))
    planar.modifiers.append(IdentifyFCCPlanarFaultsModifier())
    dxa.modifiers.append(DislocationAnalysisModifier(
        input_crystal_structure=DislocationAnalysisModifier.Lattice.FCC
    ))

    original = np.loadtxt((model_dir / f"{model}.data").read_text()
                          .split("Atoms # atomic")[1].splitlines())
    reference = np.full(3, source["box_angstrom"])
    count = source["atoms"]
    raw_stress = np.loadtxt(fixed / "csv" / f"{model}_stress_strain.csv", delimiter=",", skiprows=1)
    peak_strain = raw_stress[np.argmax(raw_stress[:, 2]), 1]
    steps = list(range(0, config["tensile_steps"] + 1, config["trajectory_every"]))
    if cna.num_frames != len(steps):
        raise ValueError(f"Unexpected number of frames for {model}")
    expected_strain = np.array(steps) * config["timestep_ps"] * config["strain_rate_per_ps"]
    peak_frame = int(np.argmin(np.abs(expected_strain - peak_strain)))
    selected = {0, peak_frame - 1, peak_frame, peak_frame + 1, len(steps) - 1}

    connected, distances = spatial_geometry(original[:, 2:], reference)
    initial = {"connected_fraction": connected, "void_fraction_gt_4_a": np.mean(distances > 4),
               "max_void_distance_a": distances.max()}
    initial_mask = distances > 4
    rows, snapshots = [], []
    snapshots.append(("As generated", original[:, 2:], reference, np.full(count, -1), []))
    for frame, step in enumerate(steps):
        data = cna.compute(frame)
        faults = planar.compute(frame)
        lines = dxa.compute(frame)
        for computed in (data, faults, lines):
            if (computed.attributes["Timestep"] != step or computed.particles.count != count
                    or not all(computed.cell.pbc)
                    or not np.array_equal(computed.particles["Particle Identifier"], original[:, 0])
                    or not np.array_equal(computed.particles["Particle Type"], original[:, 1])):
                raise ValueError(f"{model}, step {step}: unexpected atoms or trajectory metadata")
        cell = np.asarray(data.cell)
        box = cell[:, :3].diagonal()
        np.testing.assert_allclose(cell[:, :3], np.diag(box), atol=1e-9, rtol=0)
        np.testing.assert_allclose(box[:2], reference[:2], atol=1e-9, rtol=0)
        strain = (box[2] - reference[2]) / reference[2]
        np.testing.assert_allclose(strain, expected_strain[frame], atol=1e-9, rtol=0)
        positions = (np.asarray(data.particles.positions) - cell[:, 3]) % box
        kinds = np.asarray(data.particles["Structure Type"])
        largest, distances = spatial_geometry(positions, box)
        mask = distances > 4
        union = np.count_nonzero(mask | initial_mask)
        length = lines.attributes["DislocationAnalysis.total_line_length"]
        lengths = {f"dxa_{kind}_length_a": lines.attributes[f"DislocationAnalysis.length.{tag}"]
                   for kind, tag in BURGERS.items()}
        np.testing.assert_allclose(sum(lengths.values()), length, atol=1e-7)
        rows.append({
            "model": model, "step": step, "strain": strain,
            "stress_gpa": np.interp(step, raw_stress[:, 0], raw_stress[:, 2]),
            "stress_interpolated": step not in raw_stress[:, 0], "atoms": count,
            **count_types(kinds, CNA, "cna"),
            **count_types(faults.particles["Planar Fault Type"], PLANAR, "planar"),
            "dxa_line_count": len(lines.dislocations.lines), "dxa_total_length_a": length,
            **lengths, "dxa_line_density_a_minus2": length / box.prod(),
            "cell_volume_a3": box.prod(), "connected_fraction": largest,
            "void_fraction_gt_4_a": mask.mean(), "max_void_distance_a": distances.max(),
            "void_jaccard_vs_original": np.count_nonzero(mask & initial_mask) / union if union else None,
        })
        if frame in selected:
            segments = []
            for line in lines.dislocations.lines:
                points = np.asarray(line.points) - cell[:, 3]
                pairs = np.stack((points[:-1], points[1:]), axis=1)
                # Translate each segment by a lattice vector; clip in the view.
                pairs -= np.floor(pairs.mean(axis=1) / box)[:, None, :] * box
                segments.extend(pairs)
            snapshots.append((f"ε = {strain:.4f}", positions, box, kinds, segments))
    return rows, snapshots, initial, raw_stress


def snapshot_figure(path, model, snapshots):
    fig, axes = plt.subplots(2, 3, figsize=(12, 9),
                             subplot_kw={"projection": "3d"})
    fig.subplots_adjust(left=.04, right=.96, top=.91, bottom=.10, hspace=.30, wspace=.12)
    for axis, (title, positions, box, kinds, segments) in zip(axes.flat, snapshots):
        for index, color in enumerate(COLORS):
            xyz = positions[kinds == index]
            axis.scatter(*xyz.T, color=color, s=2.4, alpha=.55 if index == 0 else .85,
                         depthshade=False, linewidths=0)
        if np.any(kinds == -1):
            axis.scatter(*positions.T, color="#777777", s=2.4, alpha=.65, linewidths=0)
        for direction in range(3):
            for side in product((0, 1), repeat=2):
                edge = np.zeros((2, 3))
                transverse = [index for index in range(3) if index != direction]
                edge[:, transverse] = box[transverse] * side
                edge[1, direction] = box[direction]
                axis.plot(*edge.T, color="#89939b", linewidth=.45, alpha=.5)
        if segments:
            axis.add_collection3d(Line3DCollection(segments, colors="#b31a3e",
                                                   linewidths=1, axlim_clip=True))
        axis.set(xlim=(0, 42.84), ylim=(0, 42.84), zlim=(0, 53.55),
                 xticks=[0, 20, 40], yticks=[0, 20, 40], zticks=[0, 20, 40],
                 xlabel="x (Å)", ylabel="y (Å)", zlabel="z (Å)")
        axis.set_title(title, y=.98)
        axis.set_box_aspect((42.84, 42.84, 53.55))
        axis.view_init(elev=22, azim=35)
    handles = [Line2D([], [], marker="o", color=color, linestyle="", label=kind.upper())
               for kind, color in zip(CNA, COLORS)]
    handles.append(Line2D([], [], marker="o", color="#777777", linestyle="", label="Unclassified initial"))
    handles.append(Line2D([], [], color="#b31a3e", label="DXA line"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025), ncols=len(handles))
    fig.suptitle(f"{model} · fixed transverse dimensions")
    fig.savefig(path, dpi=135)
    plt.close(fig)


def evolution(path, results):
    fig, axes = plt.subplots(4, 2, figsize=(12, 11), sharex=True, layout="constrained")
    for column, (model, (rows, _, initial, stress)) in enumerate(results.items()):
        x = np.array([row["strain"] for row in rows])
        count = rows[0]["atoms"]
        axes[0, column].set_title(model)
        for kind, color in zip(CNA, COLORS):
            axes[0, column].plot(x, [100 * row[f"cna_{kind}_atoms"] / count for row in rows],
                                 label=kind.upper(), color=color)
        for kind in PLANAR[1:]:
            axes[1, column].plot(x, [100 * row[f"planar_{kind}_atoms"] / count for row in rows],
                                 label=kind)
        for key, label in (("dxa_total_length_a", "total"), ("dxa_shockley_length_a", "Shockley")):
            axes[2, column].plot(x, [row[key] for row in rows], label=label)
        axes[3, column].plot(x, [100 * row["void_fraction_gt_4_a"] for row in rows],
                             label="during tension", color="#087e83")
        axes[3, column].scatter(0, 100 * initial["void_fraction_gt_4_a"], marker="x",
                                color="#222222", label="as generated", zorder=3)
        stress_axis = axes[2, column].twinx()
        stress_axis.plot(stress[:, 1], stress[:, 2], color="#676767", linestyle=":")
        axes[2, column].set_ylim(bottom=0)
        max_line_length = max(row["dxa_total_length_a"] for row in rows)
        if max_line_length == 0:
            axes[2, column].set_ylim(0, 1)
            axes[2, column].text(.03, .92, "No lines detected", va="top",
                                 transform=axes[2, column].transAxes)
        stress_axis.set_ylabel("Stress (GPa)", color="#555555")
        axes[3, column].set_xlabel("Engineering strain (Å/Å)")
        for axis in axes[:, column]:
            axis.grid(alpha=.22)
            axis.legend(fontsize=8, loc="best")
    for axis, label in zip(axes[:, 0], ["CNA atoms (%)", "Planar classes (% of all atoms)",
                                       "DXA line length (Å)", "Grid points >4 Å (%)"]):
        axis.set_ylabel(label)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    models = json.loads((ROOT / "results/models.json").read_text())
    fixed = ROOT / "results/fixed_box"
    output = ROOT / "results/microstructure"
    output.mkdir(parents=True, exist_ok=True)
    results = {model: collect(model, config, models[model], fixed) for model in MODELS}
    rows = [row for model in MODELS for row in results[model][0]]
    headings = list(rows[0])
    write_csv(output / "frames.csv", headings, ([row[key] for key in headings] for row in rows))
    headings = list(results[MODELS[0]][2])
    write_csv(output / "original_geometry.csv", ["model", *headings],
              ([model, *(results[model][2][key] for key in headings)] for model in MODELS))
    for model, (_, snapshots, _, _) in results.items():
        snapshot_figure(output / f"{model}_snapshots.png", model, snapshots)
    evolution(output / "evolution.png", results)
    print(f"Analyzed {len(rows)} archived frames from {len(results)} models: {output}")


if __name__ == "__main__":
    main()
