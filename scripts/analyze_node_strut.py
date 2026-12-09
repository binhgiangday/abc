"""Locate planar faults by original node/strut region in archived network gyroids."""
import csv
import json
from itertools import product

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from ovito.io import import_file
from ovito.modifiers import IdentifyFCCPlanarFaultsModifier, PolyhedralTemplateMatchingModifier
import yaml

from analyze_mechanics import ROOT, plt
from analyze_microstructure import PLANAR, count_types
from analyze_network_gyroid import save_table
from generate_network_gyroid import MODELS, gyroid_field

REGIONS = ("node", "strut_45", "strut_90")
COLORS = ("#b94c29", "#226787", "#398459")


def minimum_image(delta):
    return delta - np.rint(delta)


def centerlines():
    candidates = (2 * np.indices((4,) * 3).reshape(3, -1).T + 1) / 8
    nodes = candidates[np.isclose(gyroid_field(candidates), -1.5)]
    pairs = cKDTree(nodes, boxsize=1).query_pairs(.36, output_type="ndarray")
    pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    start = nodes[pairs[:, 0]]
    chord = minimum_image(nodes[pairs[:, 1]] - start)
    angles = np.rint(np.degrees(np.arccos(np.abs(chord[:, 2]) / np.linalg.norm(chord, axis=1)))).astype(int)
    if (len(nodes) != 8 or len(pairs) != 12
            or not np.all(np.bincount(pairs.ravel(), minlength=8) == 3)
            or np.count_nonzero(angles == 45) != 8 or np.count_nonzero(angles == 90) != 4):
        raise ValueError("Unexpected one-sided gyroid centerline connectivity")
    return nodes, pairs, start, chord, angles


def inscribed_radius(node, threshold):
    """Minimize squared distance from a node to the continuous level surface."""
    directions = np.array(list(product((-1, 0, 1), repeat=3)), dtype=float)
    directions = directions[np.any(directions, axis=1)]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    boundary = {"type": "eq", "fun": lambda delta: gyroid_field(node + delta) - threshold}
    distances = []
    for initial in .20 * directions:
        solution = minimize(lambda delta: delta @ delta, initial, method="SLSQP",
                            bounds=[(-.5, .5)] * 3, constraints=[boundary],
                            options={"ftol": 1e-12, "maxiter": 100})
        if solution.success and abs(boundary["fun"](solution.x)) < 1e-8:
            distances.append(np.linalg.norm(solution.x))
    if not distances:
        raise RuntimeError("No converged solution for node radius")
    return min(distances)


def region_labels(positions, tree, radius, starts, chords, angles):
    """Union of node spheres, then nearest periodic finite chord for the remainder."""
    node_mask = tree.query(positions)[0] <= radius
    outside = positions[~node_mask]
    best = np.full(len(outside), np.inf)
    labels = np.zeros(len(positions), dtype=np.int8)
    struts = np.zeros(len(outside), dtype=np.int8)
    for start, chord, angle in zip(starts, chords, angles):
        centered = minimum_image(outside - (start + .5 * chord))
        # Compare adjacent midpoint images along axes where the chord extends.
        shifts = product(*[(-1, 0, 1) if length else (0,) for length in chord])
        for shift in shifts:
            offset = centered + shift
            along = np.clip(np.sum(offset * chord, axis=1) / (chord @ chord), -.5, .5)
            distance2 = np.sum((offset - along[:, None] * chord) ** 2, axis=1)
            closer = distance2 < best - 1e-12
            best[closer] = distance2[closer]
            struts[closer] = 1 if angle == 45 else 2
    labels[~node_mask] = struts
    return labels


def volume_counts(resolution, threshold, tree, radius):
    xyz = (np.indices((resolution,) * 3).reshape(3, -1).T + .5) / resolution
    solid = xyz[gyroid_field(xyz) <= threshold]
    node_count = np.count_nonzero(tree.query(solid)[0] <= radius)
    return len(solid) / len(xyz), node_count / len(solid)


def analyze_frames(name, geometry, directory, original, labels, config, archived):
    pipeline = import_file(directory / "trajectories" / f"{name}.lammpstrj.gz", sort_particles=True)
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier(output_orientation=True))
    pipeline.modifiers.append(IdentifyFCCPlanarFaultsModifier())
    steps = list(range(0, config["tensile_steps"] + 1, config["trajectory_every"]))
    if pipeline.num_frames != len(steps):
        raise ValueError(f"Unexpected frame count for {name}")
    rows = []
    for frame, step in enumerate(steps):
        data = pipeline.compute(frame)
        particles = data.particles
        if (data.attributes["Timestep"] != step or not all(data.cell.pbc)
                or not np.array_equal(particles["Particle Identifier"], original[:, 0])
                or not np.array_equal(particles["Particle Type"], original[:, 1])):
            raise ValueError(f"Unexpected archived data for {name} at step {step}")
        measure = archived[name, step]
        strain = data.cell[2, 2] / geometry["box_angstrom"] - 1
        np.testing.assert_allclose(strain, float(measure["strain"]), atol=1e-9, rtol=0)
        faults = np.asarray(particles["Planar Fault Type"])
        frame_rows = []
        for index, region in enumerate(REGIONS):
            mask = labels == index
            counts = count_types(faults[mask], PLANAR, "planar")
            atoms = np.count_nonzero(mask)
            assigned = sum(counts[f"planar_{kind}_atoms"] for kind in PLANAR[2:])
            frame_rows.append({
                "model": name, "step": step, "strain": strain, "region": region, "atoms": atoms,
                "stress_gpa": float(measure["stress_gpa"]), "stress_interpolated": measure["stress_interpolated"],
                **counts, "assigned_fault_atoms": assigned, "assigned_fault_fraction": assigned / atoms,
            })
        for kind in PLANAR:
            key = f"planar_{kind}_atoms"
            if sum(row[key] for row in frame_rows) != int(measure[key]):
                raise ValueError(f"Regional counts differ from Milestone 4 for {name}, step {step}")
        rows.extend(frame_rows)
    return rows


def plot_regions(output, samples, nodes, starts, chords):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), layout="constrained", subplot_kw={"projection": "3d"})
    for axis, (name, (positions, labels, box)) in zip(axes, samples.items()):
        for index, (region, color) in enumerate(zip(REGIONS, COLORS)):
            axis.scatter(*positions[labels == index].T, s=3, c=color,
                         label=region.replace("_", " "), alpha=.65, linewidths=0, depthshade=False)
        # Shown centerlines are clipped to the plotted conventional cell.
        for start, chord in zip(starts, chords):
            axis.plot(*((start + np.linspace(0, 1, 30)[:, None] * chord) * box).T,
                      c="#373c44", linewidth=1.2, axlim_clip=True)
        axis.scatter(*(nodes * box).T, c="#24282c", s=16, marker="x", label="ideal center")
        axis.set(xlim=(0, box), ylim=(0, box), zlim=(0, box), title=name,
                 xlabel="x (Å)", ylabel="y (Å)", zlabel="z (Å)")
        axis.set_box_aspect((1, 1, 1))
        axis.view_init(elev=24, azim=35)
    axes[0].legend(loc="upper left", fontsize=8)
    fig.savefig(output / "regions.png", dpi=150)
    plt.close(fig)


def plot_evolution(output, rows, directory):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, layout="constrained")
    for column, name in enumerate(MODELS):
        stress = np.loadtxt(directory / "csv" / f"{name}_stress_strain.csv", delimiter=",", skiprows=1)
        axes[0, column].plot(stress[:, 1], stress[:, 2], c="#344259")
        axes[0, column].set_title(name)
        peak = stress[np.argmax(stress[:, 2]), 1]
        for region, color in zip(REGIONS, COLORS):
            selected = [row for row in rows if row["model"] == name and row["region"] == region]
            axes[1, column].plot([row["strain"] for row in selected],
                                 [100 * row["assigned_fault_fraction"] for row in selected],
                                 label=region.replace("_", " "), c=color, marker=".", ms=3)
        for axis in axes[:, column]:
            axis.axvline(peak, c="#777777", linestyle="--", linewidth=.8)
            axis.grid(alpha=.22)
        axes[1, column].legend()
        axes[1, column].set_xlabel("Engineering strain (Å/Å)")
    axes[0, 0].set_ylabel("Effective axial stress (GPa)")
    axes[1, 0].set_ylabel("Assigned planar fault atoms (% of region)")
    fig.savefig(output / "fault_evolution.png", dpi=150)
    plt.close(fig)


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    if config["gyroid_periods_per_axis"] != 1:
        raise ValueError("The reference region construction uses exactly one gyroid period")
    directory = ROOT / "results/network_gyroid"
    manifest = json.loads((directory / "models.json").read_text())
    with (directory / "csv/frames.csv").open(newline="") as stream:
        archived = {(row["model"], int(row["step"])): row for row in csv.DictReader(stream)
                    if row["topology"] == "network"}
    output = ROOT / "results/node_strut"
    output.mkdir(exist_ok=True)
    nodes, pairs, starts, chords, angles = centerlines()
    tree = cKDTree(nodes, boxsize=1)
    geometry_rows, frame_rows, atom_rows, samples = [], [], [], {}
    for name in MODELS:
        geometry = manifest[name]
        threshold, box = geometry["threshold"], geometry["box_angstrom"]
        radii = np.array([inscribed_radius(node, threshold) for node in nodes])
        np.testing.assert_allclose(radii, radii[0], atol=1e-7, rtol=0)
        radius = radii.min()
        original = np.loadtxt((ROOT / f"models/network_gyroid/{name}.data").read_text()
                              .split("Atoms # atomic")[1].splitlines())
        positions = original[:, 2:] / box
        labels = region_labels(positions, tree, radius, starts, chords, angles)
        counts = np.bincount(labels, minlength=len(REGIONS))
        if not np.all(counts > 0) or len(labels) != geometry["atoms"]:
            raise ValueError(f"Unexpected regional partition for {name}")
        solid96, node96 = volume_counts(96, threshold, tree, radius)
        solid128, node128 = volume_counts(128, threshold, tree, radius)
        geometry_rows.append({
            "model": name, "threshold": threshold, "node_radius_a": radius * box,
            "nearest_node_spacing_a": np.linalg.norm(chords[0]) * box,
            "solid_fraction_grid_96": solid96, "node_fraction_of_solid_grid_96": node96,
            "solid_fraction_grid_128": solid128, "node_fraction_of_solid_grid_128": node128,
            "strut_fraction_of_solid_grid_128": 1 - node128,
            "node_fraction_of_cell_grid_128": solid128 * node128,
            "strut_fraction_of_cell_grid_128": solid128 * (1 - node128),
            **{f"{region}_atoms": count for region, count in zip(REGIONS, counts)},
            "node_atom_fraction": counts[0] / len(labels),
        })
        atom_rows.extend({"model": name, "atom_id": int(atom), "region": REGIONS[label]}
                         for atom, label in zip(original[:, 0], labels))
        frame_rows.extend(analyze_frames(name, geometry, directory, original, labels, config, archived))
        samples[name] = original[:, 2:], labels, box

    save_table(output / "geometry.csv", geometry_rows)
    save_table(output / "regions_by_atom.csv", atom_rows)
    save_table(output / "frames_by_region.csv", frame_rows)
    save_table(output / "centerlines.csv", [
        {"node_a": a + 1, "node_b": b + 1, "start_x": start[0], "start_y": start[1],
         "start_z": start[2], "dx": chord[0], "dy": chord[1], "dz": chord[2], "angle_to_z_deg": angle}
        for (a, b), start, chord, angle in zip(pairs, starts, chords, angles)
    ])
    plot_regions(output, samples, nodes, starts, chords)
    plot_evolution(output, frame_rows, directory)
    print(f"Validated {len(frame_rows)} regional measurements from {len(frame_rows) // len(REGIONS)} frames")


if __name__ == "__main__":
    main()
