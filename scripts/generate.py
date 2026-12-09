"""Generate, read back, validate and plot periodic FCC sheet gyroids."""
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

MASSES = (63.546, 58.6934)
BASIS = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])


def write_data(path, positions, species, length):
    with path.open("w") as data:
        data.write(f"Periodic Cu-Ni FCC model\n\n{len(species)} atoms\n2 atom types\n\n")
        for axis in "xyz":
            data.write(f"0 {length:.8f} {axis}lo {axis}hi\n")
        data.write(f"\nMasses\n\n1 {MASSES[0]} # Cu\n2 {MASSES[1]} # Ni\n")
        data.write("\nAtoms # atomic\n\n")
        for atom_id, (kind, (x, y, z)) in enumerate(zip(species, positions), 1):
            data.write(f"{atom_id} {kind} {x:.8f} {y:.8f} {z:.8f}\n")


def validate(path, expected_count, expected_ni, length, lattice):
    header, atoms = path.read_text().split("Atoms # atomic")
    table = np.loadtxt(atoms.splitlines(), ndmin=2)
    positions = table[:, 2:]
    nickel = int(np.count_nonzero(table[:, 1] == 2))
    if (f"\n{expected_count} atoms\n" not in header
            or table.shape != (expected_count, 5)
            or not np.array_equal(table[:, 0], np.arange(1, expected_count + 1))
            or not np.isin(table[:, 1], [1, 2]).all()
            or nickel != expected_ni
            or not np.all((positions >= 0) & (positions < length))):
        raise ValueError(f"Invalid atom records in {path}")
    pairs = cKDTree(positions, boxsize=length).query_pairs(
        1.05 * lattice / np.sqrt(2), output_type="ndarray"
    )
    bonds = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(table), len(table)))
    components, labels = connected_components(bonds, directed=False)
    minimum = cKDTree(positions, boxsize=length).query(positions, k=2)[0][:, 1].min()
    if components != 1 or not np.isclose(minimum, lattice / np.sqrt(2)):
        raise ValueError(f"{path}: {components} components, minimum separation {minimum}")
    copper = expected_count - nickel
    return {
        "atoms": expected_count, "Cu": copper, "Ni": nickel,
        "components": components, "largest_component": int(np.bincount(labels).max()),
        "nearest_distance_angstrom": float(minimum),
        "mass_density_g_cm3": (copper * MASSES[0] + nickel * MASSES[1])
        * 1.66053906660 / length**3,
    }


def main():
    config = yaml.safe_load(Path("config.yaml").read_text())
    cells = config["cells_per_axis"]
    lattice = config["lattice_angstrom"]
    length = cells * lattice
    origins = np.indices((cells,) * 3).reshape(3, -1).T
    sites = ((origins[:, None, :] + BASIS) * lattice).reshape(-1, 3)
    x, y, z = (2 * np.pi * config["gyroid_periods_per_axis"] * sites / length).T
    field = np.abs(np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x))
    order = np.argsort(np.round(field, 12), kind="stable")
    rng = np.random.default_rng(config["seed"])
    Path("models").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)
    summary = {}
    conditions = config["relative_densities"]
    figure = plt.figure(figsize=(12, 4))
    for index, (name, density) in enumerate(conditions.items(), 1):
        count = round(len(sites) * density)
        selected = order[:count] if count < len(sites) else np.arange(count)
        positions = sites[selected]
        nickel = round(count * config["ni_fraction"])
        species = np.ones(count, dtype=int)
        species[rng.permutation(count)[:nickel]] = 2
        path = Path("models") / f"{name}.data"
        write_data(path, positions, species, length)
        metrics = validate(path, count, nickel, length, lattice)
        metrics.update(target_relative_density=density, relative_density=count / len(sites),
                       box_angstrom=length,
                       max_abs_gyroid_field=float(field[selected].max()) if density < 1 else None)
        summary[name] = metrics
        axis = figure.add_subplot(1, len(conditions), index, projection="3d")
        for kind, color, label in [(1, "#bb501c", "Cu"), (2, "#175d8d", "Ni")]:
            axis.scatter(*positions[species == kind].T, s=2, c=color, label=label,
                         linewidths=0, depthshade=False, alpha=.55)
        axis.set(xlim=(0, length), ylim=(0, length), zlim=(0, length),
                 xlabel="x (Å)", ylabel="y (Å)", zlabel="z (Å)",
                 title=f"{name} · {count:,} atoms")
        axis.set_box_aspect((1, 1, 1))
        if index == 1:
            axis.legend(loc="upper left", markerscale=3)
    output = json.dumps(summary, indent=2) + "\n"
    Path("results/models.json").write_text(output)
    figure.savefig("results/models.png", dpi=150, bbox_inches="tight")
    print(output, end="")


if __name__ == "__main__":
    main()
