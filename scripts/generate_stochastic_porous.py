"""Generate periodic random-field comparators at the two gyroid atom counts."""
import json

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import yaml

from analyze_mechanics import ROOT
from analyze_network_gyroid import spanning_axes
from generate import BASIS, validate, write_data
from generate_network_gyroid import MODELS

SHELL_CENTER = np.sqrt(2)
SHELL_WIDTH = .35
MAX_SEEDS = 128


def random_field(size, seed):
    """Filter periodic Gaussian noise around the gyroid Fourier length scale."""
    frequencies = np.fft.fftfreq(size) * size
    modes = np.meshgrid(frequencies, frequencies, frequencies, indexing="ij", sparse=True)
    radius = np.sqrt(sum(axis**2 for axis in modes))
    weights = np.exp(-.5 * ((radius - SHELL_CENTER) / SHELL_WIDTH)**2)
    weights[0, 0, 0] = 0
    noise = np.random.default_rng(seed).standard_normal((size,) * 3)
    field = np.fft.ifftn(np.fft.fftn(noise) * weights).real
    return field / field.std()


def connected(positions, box, cutoff):
    pairs = cKDTree(positions, boxsize=box).query_pairs(cutoff, output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(positions), len(positions)))
    return connected_components(graph, directed=False, return_labels=False) == 1


def choose_field(sites, indices, box, lattice, controls, seed, size):
    cutoff = 1.05 * lattice / np.sqrt(2)
    for candidate in range(seed, seed + MAX_SEEDS):
        values = random_field(size, candidate)[tuple(indices.T)]
        order = np.argsort(values, kind="stable")
        splits = [controls[name]["atoms"] for name in MODELS]
        phases = [sites[subset] for split in splits for subset in (order[:split], order[split:])]
        if all(connected(phase, box[0], cutoff) and spanning_axes(phase, box, cutoff) == "xyz"
               for phase in phases):
            return candidate, values, order
    raise RuntimeError(f"No jointly bicontinuous field in {MAX_SEEDS} deterministic seeds")


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    controls = json.loads((ROOT / "results/network_gyroid/models.json").read_text())
    cells, lattice = config["cells_per_axis"], config["lattice_angstrom"]
    size = 2 * cells
    box = np.full(3, cells * lattice)
    origins = np.indices((cells,) * 3).reshape(3, -1).T
    indices = np.rint(2 * (origins[:, None, :] + BASIS)).astype(int).reshape(-1, 3)
    sites = indices * (lattice / 2)
    seed, values, order = choose_field(sites, indices, box, lattice, controls, config["seed"], size)
    output = ROOT / "results/stochastic_porous"
    models = ROOT / "models/stochastic_porous"
    output.mkdir(parents=True, exist_ok=True)
    models.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name in MODELS:
        control = controls[name]
        count = control["atoms"]
        data = (ROOT / f"models/network_gyroid/{name}.data").read_text()
        species = np.loadtxt(data.split("Atoms # atomic")[1].splitlines())[:, 1].astype(int)
        if len(species) != count:
            raise ValueError(f"Unexpected control atom count for {name}")
        path = models / f"{name}.data"
        write_data(path, sites[order[:count]], species, box[0])
        metrics = validate(path, count, control["Ni"], box[0], lattice)
        metrics.update(
            relative_density=count / len(sites), box_angstrom=box[0],
            field_seed=seed, seeds_examined=seed - config["seed"] + 1,
            grid_size=size, shell_center_modes=SHELL_CENTER, shell_width_modes=SHELL_WIDTH,
            max_retained_field=float(values[order[count - 1]]), vacant_sites=len(sites) - count,
            initial_solid_components=1, initial_vacant_components=1,
            initial_solid_winding="xyz", initial_vacant_winding="xyz",
        )
        manifest[name] = metrics
    (output / "models.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
