"""Cut one-sided Cu–Ni gyroids with the same atom counts as the sheet controls."""
import json

import numpy as np
import yaml

from analyze_mechanics import ROOT
from generate import BASIS, validate, write_data

MODELS = ("gyroid_80", "gyroid_20")


def gyroid_field(fractional):
    x, y, z = np.moveaxis(2 * np.pi * np.asarray(fractional), -1, 0)
    return np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x)


def main():
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    controls = json.loads((ROOT / "results/models.json").read_text())
    cells = config["cells_per_axis"]
    lattice = config["lattice_angstrom"]
    box = cells * lattice
    origins = np.indices((cells,) * 3).reshape(3, -1).T
    sites = ((origins[:, None, :] + BASIS) * lattice).reshape(-1, 3)
    field = gyroid_field(config["gyroid_periods_per_axis"] * sites / box)
    ranked = np.round(field, 12)
    order = np.argsort(ranked, kind="stable")
    model_dir = ROOT / "models/network_gyroid"
    output = ROOT / "results/network_gyroid"
    model_dir.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for model in MODELS:
        count = controls[model]["atoms"]
        control = np.loadtxt((ROOT / f"models/{model}.data").read_text()
                             .split("Atoms # atomic")[1].splitlines())
        species = control[:, 1].astype(int)
        if len(species) != count:
            raise ValueError(f"Unexpected sheet atom count for {model}")
        selected = order[:count]
        threshold = ranked[selected[-1]]
        path = model_dir / f"{model}.data"
        write_data(path, sites[selected], species, box)
        metrics = validate(path, count, controls[model]["Ni"], box, lattice)
        boundary = ranked == threshold
        metrics.update(
            relative_density=count / len(sites), box_angstrom=box,
            threshold=float(threshold), boundary_sites=int(boundary.sum()),
            retained_boundary_sites=int(boundary[selected].sum()),
        )
        manifest[model] = metrics
    (output / "models.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
