"""Run production in bulk-first order, preserving completed and failed runs."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import yaml

ROOT = Path(__file__).resolve().parents[1]
POTENTIAL_SHA256 = "a2ef04844c5a222a3f3487f05db9790bb8d67e225664d4d35d98c8bff1c59da7"


def main():
    os.chdir(ROOT)
    config = yaml.safe_load(Path("config.yaml").read_text())
    models = ["bulk", *(name for name in config["relative_densities"] if name != "bulk")]
    potential = Path("potentials/CuNi_v2.eam.alloy")
    if hashlib.sha256(potential.read_bytes()).hexdigest() != POTENTIAL_SHA256:
        raise ValueError("Cu–Ni potential checksum mismatch")
    manifest = json.loads(Path("results/models.json").read_text())
    for name in models:
        path = Path(f"models/{name}.data")
        if f'\n{manifest[name]["atoms"]} atoms\n' not in path.read_text():
            raise ValueError(f"Unexpected atom count in {path}")
    strain = config["timestep_ps"] * config["tensile_steps"] * config["strain_rate_per_ps"]
    if abs(strain - config["maximum_strain"]) > 1e-12 or config["runs_per_condition"] != 1:
        raise ValueError("Inconsistent single-run tensile schedule")
    logs = Path("results/logs")
    trajectories = Path("results/trajectories")
    logs.mkdir(parents=True, exist_ok=True)
    trajectories.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["LD_LIBRARY_PATH"] = os.pathsep.join(
        filter(None, [str(Path(sys.prefix) / "lib"), environment.get("LD_LIBRARY_PATH")])
    )
    failures = []
    for name in models:
        log = logs / f"{name}.log"
        archive = trajectories / f"{name}.lammpstrj.gz"
        if log.exists() or archive.exists():
            print(f"Preserving existing output for {name}", flush=True)
            log_text = log.read_text() if log.is_file() else ""
            if not (archive.is_file() and "Total wall time:" in log_text and "ERROR" not in log_text):
                failures.append(f"{name} (incomplete existing output)")
            continue
        with TemporaryDirectory(prefix=f"{name}-", dir=trajectories) as directory:
            dump = Path(directory) / "frames.lammpstrj"
            variables = {
                "data_file": f"models/{name}.data", "trajectory": dump,
                "dt": config["timestep_ps"], "temperature": config["temperature_kelvin"],
                "seed": config["seed"], "min_iterations": config["minimization_max_iterations"],
                "nvt_steps": config["nvt_steps"], "npt_steps": config["npt_steps"],
                "strain_rate": config["strain_rate_per_ps"], "tensile_steps": config["tensile_steps"],
                "thermo_every": config["thermo_every"], "dump_every": config["trajectory_every"],
            }
            command = [
                str(Path(sys.prefix) / "bin/lmp"), "-in", "lammps/in.tensile",
                "-log", str(log), "-screen", "none", "-nonbuf",
            ]
            for key, value in variables.items():
                command.extend(["-var", key, str(value)])
            print(f"Starting {name}", flush=True)
            result = subprocess.run(command, env=environment)
            if dump.exists():
                with dump.open("rb") as source, archive.open("wb") as target:
                    with gzip.GzipFile(filename="", fileobj=target, mode="wb", mtime=0) as compressed:
                        shutil.copyfileobj(source, compressed)
            if result.returncode:
                failures.append(name)
            print(f"{name}: exit {result.returncode}, see {log}", flush=True)
    if failures:
        raise SystemExit("LAMMPS failures: " + ", ".join(failures))


if __name__ == "__main__":
    main()
