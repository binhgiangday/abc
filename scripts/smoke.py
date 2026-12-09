"""Run one short single-rank LAMMPS integration per generated model."""
import os
from pathlib import Path
import subprocess
import sys

import yaml


def main():
    config = yaml.safe_load(Path("config.yaml").read_text())
    venv = Path(sys.prefix)
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "1"
    environment["LD_LIBRARY_PATH"] = os.pathsep.join(
        [str(venv / "lib"), *filter(None, [environment.get("LD_LIBRARY_PATH")])]
    )
    for model in config["relative_densities"]:
        variables = {
            "data_file": f"models/{model}.data",
            "dt": config["timestep_ps"],
            "temperature": config["temperature_kelvin"],
            "seed": config["seed"],
            "steps": config["smoke_steps"],
        }
        log = f"results/{model}.log"
        command = [str(venv / "bin/lmp"), "-in", "scripts/in.smoke", "-log", log]
        for name, value in variables.items():
            command.extend(["-var", name, str(value)])
        print(f"Running {model}; log: {log}", flush=True)
        subprocess.run(command, env=environment, check=True)


if __name__ == "__main__":
    main()
