# Mechanical Behavior of Cu–Ni Alloys with Gyroid Nanostructures

Milestone 1 generates periodic random FCC Cu₅₀Ni₅₀ bulk and sheet gyroids at
relative densities of 0.80 and 0.20. An Onat–Durukanoğlu Cu–Ni EAM potential
from NIST is used for a 10-step LAMMPS smoke run per model.

## Reproduce on Linux x86-64

From the repository root, using Python 3.12 and Bash:

```sh
python -m venv --system-site-packages .venv
.venv/bin/python -m pip install -r requirements.txt
bash scripts/fetch_potential.sh
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate.py
.venv/bin/python scripts/smoke.py
```

Generated LAMMPS data go in `models/`. Results include the
[validation metrics](results/models.json), [model figure](results/models.png),
and LAMMPS logs for [bulk](results/bulk.log), [80%](results/gyroid_80.log),
and [20%](results/gyroid_20.log). Rerunning the commands replaces these outputs.

[Step-by-step report in Vietnamese](report/step_by_step.md)

The full equilibration and tensile schedule is recorded in [config.yaml](config.yaml)
for later milestones. The smoke runs start at 300 K and integrate in NVE for 0.010 ps.
