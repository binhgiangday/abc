# Mechanical Behavior of Cu–Ni Alloys with Gyroid Nanostructures

## Research manuscript

The Vietnamese manuscript synthesizes the six milestones, including matched
mechanical comparisons, node–strut analysis, and limitations. Read the
[PDF](report/manuscript_vi.pdf), edit the [Markdown source](report/manuscript_vi.md),
or consult the [reproduction guide](report/step_by_step.md).

To rebuild the PDF with Pandoc, XeLaTeX, and Noto Serif:

```sh
cd report
pandoc manuscript_vi.md --pdf-engine=xelatex -V mainfont='Noto Serif' -V geometry:margin=24mm -V fontsize=11pt -o manuscript_vi.pdf
```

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

## Milestone 2 — production tension

Reuse existing `models/*.data` and `potentials/CuNi_v2.eam.alloy`. On a fresh
checkout, run the potential download and model-generation commands above only
for missing inputs. The production runner uses the pinned Linux LAMMPS and
MPICH wheels and preserves existing per-model production logs and archives.

```sh
.venv/bin/python scripts/run_simulations.py
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_mechanics.py
```

See [mechanical properties](results/csv/mechanical_properties.csv),
[equilibration checks](results/csv/stability.csv), [figures](figures),
[raw production logs](results/logs), and the
[Milestone 2 tutorial](report/step_by_step.md#milestone-2--mô-phỏng-kéo-và-cơ-tính).
Each compressed trajectory contains sorted atom IDs, types, positions and box
bounds for 21 frames, starting at the equilibrated configuration.

## Milestone 2.1 — fixed-box gyroids

Use the same models and potential as Milestone 2. This mode runs only
`gyroid_80` and `gyroid_20` and writes to a separate directory.

```sh
.venv/bin/python scripts/run_simulations.py --fixed-box
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_fixed_box.py
```

See the [geometry comparison](results/fixed_box/csv/geometry_comparison.csv),
[mechanical table](results/fixed_box/csv/mechanical_comparison.csv),
[stress–strain comparison](results/fixed_box/figures/stress_strain_comparison.png),
and [trajectory archives](results/fixed_box/trajectories).
The new gyroid runs hold the transverse dimensions fixed during tension.
The archived bulk and gyroid runs instead target zero transverse pressure.

## Milestone 3 — microstructure during tension

Analyze the two archived fixed-box trajectories with OVITO. Reuse the
original model data files for the before-equilibration geometry comparison.

```sh
.venv/bin/python -m pip install -r requirements-analysis.txt
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_microstructure.py
```

See the [per-frame CSV](results/microstructure/frames.csv),
[evolution figure](results/microstructure/evolution.png), and the selected
[80%](results/microstructure/gyroid_80_snapshots.png) and
[20%](results/microstructure/gyroid_20_snapshots.png) snapshots.

## Milestone 4 — one-sided versus sheet gyroids

The one-sided models use the signed gyroid field and match the archived
sheet controls in atom count, composition, cell size and fixed-transverse
tension protocol. The runner reuses the verified potential and runs only
the new models. Set up the simulation and analysis dependencies first.

```sh
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate_network_gyroid.py
.venv/bin/python scripts/run_simulations.py --network-gyroid
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_network_gyroid.py
```

See the [comparison table](results/network_gyroid/csv/comparison.csv),
[geometry](results/network_gyroid/geometry.png),
[stress and microstructure comparison](results/network_gyroid/comparison.png),
and [per-frame data](results/network_gyroid/csv/frames.csv).

## Milestone 5 — node and strut regions

Use the Milestone 4 one-sided models and archived trajectories with the same
OVITO environment. The analysis tracks the original region of each atom and
compares planar fault fractions in nodes and 45° and 90° strut regions.

```sh
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_node_strut.py
```

See [geometry fractions](results/node_strut/geometry.csv),
[region labels](results/node_strut/regions.png),
[fault evolution](results/node_strut/fault_evolution.png), and
[regional counts per frame](results/node_strut/frames_by_region.csv).

## Milestone 6 — gyroid versus stochastic porous morphology

Generate a periodic Gaussian random-field comparator at each archived
one-sided gyroid atom count. Use the same fixed-transverse tensile protocol
and reuse the gyroid logs, models and trajectories.

```sh
QT_QPA_PLATFORM=offscreen XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate_stochastic_porous.py
.venv/bin/python scripts/run_simulations.py --stochastic-porous
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_network_gyroid.py --stochastic-porous
```

See the [comparison table](results/stochastic_porous/csv/comparison.csv),
[geometry](results/stochastic_porous/geometry.png) and [curves](results/stochastic_porous/comparison.png).
