# adtX-Manager v1.0.0

![](Figures/adtx.png)

![version](https://img.shields.io/badge/version-1.0.0-blue)
![python](https://img.shields.io/badge/python-3.8%2B-blue)
![deps](https://img.shields.io/badge/dependencies-none-brightgreen)
![license](https://img.shields.io/badge/license-MIT-green)


**adtX-Manager** (AutoDock Tools Manager) is a cross-platform,
**dependency-free** command-line manager and virtual-screening front-end for
**AutoDock Vina** and **AutoDock-GPU** (Windows / Linux / macOS).

It is a **single file** (`adtX.py`) written against the Python standard
library only — no third-party packages, ever. adtX-Manager does **not** ship
the docking engines: AutoDock Vina and/or AutoDock-GPU must already be
installed on your computer (adtX-Manager will help you locate them, or you
can point to them explicitly).

Besides orchestrating the runs, adtX-Manager **analyzes the docked complexes
in pure Python** (no external tools): hydrogen bonds, hydrophobic contacts,
salt bridges, pi-pi stacking, pi-cation and halogen bonds per pose and
replicate, per-residue interaction frequencies (pocket hotspots),
receptor+ligand complex export, LigPlot-style diagrams, ligand-efficiency
metrics and Excel/CSV/PNG reports with automatic charts.

## What it does

| Area | What adtX-Manager does |
|------|------------------------|
| **Engine management** | Detects AutoDock Vina, AutoDock-GPU, autogrid, Open Babel, Meeko and MGLTools on your computer (PATH + common install locations + environment variables); verifies the binaries actually run; stores your choices |
| **Virtual screening** | Docks a whole ligand library in parallel (one engine process per ligand) or in engine-native batch mode; converts SDF/MOL2/MOL/PDB/SMI ligands to PDBQT on the fly when Open Babel / Meeko are available |
| **Single runs & rescoring** | Single-ligand docking and Vina `--score-only` rescoring of existing poses (with optional auto-box around each pose) |
| **Replicate statistics** | Independent runs per ligand with different seeds: best/mean ± SD, SEM, 95 % CI, CV; RMSD between replicates and vs. the input pose |
| **Interaction analysis** | H-bonds, hydrophobic contacts, salt bridges, pi-pi stacking, pi-cation and halogen bonds per pose and replicate (pure Python, PLIP-like geometric criteria); per-residue interaction frequencies = pocket hotspots |
| **Exports** | Receptor+ligand `.pdb` complexes (ready for PyMOL / LigPlot+ / PLIP / Discovery Studio); LigPlot-style `.svg` diagrams — one per ligand, the consensus of all its replicates (union of residues, mean contact distances, persistence %) drawn over its best pose |
| **Reports** | Console ranking, `ranked_hits.csv`, `all_poses.csv`, `interactions.csv`, Excel workbook with charts and interaction sheets (built-in writer — no openpyxl), PNG chart summaries, `run_manifest.json` and the exact commands file |
| **Reproducibility** | Explicit seeds (replicate *i* uses seed+i-1), JSON settings presets, resolved-run manifest, `--report-only` to regenerate every report from a previous run's outputs |

Every run ends with a ranked table in the console (hits flagged at your
cutoff) and a complete report folder.

## Table of contents

- [Requirements](#requirements)
- [Installation](#installation)
  - [Run without installing](#run-without-installing)
  - [Install from the repository](#install-from-the-repository)
  - [Install locally from the downloaded .py](#install-locally-from-the-downloaded-py)
  - [Install with conda](#install-with-conda)
  - [Install from PyPI](#install-from-pypi)
- [Quick start](#quick-start)
- [Usage](#usage)
- [Command-line reference](#command-line-reference)
- [External programs](#external-programs)
- [Preparing molecules](#preparing-molecules)
- [Interaction analysis](#interaction-analysis)
- [Virtual-screening statistics](#virtual-screening-statistics)
- [Output structure](#output-structure)
- [Reproducibility](#reproducibility)
- [Troubleshooting](#troubleshooting)
- [Citations](#citations)
- [Author](#author)
- [License](#license)

## Requirements

- **Python 3.8 or newer** — and nothing else. adtX-Manager uses only the
  standard library (no numpy, no pandas, no openpyxl: the Excel, PNG and SVG
  writers are built in).
- External programs, **all optional** (only when you use them):
  - **AutoDock Vina** and/or **AutoDock-GPU** — the docking engines
  - **autogrid** — affinity maps for AutoDock-GPU
  - **Open Babel** — ligand format conversion (SDF/MOL2/MOL/PDB/SMI → PDBQT)
  - **Meeko** — recommended ligand and receptor preparation
  - **MGLTools** — classic receptor preparation

Check at any time what adtX-Manager can see on your computer:

```bash
adtx-manager --check-setup      # or: python adtX.py --check-setup
```

## Installation

| Method | How | Then run it with |
|--------|-----|------------------|
| No installation | `python adtX.py` (zero dependencies!) | `python adtX.py [flags]` |
| From this repository | `pip install .` | `adtx-manager` |
| From the downloaded `.py` alone | save `pyproject.toml` next to it + `pip install .` | `adtx-manager` |
| With conda | `conda build .` + `conda install --use-local adtX-Manager` | `adtx-manager` |
| From PyPI | `pip install adtX-Manager` *(once published)* | `adtx-manager` |

### Run without installing

This is the simplest possible case: adtX-Manager has **zero Python
dependencies**, so the single file is all you need — nothing to install, no
virtual environment required:

```bash
# Linux / macOS
python3 adtX.py
# Windows
py -3 adtX.py
```

Without arguments adtX-Manager opens the **interactive wizard** (engine
selection menu first). Every flag works too, for example:

```bash
python adtX.py --check-setup
python adtX.py -r rec.pdbqt -l library/ -o results/ \
    --center-x 0 --center-y 0 --center-z 0 --size-x 24 --size-y 24 --size-z 24 --yes
```

The script works under any file name (`adtX.py`, `adtX-Manager.py`, ...): it
never imports from the installation — it just runs.

### Install from the repository

Clone (or download) this repository and install it with pip. This creates the
global `adtx-manager` command and works from any folder:

```bash
git clone https://github.com/xavierclementegarcia/adtX.git
cd adtX

# Linux / macOS
python3 -m pip install .
# Windows
py -3 -m pip install .
```

Or install directly from GitHub without cloning:

```bash
python3 -m pip install git+https://github.com/xavierclementegarcia/adtX.git
```

Since adtX-Manager has no Python dependencies, no virtual environment is
strictly needed (but one keeps your Python clean if you prefer:
`python3 -m venv .venv && source .venv/bin/activate`; Windows:
`py -3 -m venv .venv` then `.venv\Scripts\activate`).

### Install locally from the downloaded .py

If all you have is the single `adtX.py` file (downloaded from GitHub or a
Release), pip cannot install it directly — pip needs packaging metadata
(`pyproject.toml`), and `pip install adtX.py` fails. Two options:

**Option A — don't install it.** Zero dependencies means the file is
self-sufficient: see [Run without installing](#run-without-installing).
This is the intended single-file usage.

**Option B — install it as a package.** Save the repository's
`pyproject.toml` (the one below) in the same folder as `adtX.py`, add any
`README.md`, then:

```bash
# Linux / macOS
python3 -m pip install .
# Windows
py -3 -m pip install .
```

<details>
<summary>pyproject.toml to copy and paste (click to expand)</summary>

```toml
[build-system]
requires = ["setuptools>=61"]
build-backend = "setuptools.build_meta"

[project]
name = "adtX-Manager"
version = "1.0.0"
description = "A cross-platform, dependency-free command-line manager and virtual screening front-end for AutoDock Vina and AutoDock-GPU"
readme = "README.md"
requires-python = ">=3.8"
license = "MIT"
authors = [
{ name = "Xavier Clemente García Cevallos" },
]
keywords = [
    "autodock",
    "autodock-vina",
    "autodock-gpu",
    "molecular-docking",
    "virtual-screening",
    "bioinformatics",
    "drug-discovery",
]
classifiers = [
    "Development Status :: 5 - Production/Stable",
    "Environment :: Console",
    "Intended Audience :: Science/Research",
    "Operating System :: OS Independent",
    "Programming Language :: Python :: 3",
    "Programming Language :: Python :: 3.8",
    "Programming Language :: Python :: 3.9",
    "Programming Language :: Python :: 3.10",
    "Programming Language :: Python :: 3.11",
    "Programming Language :: Python :: 3.12",
    "Topic :: Scientific/Engineering :: Bio-Informatics",
    "Topic :: Scientific/Engineering :: Chemistry",
]
dependencies = []

[project.urls]
Homepage = "https://xavierclementegarcia.github.io/"
Repository = "https://github.com/xavierclementegarcia/adtX.git"

[project.scripts]
adtx-manager = "adtX:main"

[tool.setuptools]
py-modules = ["adtX"]
```

</details>

The original `adtX.py` keeps working standalone after the install.

### Install with conda

**Option A — conda environment + pip install (simplest):**

```bash
# any environment works: adtX-Manager needs only Python
conda create -n adtx python=3.12 -y
conda activate adtx
python -m pip install .            # from the repository root
```

**Option B — build a conda package from the included recipe (`meta.yaml`):**

```bash
conda install -c conda-forge conda-build
conda build .                      # from the repository root
conda install --use-local adtX-Manager
```

The conda package is `noarch: python` with **zero run dependencies** — the
docking engines (Vina, AutoDock-GPU) are separate programs that adtX-Manager
finds on your computer; install them from their official sites (see
[External programs](#external-programs)).

### Install from PyPI

```bash
# Linux / macOS
python3 -m pip install adtX-Manager
# Windows
py -3 -m pip install adtX-Manager
```

Being dependency-free, that single line is the whole installation — no
extras, no compiled wheels to worry about.

<details>
<summary>Maintainer — publishing checklist (click to expand)</summary>

From the repository root (contains `adtX.py`, `pyproject.toml`,
`README.md`, `LICENSE`):

```bash
python3 -m pip install --upgrade build twine
python3 -m build                    # creates dist/adtX_Manager-1.0.0.tar.gz + .whl
python3 -m twine upload dist/*      # needs a PyPI account + API token
```

Before uploading, check that `version` in `pyproject.toml` matches
`APP_VERSION` inside `adtX.py`.

After publishing: enable the PyPI badges commented out at the top of this
README and remove the *pending publication* note from this section.

</details>

## Quick start

Open the interactive wizard (recommended for first use):

```bash
adtx-manager          # or: python adtX.py   /   py -3 adtX.py
```

The wizard starts with the engine selection menu, then guides you through
everything: engine executables (with automatic detection), virtual screening
/ single ligand / rescoring, grid box, search parameters, output folders.
Settings are remembered between sessions. The menu also contains the built-in
**user guide**, the **About and citations** page and a **Prepare molecules**
module.

Full virtual screening in one command (add `--yes` to skip the confirmation
summary):

```bash
# AutoDock Vina: library screening, 3 replicates, hits at -7 kcal/mol
adtx-manager --engine vina -r rec.pdbqt -l library/ -o results/ \
    --center-x 0 --center-y 0 --center-z 0 --size-x 24 --size-y 24 --size-z 24 \
    --exhaustiveness 16 --replicates 3 --seed 2024 --hit-cutoff -7.0 --yes

# AutoDock-GPU: maps computed with autogrid
adtx-manager --engine gpu -r rec.pdbqt -l library/ -o results/ \
    --center-x 11.2 --center-y -3.4 --center-z 8.9 --size-x 24 --size-y 24 \
    --size-z 24 --nrun 20 --seed 2024 --yes
```

First time? Check what adtX-Manager can find on your machine, and read the
built-in guide:

```bash
adtx-manager --check-setup
adtx-manager --guide
```

## Usage

adtX-Manager runs in three modes:

1. **Interactive wizard** — no arguments (or `--wizard`): menus for
   everything, settings persisted in `~/.adtx_manager.json`.
2. **Command line** — every option has a flag; unknown values are asked
   interactively (or assumed with `-y/--yes`; in non-interactive pipes/HPC
   the confirmation is skipped automatically).
3. **JSON presets** — `--save-config FILE` writes your current settings;
   `--config FILE` reloads them (also from the wizard).

The three docking modes:

| Mode | Selected with | What it does |
|------|---------------|--------------|
| Virtual screening | `--ligands-dir DIR` | Docks a whole library (PDBQT files, or SDF/MOL2/MOL/PDB/SMI converted on the fly) |
| Single ligand | `--ligand file.pdbqt` | One quick run |
| Rescoring | `--score-only --ligand pose.pdbqt` | Vina score-only of existing poses (auto-box around each pose with `--autobox`) |

Regenerate every report later without re-docking:

```bash
adtx-manager --report-only results/
```

## Command-line reference

**General**

| Option | Description |
|--------|-------------|
| `--version` | Print version and exit |
| `--wizard` | Force the interactive wizard (default without arguments) |
| `--check-setup` | Verify engine/converter detection and exit |
| `--guide` | Print the built-in user guide and exit |
| `--report-only DIR` | Regenerate reports from a previous run's outputs |
| `--vina PATH` / `--gpu PATH` / `--autogrid PATH` | Explicit engine executables |
| `--config FILE` | Load a settings preset (JSON) instead of the last used ones |
| `--save-config FILE` | Save the current settings as a JSON preset and exit |
| `-y`, `--yes` | Run without asking for confirmation |

**Docking engine**

| Option | Description |
|--------|-------------|
| `--engine vina\|gpu` | Docking engine (default vina; gpu needs autogrid or `.maps.fld`) |
| `--process-engine parallel\|batch` | Parallel (one engine process per ligand, default) or engine-native batch mode |

**Inputs**

| Option | Description |
|--------|-------------|
| `-r`, `--receptor` | Rigid receptor PDBQT |
| `--flex` | Flexible residues PDBQT (optional) |
| `--maps` | Affinity maps (ad4 scoring in Vina; `.maps.fld` for AutoDock-GPU) |
| `-l`, `--ligand` | Single ligand PDBQT (or pose file with `--score-only`) |
| `--ligands-dir` | Folder with the ligand library |
| `-o`, `--out-dir` | Output folder (default `adt_output`) |

**Search space**

| Option | Description |
|--------|-------------|
| `--center-x/-y/-z` | Grid box center (Å) |
| `--size-x/-y/-z` | Grid box size (Å) |

**AutoDock Vina scoring and search**

| Option | Description |
|--------|-------------|
| `--scoring vina\|vinardo\|ad4` | Scoring function (default vina) |
| `-e`, `--exhaustiveness` | Exhaustiveness (default 8) |
| `--num-modes` | Maximum binding modes (default 9) |
| `--min-rmsd` / `--energy-range` | Mode clustering (defaults 1.0 / 3.0) |
| `--max-evals` | Maximum score evaluations (0 = default) |

**AutoDock-GPU LGA search**

| Option | Description |
|--------|-------------|
| `--nrun` | LGA runs per ligand (default 20) |
| `--nev` / `--ngen` | Max evaluations / generations (0 = heuristics/default) |
| `--lsmet ad\|sw` | Local search: ADADELTA (default) or Solis-Wets |
| `--lsit` / `--psize` | Local-search iterations (300) / population size (150) |
| `--heuristics 0\|1` | Ligand-based automatic # evals (default 1) |
| `--autostop 0\|1` | Automatic stopping on convergence (default 1) |
| `--devnum` | OpenCL/CUDA device number, 1-based (default 1) |

**Technical**

| Option | Description |
|--------|-------------|
| `--seed` | Random seed (0 = random; replicate *i* uses seed+i-1) |
| `--cpu` | Number of cores (0 = all) |
| `--spacing` | Grid spacing in Å (default 0.375) |
| `--verbosity` | Engine verbosity |
| `--force-even-voxels` | Force even voxel counts |
| `--autobox` | With `--score-only`: automatic box around each pose |

**Virtual screening options**

| Option | Description |
|--------|-------------|
| `--replicates N` | Independent runs per ligand (mean ± SD, SEM, 95 % CI reported) |
| `--hit-cutoff` | Flag hits with best affinity ≤ cutoff (kcal/mol) |
| `--top` | Rows shown in the console ranking (default 15) |
| `--temperature` | Temperature for the Ki estimate in K (default 298.15) |
| `--no-charts` | Skip chart generation (xlsx + png) |

**Interaction analysis and exports**

| Option | Description |
|--------|-------------|
| `--no-interactions` | Skip the protein-ligand interaction analysis |
| `--no-complexes` | Skip the receptor+ligand `.pdb` complex export |
| `--complex-dir DIR` | Folder for complexes (default `<out-dir>/complexes`) |
| `--no-ligplots` | Skip the LigPlot-style `.svg` diagrams |
| `--ligplot-dir DIR` | Folder for the diagrams (default `<out-dir>/ligplots`) |

**Preparation (from the console)**

| Option | Description |
|--------|-------------|
| `--prepare-receptor PDB` | Prepare a receptor PDBQT (Meeko / MGLTools / Open Babel) and exit |
| `--prepare-ligands DIR` | Convert a ligand library to PDBQT and exit |
| `--prep-flexres SPEC` | Flexible residues for `--prepare-receptor` (Meeko), e.g. `A:42,B:23` |
| `--prep-tolerant` | Delete incomplete residues instead of failing |

**Modes**

| Option | Description |
|--------|-------------|
| `--score-only` | Rescore poses instead of docking (Vina only) |

**Vina scoring weights** — every weight is exposed as a flag:
`--weight-gauss1/gauss2/repulsion/hydrophobic/hydrogen/rot` (vina),
`--weight-vinardo-*` (vinardo), `--weight-ad4-vdw/hb/elec/dsolv/rot` (ad4)
and `--weight-glue` (macrocycle glue, shared by all scoring functions).

## External programs

adtX-Manager is a front-end: the engines run on your computer, orchestrated
by the manager. Where to get them:

| Program | Role | Install |
|---------|------|---------|
| [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina/releases) | Docking engine (CPU) | Download the binary for your OS and put it on the PATH |
| [AutoDock-GPU](https://github.com/forlilab/AutoDock-GPU) | Docking engine (GPU/CPU, AD4 scoring) | Build/download; needs `autogrid` maps |
| autogrid | Affinity maps for AutoDock-GPU | Comes with AutoDock-GPU / MGLTools |
| [Open Babel](https://openbabel.org) | Ligand conversion SDF/MOL2/MOL/PDB/SMI → PDBQT | `conda install -c conda-forge openbabel` |
| [Meeko](https://github.com/forlilab/Meeko) | Recommended ligand + receptor preparation | `pip install meeko` |
| MGLTools | Classic receptor preparation | From the Scripps website |

How adtX-Manager finds them:

- scans the `PATH` and the common install locations of each program,
- honors the `VINA_EXE` and `AUTODOCK_GPU_EXE` environment variables,
- verifies that the located binary actually runs (version probe) before
  using it,
- remembers your choices in `~/.adtx_manager.json`,
- `--check-setup` shows the full report with download links.

## Preparing molecules

From the wizard (**Prepare molecules**) or directly from the console:

```bash
# receptor: PDB -> PDBQT (Meeko recommended, MGLTools or Open Babel as fallback)
adtx-manager --prepare-receptor protein.pdb --out-dir prep/
adtx-manager --prepare-receptor protein.pdb --prep-flexres A:42,B:23

# ligand library: SDF/MOL2/MOL/PDB/SMI -> PDBQT
adtx-manager --prepare-ligands library/ --out-dir prep/
```

During a screening, non-PDBQT ligands in `--ligands-dir` are converted
automatically when a converter is available (SDF prefers Meeko, then Open
Babel; SMILES get 3D coordinates generated). `--prep-tolerant` deletes
incomplete residues instead of failing during receptor preparation.

## Interaction analysis

After docking, every pose (up to 5 000) is analyzed against the receptor in
**pure Python** — no external tools. Geometric criteria (PLIP-like):

| Interaction | Criterion |
|-------------|-----------|
| Hydrogen bond | donor···acceptor ≤ 3.5 Å (H···A ≤ 2.6 Å, D-H···A ≥ 120° when H is known) |
| Hydrophobic contact | C···C ≤ 4.0 Å |
| Salt bridge | charged group···charged group ≤ 4.0 Å (\|charge\| ≥ 0.45) |
| Pi-pi stacking | ring centroid···centroid ≤ 5.5 Å, plane angle ≤ 30° |
| Pi-cation | ring centroid···cation ≤ 6.0 Å |
| Halogen bond | X···acceptor ≤ 4.0 Å, C-X···A ≥ 120° |

Per pose and per replicate, then aggregated per ligand: per-residue
interaction frequencies (the **pocket hotspots**), mean contact distances
and **persistence %** — the consensus that feeds the LigPlot-style diagram
of each ligand, drawn over its best pose across replicates.

## Virtual-screening statistics

For every ligand (and replicate set):

- best / mean affinity, SD, SEM, **95 % CI** (t-distribution) and CV;
- **Ki estimate** from ΔG at your temperature
  (Ki = e^(ΔG/RT), for ranking, not as a measured constant);
- **ligand efficiency** (LE = affinity / heavy atoms) — best and mean;
- RMSD of the best pose vs. the input conformation and RMSD between
  replicates (in-place, same frame of reference);
- hits flagged at your `--hit-cutoff` in the console ranking and in every
  report.

## Output structure

A run with default settings produces:

```text
adt_output/
├── ranked_hits.csv          # one row per ligand: stats, Ki, LE, hits, key residues
├── all_poses.csv            # one row per pose: affinity, RMSD, seed, interactions
├── interactions.csv         # per-pose interaction detail (atom-level)
├── ranked_hits.xlsx         # Excel workbook: ranking, poses, interactions,
│                            #   run configuration, charts + interaction sheets
├── charts_summary.png       # energy distribution + ranking chart (pure Python)
├── interactions_summary.png # per-residue interaction frequency chart
├── run_manifest.json        # full run record: settings, jobs, ranking, citations
├── vina_commands.txt        # (or gpu_commands.txt) exact command of every job
├── complexes/               # receptor+ligand .pdb per pose (PyMOL/PLIP ready)
├── ligplots/                # LigPlot-style .svg per ligand (replicate consensus)
└── ...                      # engine outputs (poses .pdbqt, logs, .dlg, maps)
```

The Excel and PNG/SVG files are written by built-in writers — no openpyxl,
no matplotlib needed.

## Reproducibility

- **Seeds**: one explicit seed per replicate (replicate *i* uses seed+i-1),
  recorded per pose in `all_poses.csv`.
- **`run_manifest.json`**: settings, every job (command line, seed, exit
  code, outputs) and the final ranking — a complete record of the run.
- **`vina_commands.txt` / `gpu_commands.txt`**: the exact engine commands,
  ready to re-run by hand.
- **JSON presets**: `--save-config my_preset.json` / `--config my_preset.json`
  (also usable from the wizard); the last settings are remembered in
  `~/.adtx_manager.json`.
- **`--report-only DIR`**: recompute the whole analysis (ranking, statistics,
  interactions, charts, Excel) from a previous run's outputs.

## Troubleshooting

| Symptom | Fix |
|---------|-----|
| `AutoDock Vina: not found` | Install Vina and put it on the PATH, set `VINA_EXE`, or pass `--vina PATH` (the wizard can also browse for it) |
| `AutoDock-GPU: not found (optional)` | Only needed with `--engine gpu`: install it, set `AUTODOCK_GPU_EXE` or pass `--gpu PATH` |
| Ligands are skipped with "no converter available" | Your library is not PDBQT: install Open Babel or Meeko, or pre-convert with `--prepare-ligands` |
| `--score-only` complains about missing poses | Pass `--ligand pose.pdbqt` or `--ligands-dir folder` with the poses to rescore |
| GPU maps fail | Install autogrid and pass `--autogrid PATH`, or point `--maps` to an existing `.maps.fld` |
| A run seems stuck | Engine processes are tracked and terminated cleanly on Ctrl-C; check `run_manifest.json` for the exact command of each job |
| Repeated runs pick up old inputs | Explicit flags win over saved settings; check the settings summary printed before every run (and `~/.adtx_manager.json`) |
| Want the same analysis with new parameters | Don't re-dock: `--report-only` regenerates every report from the previous outputs |

## Citations

If you use these programs in your work, please cite the original papers:

**AutoDock Vina:**

> O. Trott, A. J. Olson, "AutoDock Vina: improving the speed and accuracy of
> docking with a new scoring function, efficient optimization and
> multithreading", *Journal of Computational Chemistry* 31 (2010) 455-461.
> DOI: [10.1002/jcc.21334](https://doi.org/10.1002/jcc.21334)

> J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli, "AutoDock Vina
> 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings",
> *J. Chem. Inf. Model.* 61 (2021) 3891-3898.
> DOI: [10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203)

**AutoDock-GPU:**

> D. Santos-Martins, L. Solis-Vasquez, A. F. Tillack, M. F. Sanner, A. Koch,
> S. Forli, "Accelerating AutoDock4 with GPUs and Gradient-Based Local
> Search", *J. Chem. Theory Comput.* 17 (2021) 1060-1073.
> DOI: [10.1021/acs.jctc.0c01006](https://doi.org/10.1021/acs.jctc.0c01006)

**AutoDock4 (scoring used by AutoDock-GPU, and AutoGrid):**

> G. M. Morris, R. Huey, W. Lindstrom, M. F. Sanner, R. K. Belew,
> D. S. Goodsell, A. J. Olson, "AutoDock4 and AutoDockTools4: Automated
> docking with selective receptor flexibility", *Journal of Computational
> Chemistry* 30 (2009) 2785-2791.
> DOI: [10.1002/jcc.21256](https://doi.org/10.1002/jcc.21256)

**Virtual screening good practices:**

> M. M. Jaghoori, B. Bleijlevens, S. D. Olabarriaga, "1001 Ways to run
> AutoDock Vina for virtual screening", *J. Comput.-Aided Mol. Des.* 30
> (2016) 237-249. DOI: [10.1007/s10822-016-9900-9](https://doi.org/10.1007/s10822-016-9900-9)

## Author

**Xavier Clemente García Cevallos**
B.S. Biology student, University of Cauca (Popayán, Colombia)
Coordinator, Development Biology & Neural Plasticity Research Seedbed

- Website: <https://xavierclementegarcia.github.io/>
- GitHub: <https://github.com/xavierclementegarcia>
- LinkedIn, ORCID and CVLAC profiles are linked from the website.

## License

Released under the [MIT License](LICENSE).
