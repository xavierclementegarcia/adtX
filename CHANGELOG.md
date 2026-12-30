# Changelog

## [1.0.0] - 2026-12-30

Initial public release of adtX-Manager as a standalone, single-file,
dependency-free Python package.

### Added

**Engine management**
- Dual docking-engine support: **AutoDock Vina** and **AutoDock-GPU**
  (Windows / Linux / macOS), selectable at any time.
- Automatic detection of AutoDock Vina, AutoDock-GPU, autogrid, Open Babel,
  Meeko and MGLTools: PATH scan plus the common install locations of each
  program, `VINA_EXE` / `AUTODOCK_GPU_EXE` environment variables and explicit
  paths; every located binary is verified with a version probe before use.
- Persistent configuration in `~/.adtx_manager.json` (overridable with
  `ADT_CONFIG`), including automatic migration of the legacy
  ADT-Manager / AutoDock-Vina-Manager config files.
- `--check-setup` report with the detection status of every engine/converter
  and the corresponding download links.

**Virtual screening orchestration**
- Whole-library screening in two process engines: **parallel** (one engine
  process per ligand, thread pool) or **engine-native batch mode** (Vina
  `--batch` and AutoDock-GPU filelist).
- Automatic ligand staging: PDBQT libraries run as-is; SDF/SD, MOL2, MOL and
  PDB ligands are converted on the fly (Meeko preferred for SDF, then Open
  Babel); SMILES get 3D coordinates generated (`--gen3d`).
- Grid box by center/size (shared by both engines); GPU affinity maps
  generated with autogrid (`.gpf` built from the settings, with a maps
  fingerprint to reuse identical maps across ligands).
- Tracked engine processes with clean termination on Ctrl-C; per-job command
  lines, exit codes, logs and outputs recorded.

**Docking modes**
- Virtual screening (`--ligands-dir`), single-ligand docking (`--ligand`) and
  **rescoring** of existing poses (`--score-only`, Vina only, with optional
  `--autobox` around each pose).
- Flexible residues (`--flex`) and precomputed affinity maps (`--maps`) for
  Vina; ad4 scoring support.
- Every Vina scoring weight exposed as a flag (vina, vinardo and ad4 groups
  plus the shared macrocycle `--weight-glue`).
- AutoDock-GPU LGA search fully parameterized: `--nrun`, `--nev`, `--ngen`,
  `--lsmet` (ADADELTA / Solis-Wets), `--lsit`, `--psize`, `--heuristics`,
  `--autostop` and `--devnum` (OpenCL/CUDA device).

**Replicates and statistics**
- Independent replicates per ligand (`--replicates`) with deterministic
  seeds (replicate *i* uses seed+i-1).
- Per-ligand best/mean affinity, SD, SEM, **95 % confidence interval**
  (t-distribution) and CV; replicate-to-replicate RMSD (in-place, same frame
  of reference) and RMSD of the best pose vs. the input conformation.
- **Ki estimation** from the docking score (Ki = e^(ΔG/RT), temperature
  configurable) for best and mean affinities.
- **Ligand efficiency** (affinity / heavy atoms, best and mean) computed from
  the PDBQT atoms (molecular weight also estimated from the pose files).
- Hit flagging at a user-defined affinity cutoff (`--hit-cutoff`) across the
  console ranking and every report.

**Interaction analysis (pure Python, no external tools)**
- Per-pose and per-replicate analysis of the docked complexes against the
  receptor: hydrogen bonds (D···A ≤ 3.5 Å; H···A ≤ 2.6 Å and D-H···A ≥ 120°
  when hydrogens are known), hydrophobic contacts (C···C ≤ 4.0 Å), salt
  bridges (≤ 4.0 Å, |Gasteiger charge| ≥ 0.45), pi-pi stacking (centroid
  ≤ 5.5 Å, plane angle ≤ 30°), pi-cation (≤ 6.0 Å) and halogen bonds
  (X···A ≤ 4.0 Å, C-X···A ≥ 120°) — PLIP-like geometric criteria.
- Bond inference, aromatic-ring perception (ligand and receptor) and spatial
  grid for the receptor; polar hydrogens attached for the geometry checks.
- Per-residue interaction frequencies (pocket **hotspots**) and per-ligand
  consensus across replicates: union of residues, mean contact distances and
  **persistence %**.
- Up to 5 000 poses analyzed per run (`--no-interactions` to skip).

**Exports**
- Receptor+ligand **complex `.pdb` export** (one per pose or best pose per
  ligand/replicate), ready for PyMOL / LigPlot+ / PLIP / Discovery Studio.
- **LigPlot-style `.svg` vector diagrams** (built-in SVG writer): one per
  ligand, the consensus of all its replicates drawn over its best pose,
  residues colored by persistence (100 / 75-100 / 50-75 / <50 %).

**Reports**
- Console ranking (top N, hits flagged) and energy histogram in the terminal.
- `ranked_hits.csv` (one row per ligand with all statistics),
  `all_poses.csv` (one row per pose: affinity, RMSD, seed, interaction
  counts) and `interactions.csv` (atom-level interaction detail).
- `ranked_hits.xlsx`: multi-sheet Excel workbook (ranking, poses,
  interactions, run configuration) with automatic result charts and
  interaction charts — written by a **built-in XLSX writer** (no openpyxl
  needed).
- `charts_summary.png` and `interactions_summary.png` rendered by a
  **built-in PNG canvas** (pure Python, zlib only).
- `run_manifest.json` (settings, jobs, ranking and citations — the complete
  record of the run) and `vina_commands.txt` / `gpu_commands.txt` with the
  exact engine command of every job.
- `--report-only DIR`: regenerate every report (ranking, statistics,
  interactions, charts, Excel) from the outputs of a previous run, without
  re-docking.

**Preparation module**
- Receptor preparation PDB → PDBQT via Meeko (`mk_prepare_receptor`,
  including flexible-residue specifications like `A:42,B:23`), MGLTools
  (`prepare_receptor4.py`) or Open Babel, with a tolerant mode that deletes
  incomplete residues instead of failing.
- Ligand library conversion to PDBQT (`--prepare-ligands`), from the wizard
  or the console.

**Interface and usability**
- Interactive wizard (default without arguments): engine selection menu,
  virtual screening / single / rescore flows, preparation module, engine and
  executable configuration, docking parameters menu (grid, search settings,
  scoring weights) with live summaries, built-in **user guide** (8 sections)
  and About/citations page.
- Full command-line interface with grouped help, JSON settings presets
  (`--save-config` / `--config`), non-interactive `--yes` (auto-assumed when
  stdin is not a terminal, for pipelines/HPC) and a settings summary printed
  before every run for confirmation.
- Settings remembered between sessions; explicit flags always win over stale
  persisted values.
- Cross-platform console UI: Unicode block logo with ASCII fallback, ANSI
  colors with `NO_COLOR` support, terminal-width-aware tables and panels.

**Packaging**
- Single-file program (`adtX.py`), standard library only — zero Python
  dependencies, including the Excel/PNG/SVG writers.
- Installable with pip (console entry point `adtx-manager`) and with conda
  (recipe included as `meta.yaml`, `noarch: python`, no run dependencies).
- Packaging metadata: pyproject.toml, MIT LICENSE and README.
