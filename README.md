# SN2 Reaction DFT Automation Pipeline

An end-to-end automated pipeline that takes SMILES strings as input, generates physically valid 3D geometries via RDKit, constructs Gaussian 09 QST2 input files, and executes batch DFT calculations — producing a structured dataset for ML-based activation energy prediction.

## Pipeline Overview

```
SMILES strings (nucleophile + substrate)
    │
    ▼
[Step 1] custom_dataset_builder_full.py
    RDKit ETKDGv3 + MMFF94
    → 3D conformer generation for reactant & authentic product
    → Z-axis alignment + offset jitter to avoid linear singularities
    → .gjf files (QST2 format, 18 reactions)
    │
    ▼
[Step 2] run_gaussian_batch.py
    Gaussian 09W (B3LYP/6-31+G(d), QST2/Freq)
    → Resume-capable batch execution
    → .log files
    │
    ▼
[Step 3] parse_gaussian.py
    cclib
    → SCF energy, HOMO/LUMO, imaginary freq, Mulliken charges
    → dataset.csv
    │
    ▼
[Step 4 — in progress]
    Feature engineering + ML models (PyTorch / scikit-learn)
```

## Quick Start

```bash
# 1. Generate all 18 QST2 input files from SMILES
python src/custom_dataset_builder_full.py

# 2. Run Gaussian batch (requires Gaussian 09W at C:\G09W\g09.exe)
python src/run_gaussian_batch.py

# 3. Parse completed .log files into ML-ready CSV
python src/parse_gaussian.py

# Debug: run a single Gaussian job
python src/run_local_g09.py
```

## Reaction Design (18 reactions)

| Set | Variable | Reactions |
|-----|----------|-----------|
| **A** | Nucleophile (fixed substrate: CH₃Br) | OH⁻, SH⁻, CN⁻, N₃⁻, OCH₃⁻, SCH₃⁻, Formate⁻ |
| **B** | Steric bulk (fixed nucleophile: CN⁻) | Methyl, Ethyl, Propyl, Isobutyl, Isopropyl bromide |
| **C** | Electronic effect (para-substituted benzyl chlorides, N₃⁻) | H, OMe, Me, F, NO₂, CN |

Sets A–C are designed to independently probe **nucleophilicity**, **steric hindrance**, and **electronic effects** on the SN2 transition state.

## Automation Details

### Step 1 — Geometry Generation (`custom_dataset_builder_full.py`)

The core challenge is constructing physically valid **reactant and product geometries** for Gaussian's QST2 method, which requires both endpoints to find a transition state.

Key automated steps:
1. **3D conformer generation** — RDKit ETKDGv3 with `randomSeed=42` for reproducibility; MMFF94 force field optimization
2. **Authentic product construction** — RDKit `RWMol` removes the C–X bond, adds the C–Nu bond, and adjusts formal charges; `SanitizeMol` validates the product graph
3. **Z-axis alignment** — Rodrigues' rotation aligns the C–X (reactant) and C–Nu (product) axes to the canonical Z-axis, enabling consistent geometry across all reactions
4. **Offset jitter `[0.15, 0.15, 0]` Å** — Prevents 180° linear angle singularities for linear nucleophiles (CN⁻, N₃⁻) that cause Gaussian's internal coordinate engine to fail

### Step 2 — Batch Execution (`run_gaussian_batch.py`)

- Iterates over all `.gjf` files and calls `g09.exe` via `subprocess`
- **Resume capability**: checks the last 10 lines of existing `.log` files for `"Normal termination"` — already-completed jobs are skipped automatically
- Sets `GAUSS_EXEDIR` and `GAUSS_SCRDIR` environment variables required by Gaussian
- Reports per-job success/failure with `tqdm` progress bar

### Step 3 — Log Parsing (`parse_gaussian.py`)

Uses `cclib` to extract from each `.log`:

| Feature | cclib attribute |
|---------|----------------|
| SCF energy (eV) | `scfenergies[-1]` |
| Imaginary frequency | `vibfreqs[0]` (if < 0) |
| HOMO / LUMO (eV) | `moenergies[0][homos[0]]` |
| Mulliken charges | `atomcharges['mulliken']` |
| Dipole moment (Debye) | `moments[1]` |

TS validity (`is_valid_ts`) is flagged when exactly one negative frequency is found.

## Computational Protocol

```
#p b3lyp/6-31+g(d) opt=(qst2,calcfc,cartesian,maxcycles=100) freq scf=xqc
```

| Keyword | Reason |
|---------|--------|
| `qst2` | Two-endpoint TS search |
| `calcfc` | Compute initial force constants — required for QST2 optimizer stability |
| `cartesian` | Bypasses redundant internal coordinate generation (`l101.exe`) which fails for linear nucleophiles and large substrates |
| `maxcycles=100` | QST2 needs more steps than standard optimization (default 36 is insufficient) |
| `scf=xqc` | Robust SCF convergence for anions and large π-systems |

## Repository Structure

```
sn2_reaction_reaction_wall/
├── src/
│   ├── custom_dataset_builder_full.py  # Step 1: SMILES → .gjf
│   ├── run_gaussian_batch.py           # Step 2: .gjf → .log (batch)
│   ├── parse_gaussian.py               # Step 3: .log → dataset.csv
│   └── run_local_g09.py                # Single-job debug runner
├── data/
│   └── raw/gaussian_inputs/
│       ├── *.gjf                       # Generated QST2 inputs (18 reactions)
│       └── *.log                       # Gaussian output logs
├── open_dataset/
│   ├── sn2_reactions.npz               # Public reference dataset (gitignored, ~114 MB)
│   ├── open_data_100_rxn.csv           # 100-sample extract
│   ├── read_data.py
│   ├── explore_dataset.py
│   └── extract_100.py
├── requirements.txt
└── README.md
```

## Requirements

- **Gaussian 09W** (Windows): `C:\G09W\g09.exe`
- Python 3.9+: see `requirements.txt`

```bash
pip install -r requirements.txt
```

## Status

| Phase | Status |
|-------|--------|
| Reaction design (18 reactions) | ✅ Complete |
| QST2 input generation | ✅ Complete |
| Gaussian batch calculations | ⏳ 15/18 converged |
| Log parsing pipeline | ⏳ Ready — awaiting full convergence |
| Feature engineering | 🔲 Not started |
| ML models (PyTorch / sklearn) | 🔲 Not started |
