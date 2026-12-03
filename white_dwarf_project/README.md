# White Dwarf Planet Survival Project

## Research Question

**How does a distant brown-dwarf companion influence the survival of an Earth-mass planet as its host star evolves into a white dwarf?**

Inspired by the microlensing system **KMT-2020-BLG-0414L** described in [Zhang et al. (2024)](Sources/Earth-Mass-Planet-and-Brown-dwarf.pdf), this project couples two AMUSE physical regimes:

1. **Stellar evolution (`SeBa`)**: Evolves a $1.2\,M_\odot$, $Z = 0.02$ progenitor star from the Zero-Age Main Sequence (ZAMS) through the Red Giant Branch (RGB), Asymptotic Giant Branch (AGB), and into the White Dwarf (WD) stage (`M_WD ≈ 0.5402 M☉`).
2. **Secular & tidal orbital dynamics (`SecularMultiple`, checked against `Huayno`)**: Evolves a $1.9\,M_\oplus$ planet—isolated or perturbed by a $27\,M_{\mathrm{Jup}}$ brown-dwarf companion—under stellar mass loss, Lidov–Kozai secular perturbations (quadrupole + octupole), general relativistic precession, and equilibrium stellar/planetary tides (constant viscous timescale and evolving-envelope Hurley tides).

For full results across all 128 production configurations (214 integrations), see [`docs/Planet_Survival_Results.md`](docs/Planet_Survival_Results.md). For detailed campaign reproduction notes, see [`docs/HowToRun_Planet_Survival.md`](docs/HowToRun_Planet_Survival.md).

---

## Directory Structure

```text
white_dwarf_project/
├── README.md                              # This guide
├── pipeline/                              # Standalone .py scripts converted from notebooks 00–06
│   ├── 00_environment_check.py            # Step 0: Verify AMUSE + SeBa / Huayno / SecularMultiple
│   ├── 01_stellar_evolution.py            # Step 1: SeBa pilot, uniform (16–128) & AGB (512–2048) tracks
│   ├── 02_isolated_planet.py              # Step 2: Adiabatic mass-loss expansion & crossing boundary
│   ├── 03_brown_dwarf_dynamics.py         # Step 3: Fixed-mass Lidov–Kozai & Huayno N-body validation
│   ├── 04_mass_loss_coupling.py           # Step 4: Coupled SeBa -> SecularMultiple AGB validation
│   ├── 05_tides.py                        # Step 5: Equilibrium tidal controls & evolving-AGB checks
│   └── 06_full_history.py                 # Step 6: Full-history isolated vs. triple comparison & replay
├── scripts/                               # Production 214-job planet-survival campaign CLI
│   ├── survival.py                        # Main CLI entry point (plan / pilot / prepare / run / collect)
│   ├── campaign.py                        # Expands TOML config into independent case–resolution jobs
│   ├── stellar_track.py                   # Generates & verifies the shared SeBa AGB-2048 driver NPZ
│   ├── orbit_worker.py                    # Runs one case–resolution job with locking & checkpointing
│   ├── survey_orbits.py                   # Core SecularMultiple tidal + mass-loss orbital integrator
│   └── collect_results.py                 # Aggregates completed runs into CSV & compares to reference
├── configs/
│   └── survival_reference.toml            # Reference physics, tolerances, and all 7 campaign suites
├── src/
│   ├── diagnostics.py                     # Pericentre discrepancy decomposition (Δa vs. Δe)
│   └── test_diagnostics.py                # Unit test for diagnostics.py
├── tests/
│   └── test_campaign.py                   # Offline regression tests for schedule, physics & CLI
├── notebooks/                             # Original exploratory Jupyter notebooks (00–06)
├── docs/
│   ├── HowToRun_Planet_Survival.md        # Detailed reproduction guide for the 214-job campaign
│   └── Planet_Survival_Results.md         # Result tables for the 72-case survey + 56 follow-up cases
├── data/
│   └── planet_survival_results.csv        # Collected campaign summary table (runtime outputs also go here)
├── reference/
│   ├── planet_survival_results.csv        # Archived reference CSV used by `survival.py collect --compare`
│   └── run.json                           # Archived notebook-06 reference run settings & timing
├── figures/                               # Generated PDF/PNG figures from pipeline scripts
└── Sources/                               # Literature PDFs used for the investigation
```

---

## Installation & Environment Setup

### Requirements

- **Python 3.11 or later**
- **NumPy** and **Matplotlib**
- **AMUSE framework** (`v2026.3.0` used for the reference work) with compiled community workers:
  - **`amuse-seba`** (stellar evolution — required for `pipeline/00`, `01`, and `scripts/survival.py prepare/pilot/run`)
  - **`amuse-secularmultiple`** (secular & tidal orbital dynamics — required for `pipeline/03`–`06` and `scripts/survival.py pilot/run`)
  - **`amuse-huayno`** (optional direct N-body worker — used by `pipeline/03_brown_dwarf_dynamics.py` unless `--skip-direct-validation` is passed)

The simulation scripts use the AMUSE `sockets` channel by default. Note that `scripts/survival.py plan`, `scripts/survival.py collect`, and `tests/test_campaign.py` require only the Python standard library (plus NumPy for `plan --driver` and `src/test_diagnostics.py`).

### Installing AMUSE on a New Machine (Linux, macOS, or Windows WSL)

Run the following in a directory **separate** from this repository (substitute your Python 3.11+ executable if needed):

```bash
git clone --depth 1 --branch v2026.3.0 https://github.com/amusecode/amuse.git
cd amuse
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip wheel numpy matplotlib
./setup
```

Follow the OS-specific compiler, MPI, and library prerequisite instructions printed by `./setup`, then install the framework and required community codes:

```bash
./setup install amuse-framework
./setup install amuse-seba amuse-secularmultiple
# Optional: only needed for direct N-body validation in pipeline/03_brown_dwarf_dynamics.py
./setup install amuse-huayno
```

For Conda or platform-specific MPI setups, see the [official AMUSE installation guide](https://amuse.readthedocs.io/en/latest/install/installing.html).

---

## How to Run the Code (Script Execution Order)

All commands below assume you have activated your AMUSE environment and opened a terminal in **`white_dwarf_project/`**:

```bash
cd /path/to/AMUSE-Assignements/white_dwarf_project
```

There are **two complementary Python workflows**:

- **Workflow A (`pipeline/00`–`06`)**: Step-by-step `.py` scripts converted directly from `notebooks/00`–`06`. Run these in numerical order to verify the environment, build and test each physical ingredient incrementally, and generate validation plots.
- **Workflow B (`scripts/survival.py`)**: The automated multi-process campaign CLI that reproduces the full **214-job planet-survival dataset** (72-case main survey + 56 KMT-2020-BLG-0414 follow-up cases) from scratch.

---

### Workflow A — Step-by-Step Pipeline Scripts (`pipeline/`)

Every script in `pipeline/` supports `--help`, automatically locates `white_dwarf_project/`, and saves figures to `figures/` in headless mode by default (pass `--show` to open interactive Matplotlib windows).

| Order | Script | Depends On | What It Does | Typical Runtime |
| :---: | :--- | :--- | :--- | :--- |
| **0** | [`pipeline/00_environment_check.py`](pipeline/00_environment_check.py) | — | Verifies AMUSE units, runs a 1 Myr SeBa smoke test, and checks for `huayno` and `secularmultiple`. | ~5 s |
| **1** | [`pipeline/01_stellar_evolution.py`](pipeline/01_stellar_evolution.py) | Step 0 | Evolves the $1.2\,M_\odot$ star: pilot track (`data/stellar_track_pilot.npz`), uniform refinements 16/32/64/128, and mixed AGB refinements 512/1024/2048. | ~1–2 min without fine AGB; ~1–2 h with fine AGB |
| **2** | [`pipeline/02_isolated_planet.py`](pipeline/02_isolated_planet.py) | Step 1 (`data/stellar_track_pilot.npz`) | Computes adiabatic orbital expansion and the geometric envelope-crossing boundary (`a_0 ≈ 0.818 au`). | ~2 s |
| **3** | [`pipeline/03_brown_dwarf_dynamics.py`](pipeline/03_brown_dwarf_dynamics.py) | Step 0 | Fixed-mass Lidov–Kozai quadrupole sweep, conservation checks, octupole comparison, and optional Huayno N-body check. | ~1–5 min |
| **4** | [`pipeline/04_mass_loss_coupling.py`](pipeline/04_mass_loss_coupling.py) | Step 1 (`data/stellar_sampling_runs/`) | Validates SeBa → SecularMultiple mass-loss transfer, runs the 8-case AGB-window triple pilot, and decomposes pericentre differences across stellar refinements (32 vs. 64 vs. 128). | ~5–15 min |
| **5** | [`pipeline/05_tides.py`](pipeline/05_tides.py) | Step 0 (archived AGB data optional) | Inspects archived AGB tidal results; optional flags run live equilibrium-tide binary controls (`--run-short-tides`), frozen-giant triples (`--run-giant-triple`), or the full AGB benchmark (`--run-pc-benchmark`). | <5 s default; seconds to ~2 h with live flags |
| **6** | [`pipeline/06_full_history.py`](pipeline/06_full_history.py) | Step 0 (archived full-history data optional) | Plots peak eccentricity offsets (`figures/06_peak_offsets.pdf`) and inspects archived full-history runs; optional flags replay the first 50 Myr (`--run-early-comparison`) or a full 2048/n2 triple (`--run-full-triple`). | <5 s default; minutes to ~4–5 h with live flags |

#### Recommended Command Sequence (Workflow A)

```bash
# 0. Verify AMUSE & SeBa
python pipeline/00_environment_check.py

# 1. Generate stellar evolution tracks (add --skip-fine-agb for a quick run without the 512/1024/2048 AGB tracks)
python pipeline/01_stellar_evolution.py --skip-fine-agb

# 2. Isolated planet adiabatic expansion & crossing boundary (uses output of Step 1)
python pipeline/02_isolated_planet.py

# 3. Fixed-mass brown-dwarf Lidov–Kozai & Huayno validation (add --skip-direct-validation if Huayno is not installed)
python pipeline/03_brown_dwarf_dynamics.py

# 4. Coupled mass loss during the AGB (uses refined tracks from Step 1)
python pipeline/04_mass_loss_coupling.py

# 5. Tidal friction controls (seconds with --run-short-tides; add --run-giant-triple for 5 Myr giant test)
python pipeline/05_tides.py --run-short-tides

# 6. Full-history offset analysis (saves figures/06_peak_offsets.pdf; add --run-early-comparison if data/examples/06_early_triple.npz is present)
python pipeline/06_full_history.py
```

Pass `--help` to any script (e.g., `python pipeline/01_stellar_evolution.py --help`) to see all options (`--workers`, `--stellar-run`, `--show`, `--project-root`, etc.).

---

### Workflow B — Production 214-Job Planet-Survival Campaign (`scripts/survival.py`)

[`scripts/survival.py`](scripts/survival.py) is the single CLI entry point that orchestrates the internal modules in `scripts/`:
- `campaign.py` — parses `configs/survival_reference.toml` into 214 case–resolution jobs
- `stellar_track.py` — runs SeBa to build the shared AGB-2048 `stellar_driver.npz` (including convective-envelope columns for Hurley tides)
- `orbit_worker.py` & `survey_orbits.py` — run each orbital integration in its own AMUSE process with file locking and periodic wall-time checkpoints
- `collect_results.py` — aggregates finished jobs into `planet_survival_results.csv` and optionally compares them against `reference/planet_survival_results.csv`

Run the `survival.py` subcommands in the following order:

#### Step 1 — Inspect the Campaign Plan (`plan`)

```bash
python scripts/survival.py plan
```

Lists all 7 suites (128 unique configurations, 214 scheduled jobs). Add `--list` to print every case label and resolution, or filter with `--suite`, `--case`, and `--level`:

```bash
python scripts/survival.py plan --suite kmt-eccentric --level n2 --list
```

#### Step 2 — Run a Fast End-to-End Pilot (`pilot`)

```bash
python scripts/survival.py pilot --suite survey --case a1_isolated a1_i60 --level n1 --age-myr 1 --jobs 2
```

Generates the first 1 Myr of SeBa stellar evolution from scratch and runs two SecularMultiple orbits concurrently (~2 s total). With reference settings, each job finishes with **78 integrated states and 11 saved rows** under `data/survival_campaign/pilots/1.0Myr/`.

#### Step 3 — Generate the Shared Full Stellar Driver (`prepare`)

```bash
python scripts/survival.py prepare
```

Evolves the reference $1.2\,M_\odot$, $Z=0.02$ star once through 100 yr past the first WD state (pre-AGB refinement 128, AGB refinement 2048, WD step 0.5 yr; 1,668,280 samples, ~115 MiB) and writes `data/survival_campaign/stellar_driver.npz`. Budget roughly **35–60 minutes** on a modern CPU.

If you already have an archived five-column `driver.npz`, you can verify your local SeBa build against it:

```bash
python scripts/survival.py prepare --verify-against /path/to/driver.npz
```

#### Step 4 — Run Production Orbits (`run`)

Start with a quick production check—the 1 au, 90° case reaches surface contact early (~0.2329511 Myr) at both `n1` and `n2`:

```bash
python scripts/survival.py run --suite survey --case a1_i90 --jobs 2
```

To run a specific follow-up case or save a dense history (`--history-stride 1`) into a separate output directory:

```bash
python scripts/survival.py run --suite survey --case a1_i60 --level n2 --history-stride 1 \
  --driver data/survival_campaign/stellar_driver.npz --output data/survival_dense --jobs 1
```

To run the **entire 214-job campaign** (`run` prepares the star automatically if `stellar_driver.npz` does not yet exist):

```bash
python scripts/survival.py run --jobs auto
```

- **Resume after interruption**: Re-run the exact same `run` command. Completed jobs are skipped and interrupted jobs resume from their latest `checkpoint.json` (saved every 60 s of wall time by default).
- **Custom output disk**: Pass `--output /path/to/campaign` after every subcommand (`prepare`, `run`, `collect`).
- **Custom physics / grid**: Copy `configs/survival_reference.toml`, edit the copy, and pass `--config configs/my_campaign.toml`.

#### Step 5 — Collect Results & Compare to Reference (`collect`)

```bash
python scripts/survival.py collect --compare
```

Writes `data/survival_campaign/planet_survival_results.csv` (one row per completed job) and `data/survival_campaign/reference_comparison.csv` (signed differences vs. `reference/planet_survival_results.csv`).

---

### Campaign Suites, Budgets & Output Layout

| Suite | Configurations | `n1` | `n2` | `n2_tight` | Save Every |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `survey` · planet distance (0.8–5 au) & inclination (isolated, 0°–120°) | 72 | 72 | 72 | 0 | 8 states |
| `kmt` · companion distance (15/20 au) & tidal controls | 20 | 20 | 0 | 0 | 8 states |
| `kmt-finite` · 30 and 100 yr stellar viscous timescales | 4 | 4 | 0 | 0 | 8 states |
| `kmt-adaptive` · selected weak-tide branches (300/1000 yr, planet-only) | 4 | 4 | 3 | 3 | 8 states |
| `kmt-inclinations` · intermediate inclinations (30°–50°) & isolated control | 4 | 4 | 3 | 2 | 8 states |
| `kmt-eccentric` · eccentric companion ($e_{\mathrm{out}} = 0.1, 0.3$) & $\omega_{\mathrm{out}}$ | 16 | 16 | 2 | 0 | 16 states |
| `kmt-envelope` · evolving-envelope Hurley stellar tides | 8 | 8 | 1 | 0 | 16 states |
| **Total** | **128** | **128** | **81** | **5** | — |

- **Disk space**: Budget ~**40 GiB** for the complete 214-job campaign at reference save strides (up to 35.54 GiB planned history arrays + 115 MiB driver + logs). Estimate exact storage for any selection with `python scripts/survival.py plan --driver data/survival_campaign/stellar_driver.npz`.
- **Compute time**: The 144 main-survey jobs require ~**698 serial job-hours** (~87 hours on 8 workers). Each job runs in its own single-threaded process; `--jobs auto` budgets 2 GiB RAM per worker + 1 GiB for the host (or override with `--jobs N`).
- **Key outputs** under `data/survival_campaign/` (or `--output`):
  - `stellar_driver.npz` — shared SeBa track (mass, radius, luminosity, stellar type, convective envelope)
  - `campaign.json` — resolved TOML config and SHA-256 fingerprint of the driver
  - `runs/<suite>/<case>/<level>/` — `job.json`, `worker.log`, `checkpoint.json`, `run.json`, `history.npy`, `summary.json`
  - `planet_survival_results.csv` & `reference_comparison.csv` — aggregated results and validation diffs

To inspect the valid prefix of any saved orbital trajectory without loading the entire file into RAM:

```python
import json
from pathlib import Path
import numpy as np

case = Path("data/survival_campaign/runs/survey/a1_i90/n2")
run = json.loads((case / "run.json").read_text())
history = np.load(case / "history.npy", mmap_mode="r", allow_pickle=False)[:run["n_saved"]]
print(history.dtype.names)
print(history[["age_Myr", "a_in_AU", "e_in", "clearance_AU"]][-1])
```

---

## Verification & Automated Tests

Run the offline campaign regression suite (no AMUSE workers required) from **`white_dwarf_project/`**:

```bash
python -m unittest discover -s tests -v
```

If you have the optional archived `driver.npz`, enable the full-track coupling-count check:

```bash
SURVIVAL_REFERENCE_DRIVER=/path/to/driver.npz python -m unittest discover -s tests -v
```

Run the pericentre decomposition diagnostics unit test from the **repository root** (`..`):

```bash
PYTHONPATH=.. python src/test_diagnostics.py
```

---

## Key Terminology & Parallelization Notes

<details>
<summary>Glossary of AMUSE & numerical terms used in the scripts and notebooks</summary>

### The Input Star

| Term | Meaning |
| :--- | :--- |
| **Stellar track / stellar driver** | Saved stellar properties over time (mass, radius, luminosity, convective envelope) that drive orbital evolution. |
| **Source knots / stellar knots** | The saved sample times and values in the SeBa output table. |
| **Piecewise-linear history** | Linear interpolation between neighbouring stellar knots, giving constant mass- and radius-change rates on each source interval. |
| **One-way coupling / replay** | Evolving orbits using a precomputed stellar track; orbital evolution does not feed back into SeBa. |

### Numerical Settings

| Term | Meaning |
| :--- | :--- |
| **Requested steps / stellar refinement** | Spacing of times requested from SeBa (distinct from its internal timesteps). Refinement $N$ divides the phase-specific base step by $N$. |
| **Mixed schedule (`pre128_agb2048`)** | Uses refinement 128 prior to the AGB, then switches to refinement 2048 during the AGB, followed by 0.5 yr steps for 100 yr into the WD stage. |
| **Coupling intervals (`n1`, `n2`)** | Subdivisions on which SecularMultiple advances with updated stellar rates; `n2` halves every `n1` interval. |
| **Tight solver (`n2_tight`)** | Same `n2` coupling grid with `rtol` ($10^{-14} \to 10^{-15}$) and eccentricity `atol` ($10^{-16} \to 10^{-17}$) divided by 10. |
| **Model stop** | Integration stops when $P_{\mathrm{out}} / t_{\mathrm{LK}} > 0.01$ (<100 outer orbits per Lidov–Kozai timescale), where double-averaging loses accuracy. |

</details>

<details>
<summary>Solver parallelization summary</summary>

| AMUSE Code | Used In | Parallelism Strategy |
| :--- | :--- | :--- |
| **SecularMultiple** | `pipeline/03`–`06`, `scripts/survival.py` | CPU-only per worker; independent orbital configurations run concurrently across processes (`--jobs N`), which is the main speedup for the 214-job survey. |
| **SeBa** | `pipeline/00`–`01`, `scripts/stellar_track.py` | Single-threaded per track; independent refinement levels run in parallel in `01_stellar_evolution.py` (`--workers N`), and the full campaign prepares one shared star once. |
| **Huayno** | `pipeline/03` (direct N-body check) | Supports OpenMP CPU / optional OpenCL GPU workers; the 3-body validation system is small enough to run directly on CPU. |

</details>
