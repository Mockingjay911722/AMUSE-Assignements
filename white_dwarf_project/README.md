# White Dwarf Planet Survival Project

## Research Question

**How does a distant brown-dwarf companion influence the survival of an Earth-mass planet as its host star evolves into a white dwarf?**

Inspired by the microlensing system **KMT-2020-BLG-0414L** described in [Zhang et al. (2024)](Sources/Earth-Mass-Planet-and-Brown-dwarf.pdf), this project couples two AMUSE physical regimes:

1. **Stellar evolution (`SeBa`)**: The baseline model evolves a $1.2\,M_\odot$, $Z = 0.02$ progenitor star from the Zero-Age Main Sequence (ZAMS) through the Red Giant Branch (RGB), Asymptotic Giant Branch (AGB), and into the White Dwarf (WD) stage (`M_WD ≈ 0.5402 M☉`).
2. **Secular & tidal orbital dynamics (`SecularMultiple`, checked against `Huayno`)**: Evolves a $1.9\,M_\oplus$ planet—isolated or perturbed by a $27\,M_{\mathrm{Jup}}$ brown-dwarf companion—under stellar mass loss, Lidov–Kozai secular perturbations (quadrupole + octupole), general relativistic precession, and equilibrium stellar/planetary tides (constant viscous timescale and evolving-envelope Hurley tides).

The [project results CSV](data/planet_survival_results.csv) contains all **284 production integrations**. They include the original planet-distance and inclination survey, tests of the stellar and orbital parameters, and follow-up comparisons with the observed microlensing geometry. The [results guide](docs/Planet_Survival_Results.md) explains the findings and every CSV column. The [run guide](docs/HowToRun_Planet_Survival.md) shows how to reproduce a model or define a batch.

---

## Installation and environment setup

### Requirements

- **Python 3.11 or later**
- **NumPy** and **Matplotlib**
- **AMUSE framework** (`v2026.3.0` used for the reference work) with compiled community workers:
  - **`amuse-seba`** (stellar evolution — required for `pipeline/00`, `01`, and `scripts/survival.py prepare/pilot/run`)
  - **`amuse-secularmultiple`** (secular & tidal orbital dynamics — required for `pipeline/03`–`06` and `scripts/survival.py pilot/run`)
  - **`amuse-huayno`** (optional direct N-body worker — used by `pipeline/03_brown_dwarf_dynamics.py` unless `--skip-direct-validation` is passed)

The simulation scripts use the AMUSE `sockets` channel by default. The catalogue and basic job planning work with the Python standard library. Planning with a driver, collecting long WD histories, and scoring models also require NumPy.

<details>
<summary>Installing AMUSE on a New Machine (Linux, macOS, or Windows WSL)</summary>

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

</details>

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
├── scripts/                               # Production planet-survival and geometry scripts
│   ├── survival.py                        # CLI to list, run, collect, score and animate models
│   ├── model_catalog.py                   # Resolves presets, aliases, groups and numerical levels
│   ├── model_runner.py                    # Schedules stellar tracks, orbits and WD continuations
│   ├── geometry_score.py                  # Projects saved orbits onto the five observed quantities
│   ├── campaign.py                        # Expands TOML config into independent case–resolution jobs
│   ├── stellar_track.py                   # Generates & verifies the shared SeBa AGB-2048 driver NPZ
│   ├── orbit_worker.py                    # Runs one case–resolution job with locking & checkpointing
│   ├── survey_orbits.py                   # Core SecularMultiple tidal + mass-loss orbital integrator
│   └── collect_results.py                 # Aggregates completed runs into CSV & compares to reference
├── configs/
│   ├── survival_reference.toml            # Physics and numerical settings of the original suites
│   ├── model_catalog.csv                  # Additional preset definitions and source aliases
│   ├── single_system.toml                 # Editable one-system example
│   └── example_groups.toml                # Editable batch selection
├── src/
│   ├── diagnostics.py                     # Pericentre discrepancy decomposition (Δa vs. Δe)
│   └── test_diagnostics.py                # Unit test for diagnostics.py
├── tests/                                 # Regression tests for the catalogue, CLI, simulations and scoring
├── notebooks/                             # Development notebooks (00–06) and plots of project results (07)
├── docs/
│   ├── HowToRun_Planet_Survival.md        # Model selection, reproduction, parallel runs and storage
│   └── Planet_Survival_Results.md         # Scientific results and CSV column definitions
├── data/
│   ├── planet_survival_results.csv        # Project results for rerun comparisons
│   └── geometry_time_bins.csv             # Time-bin measurements for the extended WD runs
├── reference/
│   └── run.json                           # Archived notebook-06 reference run settings & timing
├── figures/                               # Generated PDF/PNG figures from pipeline scripts
└── Sources/                               # Literature PDFs used for the investigation
```

---

## How to Run the Code (Script Execution Order)

All commands below assume you have activated your AMUSE environment and opened a terminal in **`white_dwarf_project/`**:

```bash
cd /path/to/AMUSE-Assignements/white_dwarf_project
```

There are **two complementary Python workflows**:

- **Workflow A (`pipeline/00`–`06`)**: Step-by-step `.py` scripts converted directly from `notebooks/00`–`06`. Run these in numerical order to verify the environment, build and test each physical ingredient incrementally, and generate validation plots.
- **Workflow B (`scripts/survival.py`)**: Select a planet-survival model from the catalogue, run a group of models in parallel, or specify new initial conditions. The catalogue covers all 284 integrations.

---

### Workflow A — Step-by-Step Pipeline Scripts (`pipeline/`)

Every script in `pipeline/` supports `--help`, automatically locates `white_dwarf_project/`, and saves figures to `figures/` in headless mode by default (pass `--show` to open interactive Matplotlib windows).

| Order | Script | Depends On | What It Does |
| :---: | :--- | :--- | :--- |
| **0** | [`pipeline/00_environment_check.py`](pipeline/00_environment_check.py) | — | Verifies AMUSE units, runs a 1 Myr SeBa smoke test, and checks for `huayno` and `secularmultiple`. |
| **1** | [`pipeline/01_stellar_evolution.py`](pipeline/01_stellar_evolution.py) | Step 0 | Evolves the $1.2\,M_\odot$ star: pilot track (`data/stellar_track_pilot.npz`), uniform refinements 16/32/64/128, and mixed AGB refinements 512/1024/2048. |
| **2** | [`pipeline/02_isolated_planet.py`](pipeline/02_isolated_planet.py) | Step 1 (`data/stellar_track_pilot.npz`) | Computes adiabatic orbital expansion and the geometric envelope-crossing boundary (`a_0 ≈ 0.818 au`). |
| **3** | [`pipeline/03_brown_dwarf_dynamics.py`](pipeline/03_brown_dwarf_dynamics.py) | Step 0 | Fixed-mass Lidov–Kozai quadrupole sweep, conservation checks, octupole comparison, and optional Huayno N-body check. |
| **4** | [`pipeline/04_mass_loss_coupling.py`](pipeline/04_mass_loss_coupling.py) | Step 1 (`data/stellar_sampling_runs/`) | Validates SeBa → SecularMultiple mass-loss transfer, runs the 8-case AGB-window triple pilot, and decomposes pericentre differences across stellar refinements (32 vs. 64 vs. 128). |
| **5** | [`pipeline/05_tides.py`](pipeline/05_tides.py) | Step 0 (archived AGB data optional) | Inspects archived AGB tidal results. Optional flags run live equilibrium-tide binary controls (`--run-short-tides`), frozen-giant triples (`--run-giant-triple`), or the full AGB benchmark (`--run-pc-benchmark`). |
| **6** | [`pipeline/06_full_history.py`](pipeline/06_full_history.py) | Step 0 (archived full-history data optional) | Plots peak eccentricity offsets (`figures/06_peak_offsets.pdf`) and inspects archived full-history runs. Optional flags replay the first 50 Myr (`--run-early-comparison`) or a full 2048/n2 triple (`--run-full-triple`). |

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

# 5. Tidal friction controls (add --run-giant-triple for the 5 Myr giant test)
python pipeline/05_tides.py --run-short-tides

# 6. Full-history offset analysis (saves figures/06_peak_offsets.pdf; add --run-early-comparison if data/examples/06_early_triple.npz is present)
python pipeline/06_full_history.py
```

Pass `--help` to any script (e.g., `python pipeline/01_stellar_evolution.py --help`) to see all options (`--workers`, `--stellar-run`, `--show`, `--project-root`, etc.).

---

### Workflow B — Run a planet-survival model

Use the run guide to preview a model, run a short pilot, and compare a full integration with the project results. It also covers custom models, batch selection, and scoring. [First run](docs/HowToRun_Planet_Survival.md#first-run) · [Running on multiple cores](docs/HowToRun_Planet_Survival.md#running-on-multiple-cores) · [Make a movie of a saved run](docs/HowToRun_Planet_Survival.md#make-a-movie-of-a-saved-run)

---

## Verification and automated tests

Run the offline campaign regression suite (no AMUSE workers required) from **`white_dwarf_project/`**:

```bash
python -m unittest discover -s tests -v
```

If you have the optional archived `driver.npz`, enable the full-track coupling-count check:

```bash
SURVIVAL_REFERENCE_DRIVER=/path/to/driver.npz python -m unittest discover -s tests -v
```

In the original validation, 30 short production reruns matched the archived outcomes, end ages, minimum clearances, peak eccentricities, and row counts. Separate checks exercised Hurley tides, checkpoint recovery, and a coarse run through the white-dwarf endpoint.

Run the pericentre decomposition diagnostics unit test from the repository root.

```bash
python -m white_dwarf_project.src.test_diagnostics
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
| **Coupling intervals (`n1`, `n2`, `n4`)** | Subdivisions on which SecularMultiple advances with updated stellar rates. Each `n1` interval is divided into two at `n2` or four at `n4`. |
| **Tight solver (`n2_tight`)** | Same `n2` coupling grid with `rtol` ($10^{-14} \to 10^{-15}$) and eccentricity `atol` ($10^{-16} \to 10^{-17}$) divided by 10. |
| **Model stop** | Integration stops when $P_{\mathrm{out}} / t_{\mathrm{LK}} > 0.01$ (<100 outer orbits per Lidov–Kozai timescale), where double-averaging loses accuracy. |

</details>

<details>
<summary>Solver parallelization summary</summary>

| AMUSE Code | Used In | Parallelism Strategy |
| :--- | :--- | :--- |
| **SecularMultiple** | `pipeline/03`–`06`, `scripts/survival.py` | CPU-only per worker; independent orbital configurations run concurrently across processes (`--jobs N`), which is the main speedup for a batch of models. |
| **SeBa** | `pipeline/00`–`01`, `scripts/stellar_track.py` | Single-threaded per track; independent refinement levels run in parallel in `01_stellar_evolution.py` (`--workers N`), and models with identical stellar settings can share a track. |
| **Huayno** | `pipeline/03` (direct N-body check) | Supports OpenMP CPU / optional OpenCL GPU workers; the 3-body validation system is small enough to run directly on CPU. |

</details>
