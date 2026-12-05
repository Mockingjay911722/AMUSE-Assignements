# Reproducing the white-dwarf planet-survival campaign

Use `scripts/survival.py` to rerun a model, compare it with the project results, or define a new system. The project includes 284 integrations. [Results guide](Planet_Survival_Results.md)

<details>
<summary>Setup and installation</summary>

For simulations, use Python 3.11 or later with NumPy, AMUSE, and the SeBa and SecularMultiple workers. Activate that environment before running the examples.

</details>

## First run

From `white_dwarf_project/`, preview the `bd10.5-i40` preset and run a short pilot. This is the 10.5 au brown dwarf with a 40° initial mutual inclination, labelled B2 in the original run. The pilot evolves the system for 1 Myr from stellar birth.

```bash
python scripts/survival.py plan --preset bd10.5-i40 --list
python scripts/survival.py pilot --preset bd10.5-i40 --level n1 --age-myr 1 --jobs 1
```

For the full integration, run both resolutions and compare the results. At `n2`, the orbit updates with the changing stellar input twice as often as at `n1`. The two jobs can overlap once the shared stellar track is ready.

```bash
python scripts/survival.py run --preset bd10.5-i40 --level n1 n2 --jobs 2 --output data/my_models
python scripts/survival.py collect --output data/my_models --compare
```

Both CSVs go into `data/my_models/`. Pass the same `--output` to later commands so they use the same runs.

## Select models or build a batch

Use `catalog --list` to find preset names, groups, resolutions, and historical aliases. Pass `--preset` for individual models, `--group` for whole sets, and `--level` to filter resolutions. Combining presets and groups selects their union, with one job per model and resolution.

```bash
python scripts/survival.py catalog --list
python scripts/survival.py plan --group stellar tides --preset bd10.5-i40 --level n2 --list
```

To save your own selection, copy `configs/example_groups.toml` and edit the lists under `[groups]`. Preview the bundled example with the following command. When the selection is ready, use the same filters with `run` and supply an output directory. [Example groups](../configs/example_groups.toml)

```bash
python scripts/survival.py plan --groups-file configs/example_groups.toml --group compact wide --level n2 --list
```

## Running on multiple cores

Each orbital job uses one AMUSE worker. Select several presets or resolutions to run jobs concurrently. Orbital jobs wait for their stellar tracks, and long white-dwarf (WD) continuations wait for their short parent runs.

- `--jobs auto` uses the detected CPU allocation and an estimate of available memory. It is the default and allows up to two concurrent jobs when memory availability cannot be detected.
- `--jobs N` sets the limit explicitly. Pick a count that fits your CPU allocation and available memory.
- `--jobs 1` runs jobs in sequence.

To compare worker counts, time this pilot and repeat it with `--jobs 2 --output data/timing_2`. Use fresh directories for both runs. The elapsed time includes stellar preparation.

```bash
time python scripts/survival.py pilot --preset bd10.5-i40 --level n1 n2 \
  --age-myr 50 --jobs 1 --output data/timing_1
```

## Run a system with different inputs

Copy the single-system template, then edit the stellar parameters, orbits, or resolution levels in your copy before planning the run. [Single-system template](../configs/single_system.toml)

```bash
cp configs/single_system.toml configs/my_system.toml
# Edit configs/my_system.toml before planning.
python scripts/survival.py plan --config configs/my_system.toml --list
python scripts/survival.py run --config configs/my_system.toml --output data/my_system --jobs 1
python scripts/survival.py collect --output data/my_system
```

## Outputs and restarting

Use `python scripts/survival.py status --output data/my_models` to check a named run. Named runs default to `data/model_runs/` when `--output` is omitted.

| Output relative to `--output` | What it contains |
| --- | --- |
| `plan.json` | The registered presets and resolutions for a named batch. |
| `runs/<model>/<level>/` | Per-job files, including `worker.log`, `checkpoint.json`, `run.json`, `history.npy`, and the completed `summary.json`. TOML campaigns use `runs/<suite>/<case>/<level>/`. |
| `planet_survival_results.csv` | One row per completed job. For named runs, `collect` covers the registered jobs unless you pass a preset, group, or level filter. |
| `reference_comparison.csv` | Created by `collect --compare` using the project results. It shows outcome agreement and numerical differences (rerun minus reference). |

Repeat the same `run` command after an interruption. Completed jobs are reused, orbital jobs resume from available checkpoints, and interrupted stellar preparation starts again. You can change `--jobs` when resuming. Use a fresh output directory when changing an existing job's settings. [CSV columns and outcomes](Planet_Survival_Results.md#combined-results-and-csv-column-guide)

### Saved history and disk space

Use `--history-stride N` to save every Nth coupling state, along with the first state, stellar phase transitions, and the terminal state. A stride of 1 saves every state. For named WD continuations, `--wd-history-stride N` controls the cadence after WD+100 yr and defaults to 1. The WD+100 yr comparison state and the terminal state are kept. Summary extrema still use every coupling step.

Allow about **40 GiB** for the original 214-job campaign at its default save strides. Denser histories increase the disk budget. Run `plan` with the same selection and `--driver` pointing to the matching prepared stellar track to estimate storage.

<details>
<summary>Read a saved orbital history</summary>

Only the first `n_saved` rows of `history.npy` contain valid states. Use a memory map to read them without loading the entire file.

```python
import json
from pathlib import Path
import numpy as np

case = Path("data/my_models/runs/bd10.5-i40/n2")
run = json.loads((case / "run.json").read_text())
history = np.load(case / "history.npy", mmap_mode="r", allow_pickle=False)[:run["n_saved"]]
print(history[["age_Myr", "a_in_AU", "e_in", "clearance_AU"]][-1])
```

</details>

## Compare a survivor with the microlensing observation

After the first run finishes, score its saved `n2` trajectory at WD+100 yr. Run `collect` again to add the score to the rerun summary.

```bash
python scripts/survival.py score --preset bd10.5-i40 --level n2 --output data/my_models
python scripts/survival.py collect --output data/my_models --compare
```

To score the full first Myr of WD evolution, select the continuation. It automatically schedules the short parent at the same resolution for the WD+100 yr check.

```bash
python scripts/survival.py run --preset bd10.5-i40-wd1myr --level n2 --output data/my_wd_models
python scripts/survival.py score --preset bd10.5-i40-wd1myr --level n2 --output data/my_wd_models
python scripts/survival.py collect --output data/my_wd_models --compare
```

Scoring uses each model and resolution's recorded draw count where available, seed 414, and ten bins for an extended WD history. Override these with `--draws`, `--seed`, and `--bins`. In `geometry_scores.csv`, `endpoint` is the short-run result, `wd100` is the continuation's WD+100 yr snapshot, and `wd_history` covers the full WD interval. Use `geometry_scores_bins.csv` for individual time bins. [Geometry results and interpretation](Planet_Survival_Results.md#connecting-a-survivor-to-the-microlensing-observation)

## Reproduce the original 214 integrations

For `plan` and `run`, omitting selectors uses the original 214-job TOML campaign. Use `--group all` to select all 284 catalogue jobs. The original campaign defaults to `data/survival_campaign/`. Use `plan --list` to see its suite names, case labels, and available resolutions. The following example previews, runs, and compares one original survey case.

```bash
python scripts/survival.py plan --suite survey --case a1_i90 --list
python scripts/survival.py run --suite survey --case a1_i90 --jobs 2
python scripts/survival.py collect --suite survey --case a1_i90 --output data/survival_campaign --compare
```

The original 1 au, 90° case reached surface contact near **0.2329511 Myr** at both resolutions. Six original runs preserve only the outcome. Comparisons for those runs leave numerical differences blank.

### Change a case grid or reuse a stellar track

Copy `configs/survival_reference.toml` to `configs/my_campaign.toml` to change the original grid. The `[stellar]`, `[orbit]`, `[physics]`, and `[solver]` tables set the shared model. Suite groups run every combination of their listed values. `isolated = true` adds a companion-off control, `levels` sets the suite's resolutions, and `refine` adds selected case and resolution pairs. [Reference configuration](../configs/survival_reference.toml)

Append this suite to the copy to test a 1.7 au planet at 35° with an isolated control.

```toml
[suites.my_grid]
history_stride = 4
levels = ["n1", "n2"]

[[suites.my_grid.groups]]
a_in_AU = [1.7]
inclinations_deg = [35]
isolated = true
```

Preview with `python scripts/survival.py plan --config configs/my_campaign.toml --suite my_grid --list`. Use the same config and suite with `run`, adding `--output data/my_grid`, then collect from that output directory.

`run` prepares the stellar track automatically. To prepare it separately for the original campaign, run `python scripts/survival.py prepare`. Use `--driver PATH` to reuse a compatible track, or `prepare --verify-against /path/to/driver.npz` to check the generated track against the archived five-column export. Hurley tides need the envelope fields in the track produced by `prepare`. [Original notebook run settings and timing](../reference/run.json)

## Verification

The project README has the regression test commands and the optional full-track coupling check. [Verification and automated tests](../README.md#verification-and-automated-tests)
