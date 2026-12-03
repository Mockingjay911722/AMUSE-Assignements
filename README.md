# AMUSE coursework - Kostas, Armand, Siquan

## White dwarf planet survival

How does a distant brown-dwarf companion influence the survival of an Earth-mass planet as its host star evolves into a white dwarf? Inspired by the microlensing system KMT-2020-BLG-0414L described in [Zhang et al. (2024)](white_dwarf_project/Sources/Earth-Mass-Planet-and-Brown-dwarf.pdf).

- **[Notebooks](white_dwarf_project/notebooks/README.md)** is where we did our experimentation with AMUSE and built the simulation part after part, from stellar evolution and an isolated planet through brown-dwarf dynamics, mass-loss coupling, and stellar tides. The notebook README is very informative and explains what we tested at each stage and the results we got out of it.
- **[Pipeline scripts](white_dwarf_project/pipeline/)** are Python versions of notebooks 00–06 for rerunning those development and validation experiments. The [project guide](white_dwarf_project/README.md) covers installation, required inputs, run order, and estimated runtimes. Fine stellar tracks and optional full-history replays can take hours. Some replays require archived notebook data so running them in sequence is required
- **[Campaign scripts](white_dwarf_project/scripts/)** are the recommended route for reproducing our final planet-survival survey. The [campaign guide](white_dwarf_project/docs/HowToRun_Planet_Survival.md#first-run) starts with a short pilot using `scripts/survival.py`, then shows how to run selected cases or the full campaign and compare the collected results with the reference data.
- **[Survey results](white_dwarf_project/docs/Planet_Survival_Results.md)** cover the results we got from main survey and follow-up cases.

## Other Coursework

- [Assignment 1](coursework/Assignement1/)
- [Live coding session](coursework/Live_coding_session/)

## Notebook Git setup

If you run notebooks and are planning to push to the repo, you can configure Git to strip cell outputs and execution counts across the repository in order to not include them in notebook commits.
Run the [setup script](white_dwarf_project/utils/setup_nbstripout.sh) from the repository root, or follow the [setup notebook](white_dwarf_project/utils/nbstripout_setup.ipynb).

```bash
bash white_dwarf_project/utils/setup_nbstripout.sh
```

