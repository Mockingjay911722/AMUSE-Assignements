"""Project model presets, organized by scientific question and numerical resolution."""

import csv
from collections import defaultdict
from copy import deepcopy
import math
from pathlib import Path
import re
import tomllib

from campaign import build_jobs, load_config, settings_for

CATALOG = Path(__file__).resolve().parents[1] / "configs" / "model_catalog.csv"
FULL = "New full history"
CHECK = "Numerical check"
TAIL = "WD continuation"

SUITE_GROUP = {
    "survey": "survey",
    "kmt": "tides",
    "kmt-finite": "tides",
    "kmt-adaptive": "tides",
    "kmt-inclinations": "orbits",
    "kmt-eccentric": "orbits",
    "kmt-envelope": "tides",
}
CONTROL_ALIASES = {
    "bd15-i0": "K0",
    "bd15-i40": "K40",
    "bd15-i50": "K50",
    "bd15-i40-ebd0.3-w0": "K00",
    "bd15-i40-ebd0.3-w90": "K90",
}


def _reference_model(job):
    """Stable names for parameter combinations expanded from the original TOML."""
    if job["suite"] == "survey":
        return "survey-" + job["case"].replace("_", "-")
    spec = job["spec"]
    cfg = spec["cfg"]
    tokens = []
    if cfg["a_in_AU"] != 1.0:
        tokens.append(f"a{cfg['a_in_AU']:g}")
    if spec["inclination_deg"] is None:
        tokens.append("isolated")
    else:
        tokens.extend((f"bd{cfg['a_out_AU']:g}", f"i{spec['inclination_deg']:g}"))
        if cfg["e_out"] != 0.001 or cfg.get("omega_out_deg", 0) != 0:
            tokens.extend((f"ebd{cfg['e_out']:g}", f"w{cfg.get('omega_out_deg', 0):g}"))
    tide = spec["tide_variant"]
    if tide != "star_tv300":
        tokens.append(tide.replace("star_tv", "tv").replace("_", "-"))
    return "-".join(tokens)


def _initial_jobs(reference):
    settings = settings_for(reference)
    for job in build_jobs(reference):
        model = _reference_model(job)
        yield {
            **job, "id": model, "model": model, "group": SUITE_GROUP[job["suite"]],
            "alias": CONTROL_ALIASES.get(model, ""), "stage": FULL, "parent_id": None,
            "comparison": None, "legacy_suite": job["suite"], "legacy_case": job["case"],
            "stellar": reference["stellar"].copy(), "settings": settings,
        }


def _full_history(row, levels, reference):
    """Reuse the original integrator's case expansion, stellar spins and grid."""
    config = deepcopy(reference)
    mass = float(row["initial_mass_MSun"])
    config["stellar"].update(initial_mass_MSun=mass, metallicity=float(row["metallicity"]),
                            wd_after_yr=float(row["wd_after_yr"]))
    orbit = config["orbit"]
    orbit["e_in"] = float(row["e_in"])
    # The physical spin rates are common to all stars. build_jobs applies the
    # complementary a_in**1.5 scaling when expanding its orbital grid.
    planet = orbit["m_planet_MSun"]
    factor = math.sqrt((reference["stellar"]["initial_mass_MSun"] + planet) / (mass + planet))
    for body in ("star", "planet"):
        orbit[f"spin_{body}_over_n"] *= factor
    group = {"a_in_AU": [float(row["a_in_AU"])], "a_out_AU": [float(row["a_out_AU"])],
             "inclinations_deg": [float(row["inclination_deg"])]}
    eccentricity, omega = float(row["e_out"]), float(row["omega_out_deg"])
    if eccentricity != orbit["e_out"] or omega:
        group.update(e_out=[eccentricity], omega_out_deg=[omega])
    if row["stellar_tide"] == "hurley":
        group["tides"] = ["hurley"]
    elif row["stellar_tide"].startswith("tv"):
        group["tV_star_yr"] = [float(row["stellar_tide"][2:])]
    else:
        raise ValueError(f"{row['model']}: unknown stellar tide {row['stellar_tide']!r}")
    config["suites"] = {"model": {"groups": [group], "levels": levels,
                                  "history_stride": int(row["history_stride"])}}
    settings = settings_for(config)
    return [{**job, "stellar": config["stellar"].copy(), "settings": settings}
            for job in build_jobs(config)]


def _derived_job(row, level, by_key):
    source = row["copy_from"]
    if row["stage"] == TAIL:
        # A long run must reproduce its own level's WD+100-yr state.
        source_level = level
    elif row["stage"] == CHECK:
        # Increase the coupling resolution and retain the reference physics.
        source_level = "n2"
    else:
        raise ValueError(f"{row['model']}: invalid derived stage {row['stage']!r}")
    if (source, source_level) not in by_key:
        raise ValueError(f"{row['model']}: missing input model {source}/{source_level}")
    parent = by_key[source, source_level]
    numerical_level = re.fullmatch(r"n([1-9][0-9]*)(_tight)?", level)
    if not numerical_level:
        raise ValueError(f"Unknown coupling level {level!r}")
    job = {**parent, "data_level": level, "level": int(numerical_level[1]),
           "tight": bool(numerical_level[2]), "stellar": parent["stellar"].copy()}
    if row["stage"] == TAIL:
        job["stellar"].update(wd_after_yr=float(row["wd_after_yr"]),
                              wd_tail_step_yr=float(row["wd_tail_step_yr"]))
    return job


def models():
    """Return one native job dictionary for each model and resolution in the project catalogue."""
    reference = load_config()
    jobs = list(_initial_jobs(reference))
    by_key = {(j["id"], j["data_level"]): j for j in jobs}
    if len(by_key) != len(jobs):
        raise ValueError("Duplicate original model/resolution")
    with CATALOG.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            model, group, stage = row["model"], row["group"], row["stage"]
            levels = row["levels"].split()
            if stage == FULL:
                extra = _full_history(row, levels, reference)
            else:
                extra = [_derived_job(row, level, by_key) for level in levels]
            for job in extra:
                key = (model, job["data_level"])
                if key in by_key:
                    raise ValueError(f"Duplicate catalogue row {model}/{key[1]}")
                job.update(id=model, model=model, group=group, suite=group, case=model,
                           alias=row["alias"], stage=stage, comparison=row["comparison"] or None,
                           parent_id=row["copy_from"] if stage == TAIL else None,
                           legacy_suite="", legacy_case="")
                by_key[key] = job
                jobs.append(job)
    return jobs


def _names(values):
    return [values] if isinstance(values, str) else list(values or [])


def _user_groups(path, builtins):
    if path is None:
        return {}
    with Path(path).expanduser().open("rb") as stream:
        config = tomllib.load(stream)
    groups = config.get("groups")
    if set(config) != {"groups"} or not isinstance(groups, dict):
        raise ValueError("A groups file requires a [groups] table of preset arrays.")
    for name, members in groups.items():
        if name in builtins or name == "all":
            raise ValueError(f"User group {name!r} conflicts with a built-in group.")
        if not isinstance(members, list) or not members or not all(isinstance(m, str) for m in members):
            raise ValueError(f"Group {name!r} requires a nonempty array of preset names.")
    return groups


def select_models(jobs, *, presets=None, groups=None, levels=None, groups_file=None):
    """Union presets and groups, intersect with levels, retain catalogue order.

    Presets accept canonical names, run aliases and original suite/case paths.
    Group members use the same preset syntax. An alias for a single numerical
    run (e.g. W3 or N2) selects only the resolution recorded for that run.
    """
    jobs = list(jobs)
    by_name = defaultdict(set)
    by_group = defaultdict(set)
    for n, job in enumerate(jobs):
        identifiers = [job["id"], job["alias"]]
        if job["legacy_suite"]:
            identifiers.append(f"{job['legacy_suite']}/{job['legacy_case']}")
        for identifier in filter(None, identifiers):
            by_name[identifier].add(n)
        by_group[job["group"]].add(n)
    user_groups = _user_groups(groups_file, by_group)

    def members(name):
        if name not in by_name:
            raise ValueError(f"Unknown model preset {name!r}.")
        choices = by_name[name]
        if len({jobs[n]["id"] for n in choices}) > 1:
            raise ValueError(f"Ambiguous model preset {name!r}. Use a canonical model name.")
        return choices

    for name, items in user_groups.items():
        by_group[name] = set().union(*(members(item) for item in items))
    by_group["all"] = set(range(len(jobs)))
    picked = set()
    for name in _names(presets):
        picked.update(members(name))
    for name in _names(groups):
        if name not in by_group:
            raise ValueError(f"Unknown model group {name!r}.")
        picked.update(by_group[name])
    if not presets and not groups:
        picked = by_group["all"]
    wanted_levels = set(_names(levels))
    available_levels = {jobs[n]["data_level"] for n in picked}
    missing = wanted_levels - available_levels
    if missing:
        raise ValueError(f"Unscheduled level(s) for this selection: {', '.join(sorted(missing))}")
    return [job for n, job in enumerate(jobs) if n in picked and
            (not wanted_levels or job["data_level"] in wanted_levels)]
