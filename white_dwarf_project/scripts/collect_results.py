"""Collect completed orbit jobs and compare them with the project results."""

from bisect import bisect_left
import csv
import json
import math
import tempfile
from itertools import groupby
from pathlib import Path


PROJECT_RESULTS_CSV = Path(__file__).resolve().parents[1] / "data" / "planet_survival_results.csv"
RESULT_FIELDS = (
    "suite data_level record_type case_result case a0_AU inclination_deg result outcome "
    "n1_outcome n2_outcome n2_tight_outcome incomplete_levels integrated_states "
    "saved_history_rows end_age_Myr coupling_contact_age_difference_yr "
    "solver_contact_age_difference_yr minimum_sampled_clearance_AU sampled_emax "
    "tide_variant tidal_friction tV_star_yr initial_a_out_AU reported_level final_a_in_AU "
    "final_e_in final_q_in_AU final_Q_in_AU final_a_out_AU final_e_out final_Q_out_AU "
    "initial_e_out initial_omega_out_deg stellar_friction planetary_friction tV_planet_yr "
    "distance_to_planet_band_AU legacy_suite legacy_case alias initial_star_MSun Z initial_e_in "
    "requested_years_after_WD WD_mass_MSun parent_model comparison_model geometry_window geometry_score "
    "geometry_mc_relative_error geometry_hits geometry_draws source_first_WD_age_Myr "
    "age_at_minimum_clearance_Myr wall_seconds wd_sample_count wd_sampled_duration_yr wd_max_sample_gap_yr "
    "wd_e_min wd_e_max wd_sampled_min_pericentre_AU wd_time_fraction_e_lt_0p2"
).split()
KEY = ("suite", "case", "data_level")
# Differences are rerun minus reference. A missing measurement stays blank.
DELTA_FIELDS = {
    "end_age_Myr": ("delta_end_age_yr", 1e6),
    "minimum_sampled_clearance_AU": ("delta_minimum_sampled_clearance_AU", 1),
    "sampled_emax": ("delta_sampled_emax", 1),
    "final_a_in_AU": ("delta_final_a_in_AU", 1),
    "final_e_in": ("delta_final_e_in", 1),
    "final_a_out_AU": ("delta_final_a_out_AU", 1),
    "final_e_out": ("delta_final_e_out", 1),
    "integrated_states": ("delta_integrated_states", 1),
    "saved_history_rows": ("delta_saved_history_rows", 1),
    "WD_mass_MSun": ("delta_WD_mass_MSun", 1),
}


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _write_csv(path, columns, rows):
    stream = tempfile.NamedTemporaryFile(dir=path.parent, newline="", encoding="utf-8",
                                         mode="w", delete=False)
    tmp = Path(stream.name)
    try:
        with stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def _result(summary):
    if summary["outcome"] == "surface_contact" and summary["within_model_domain"]:
        return "Surface contact"
    if summary["reached_requested_end"]:
        return "Reached WD endpoint" if summary.get("reached_wd_endpoint", True) else "Reached requested endpoint"
    if summary["outcome"] == "sampled_roche_crossing":
        return "Sampled Roche crossing"
    return "Model stop"


def validate_output_root(root):
    """Refuse any destination that resolves to one of the project results tables."""
    output = Path(root).expanduser().resolve()
    data = PROJECT_RESULTS_CSV.parent.resolve()
    protected_tables = {PROJECT_RESULTS_CSV.resolve(), (data / "geometry_time_bins.csv").resolve()}
    output_names = (PROJECT_RESULTS_CSV.name, "reference_comparison.csv", "geometry_scores.csv",
                    "geometry_scores_bins.csv")
    if output == data or output in protected_tables or any(
        (output / name).resolve() in protected_tables for name in output_names
    ):
        raise ValueError(f"Choose a separate output directory to protect the project results in {data}.")
    return output


def _wd_metrics(folder, summary, duration):
    """Read only populated WD-stage orbits from the memory-mapped continuation."""
    import numpy as np

    wd_types = (10, 11, 12)
    start = next((p["time_yr"] for p in summary["phase_records"] if p["stellar_type"] in wd_types), None)
    if start is None:
        if summary["reached_wd_endpoint"]:
            raise ValueError(f"Missing WD phase transition in {folder}")
        return {"wd_sample_count": 0}
    history = np.load(folder / "history.npy", mmap_mode="r", allow_pickle=False)
    count = summary["n_saved"]
    if history.ndim != 1 or not 1 <= count <= len(history):
        raise ValueError(f"Saved history count disagrees with allocated history in {folder}")
    first = bisect_left(history["time_yr"][:count], start)
    tail = history[first:count]
    t, e, q = (tail[k] for k in ("time_yr", "e_in", "q_in_AU"))
    if (not len(t) or t[0] != start or t[-1] != summary["end_time_yr"]
            or not all(np.isfinite(v).all() for v in (t, e, q))
            or not np.isin(tail["stellar_type"], wd_types).all() or np.any((e < 0) | (e >= 1))
            or np.any(q <= 0)):
        raise ValueError(f"Invalid WD-stage coverage or orbit in {folder}")
    span = float(t[-1] - t[0])
    if summary["reached_wd_endpoint"] and not math.isclose(span, duration, abs_tol=.001, rel_tol=0):
        raise ValueError(f"Recorded WD interval is {span:g} yr, expected {duration:g} yr in {folder}")
    metrics = dict(wd_sample_count=len(t), wd_sampled_duration_yr=span,
                   wd_e_min=float(e.min()), wd_e_max=float(e.max()), wd_sampled_min_pericentre_AU=float(q.min()))
    if len(t) > 1:
        dt = np.diff(t)
        if np.any(dt <= 0):
            raise ValueError(f"WD time samples are out of sequence in {folder}")
        # Integrate time below e=0.2 by linear interpolation at each crossing.
        e0, e1 = e[:-1], e[1:]
        below0, below1 = e0 < 0.2, e1 < 0.2
        cross = below0 != below1
        low, high = np.minimum(e0[cross], e1[cross]), np.maximum(e0[cross], e1[cross])
        below = dt[below0 & below1].sum() + np.dot(dt[cross], (0.2 - low) / (high - low))
        metrics.update(wd_time_fraction_e_lt_0p2=float(below / span), wd_max_sample_gap_yr=float(dt.max()))
    return metrics


def _completed_row(folder, job, record, summary):
    meta = _read_json(folder / "job.json")
    if (meta["case"], meta["data_level"], meta["suite"]) != (
        job["spec"]["label"], job["data_level"], job["suite"]
    ):
        raise ValueError(f"Job metadata and directory disagree in {folder}")
    if meta.get("pilot_age_Myr") is not None or summary.get("pilot") or record["inputs"].get("pilot"):
        raise ValueError(f"Pilot output belongs in a separate directory: {folder}")
    if (record["n_states"] != summary["n_states"] or record["outcome"] != summary["outcome"]
            or record.get("n_saved", record["n_states"]) != summary.get("n_saved", summary["n_states"])):
        raise ValueError(f"Completed run and summary disagree in {folder}")
    spec = meta["spec"]
    cfg = record["inputs"]["cfg"]
    inc = spec["inclination_deg"]
    companion = inc is not None
    suite = job["suite"]
    level = job["data_level"]
    extended = bool(job.get("id") and not job.get("legacy_suite"))
    row = dict(
        suite=job.get("group", suite), data_level=level, case=job.get("model", job["case"]),
        record_type="Numerical summary",
        result=_result(summary), outcome=summary["outcome"], a0_AU=cfg["a_in_AU"],
        inclination_deg=inc, integrated_states=summary["n_states"],
        saved_history_rows=summary.get("n_saved", summary["n_states"]),
        end_age_Myr=summary["end_age_Myr"], sampled_emax=summary["sampled_emax"],
        minimum_sampled_clearance_AU=summary["minimum_sampled_clearance_AU"],
        tide_variant=spec.get("tide_variant", "baseline"), tidal_friction=cfg["tides"],
        stellar_friction=cfg.get("tides_star", cfg["tides"]),
        planetary_friction=cfg.get("tides_planet", cfg["tides"]),
        tV_star_yr=None if cfg.get("stellar_tide_prescription") == 1 else cfg["tV_star_yr"],
        tV_planet_yr=cfg["tV_planet_yr"], initial_a_out_AU=cfg["a_out_AU"] if companion else None,
        initial_e_out=cfg["e_out"] if companion else None,
        initial_omega_out_deg=cfg.get("omega_out_deg", 0 if extended else None) if companion else None,
    )
    stellar = job.get("stellar", {})
    row.update(initial_star_MSun=stellar.get("initial_mass_MSun"), Z=stellar.get("metallicity"),
               initial_e_in=cfg.get("e_in"), requested_years_after_WD=stellar.get("wd_after_yr"),
               WD_mass_MSun=summary.get("source_WD_mass_MSun"), parent_model=job.get("parent_id"),
               comparison_model=job.get("comparison"), alias=job.get("alias"),
               legacy_suite=job.get("legacy_suite"), legacy_case=job.get("legacy_case"))
    for name in ("source_first_WD_age_Myr", "age_at_minimum_clearance_Myr", "wall_seconds"):
        row[name] = summary.get(name)
    if job.get("stage") == "WD continuation":
        row.update(_wd_metrics(folder, summary, stellar["wd_after_yr"]))
    # The original survey and follow-ups reported different subsets of the endpoint data.
    if suite != "survey":
        row["reported_level"] = level
        if extended or row["result"] == "Reached WD endpoint":
            a, e = summary["final_a_in_AU"], summary["final_e_in"]
            row.update(final_a_in_AU=a, final_e_in=e, final_q_in_AU=a*(1-e), final_Q_in_AU=a*(1+e))
            if companion:
                outer = summary
                if summary.get("final_a_out_AU") is None:
                    state = _read_json(folder / "checkpoint.json")["state"]
                    outer = {"final_a_out_AU": state["a_out_AU"], "final_e_out": state["e_out"]}
                a_out, e_out = outer["final_a_out_AU"], outer["final_e_out"]
                row.update(final_a_out_AU=a_out, final_e_out=e_out, final_Q_out_AU=a_out*(1+e_out))
            band = extended or suite in ("kmt-adaptive", "kmt-envelope", "kmt-eccentric")
            if band and row["result"] == "Reached WD endpoint" and summary["within_model_domain"]:
                row["distance_to_planet_band_AU"] = max(1.9-a*(1+e), a*(1-e)-2.3, 0.0)
    return row


def _key(row):
    return tuple(row[col] for col in KEY)


def _job_key(job):
    return job.get("group", job["suite"]), job.get("model", job["case"]), job["data_level"]


def _compare(reference, output, jobs, rows_by_key, statuses):
    # Old campaign jobs and older user-provided references use the historical keys.
    wanted = {}
    for job in jobs:
        public = _job_key(job)
        for key in (public, _key(job)):
            if key in wanted and wanted[key] != public:
                raise ValueError(f"Ambiguous comparison identity {key}")
            wanted[key] = public
    with Path(reference).open(newline="", encoding="utf-8-sig") as stream:
        archived = {}
        for row in csv.DictReader(stream):
            keys = {_key(row)}
            if row.get("legacy_suite") and row.get("legacy_case"):
                keys.add((row["legacy_suite"], row["legacy_case"], row["data_level"]))
            for key in {wanted[k] for k in keys if k in wanted}:
                if key in archived:
                    raise ValueError(f"Duplicate job {key} in {reference}")
                archived[key] = row
    compared = mismatches = unmatched = numerical = 0
    rows = []
    for job in jobs:
        key = _job_key(job)
        ref = archived.get(key)
        new = rows_by_key.get(key)
        entry = dict(zip(KEY, key))
        entry.update(status=statuses[key], reference_record_type=ref["record_type"] if ref else "",
                     reference_outcome=ref["outcome"] if ref else "", rerun_outcome=new["outcome"] if new else "")
        if ref is None:
            unmatched += 1
        elif new:
            compared += 1
            entry["outcome_matches"] = new["outcome"] == ref["outcome"]
            mismatches += int(not entry["outcome_matches"])
            if ref["record_type"] == "Numerical summary":
                numerical += 1
            for field, (col, factor) in DELTA_FIELDS.items():
                if ref.get(field, "") != "" and new.get(field) is not None:
                    entry[col] = (float(new[field]) - float(ref[field])) * factor
        rows.append(entry)
    path = output / "reference_comparison.csv"
    columns = [*KEY, "status", "reference_record_type", "reference_outcome", "rerun_outcome",
               "outcome_matches", *(col for col, factor in DELTA_FIELDS.values())]
    _write_csv(path, columns, rows)
    return dict(comparison=path, compared=compared, outcome_mismatches=mismatches,
                unmatched=unmatched, numerical_comparisons=numerical)


def _read_scores(scores_path, jobs):
    scores = {}
    wanted_scores = {
        (job["id"], job["data_level"], "wd_history" if job["stage"] == "WD continuation" else "endpoint")
        for job in jobs if "id" in job
    }
    if wanted_scores and scores_path.is_file():
        with scores_path.open(newline="", encoding="utf-8-sig") as stream:
            for score in csv.DictReader(stream):
                key = score["run_id"], score["data_level"], score["window"]
                if score["status"] == "scored" and key in wanted_scores:
                    if key[:2] in scores:
                        raise ValueError(f"Duplicate geometry score for {key} in {scores_path}")
                    scores[key[:2]] = dict(geometry_window=score["window"], geometry_score=score["score"],
                                           geometry_mc_relative_error=score["mc_relative_error"],
                                           geometry_hits=score["all_1sigma_hits"], geometry_draws=score["draws"])
    return scores


def _job_record(output, job):
    level = job["data_level"]
    if "id" in job:
        folder = output / "runs" / job["id"] / level
        note_path = output / "jobs" / job["id"] / (level + ".json")
        note = _read_json(note_path) if note_path.is_file() else {}
        status = note.get("status", "pending")
        if status != "completed":
            return folder, status, None
        record = _read_json(folder / "run.json")
        if record["status"] != "completed" or note.get("outcome", record["outcome"]) != record["outcome"]:
            raise ValueError(f"Job and integration records disagree in {folder}")
        if job["stage"] == "WD continuation" and not (note.get("seam_check") or {}).get("matched"):
            raise ValueError(f"Missing verified parent seam in {folder}")
        return folder, status, record

    # Legacy TOML runs use the physical case label and original suite on disk,
    # including when their metadata specifies a canonical model name.
    folder = output / "runs" / job["suite"] / job["case"] / level
    if (folder / "run.json").is_file():
        record = _read_json(folder / "run.json")
        return folder, record["status"], record
    return folder, "initializing" if (folder / "job.json").exists() else "pending", None


def collect_results(output_root, jobs, *, reference=None):
    """Write one numerical row per completed job, plus an optional independent comparison.

    Pass the configured campaign jobs to include all available levels when determining
    case agreement. Missing and interrupted jobs never become simulated measurements.
    """
    output = validate_output_root(output_root)
    output.mkdir(parents=True, exist_ok=True)
    path = output / "planet_survival_results.csv"
    if reference is not None and Path(reference).resolve() in {
        path.resolve(), (output / "reference_comparison.csv").resolve()
    }:
        raise ValueError("Choose a separate output directory for regenerated results and the reference CSV.")
    jobs = list(jobs)
    rows_by_key, statuses = {}, {}
    scores = _read_scores(output / "geometry_scores.csv", jobs)

    for _, group in groupby(sorted(jobs, key=_job_key), key=lambda j: _job_key(j)[:2]):
        summaries, rows, unfinished = {}, {}, []
        for job in group:
            key = _job_key(job)
            if key in statuses:
                raise ValueError(f"Duplicate job {key}")
            _, case, level = key
            folder, status, record = _job_record(output, job)
            if status == "completed":
                summary = _read_json(folder / "summary.json")
                summaries[level] = summary
                row = _completed_row(folder, job, record, summary)
                row.update(scores.get((case, level), {}))
                rows[level] = rows_by_key[key] = row
            statuses[key] = status
            if status != "completed":
                unfinished.append(f"{level}={status}")

        outcomes = {f"{level}_outcome": summary["outcome"] for level, summary in summaries.items()}
        disagree = len(set(outcomes.values())) > 1
        for level, row in rows.items():
            row.update({k: v for k, v in outcomes.items() if k in RESULT_FIELDS},
                       incomplete_levels=" ".join(unfinished),
                       case_result="Settings disagree" if disagree else row["result"])
        for first, second, field in [
            ("n1", "n2", "coupling_contact_age_difference_yr"),
            ("n2", "n2_tight", "solver_contact_age_difference_yr"),
        ]:
            if all(summaries.get(lvl, {}).get("outcome") == "surface_contact" for lvl in (first, second)):
                rows[second][field] = abs(summaries[first]["end_time_yr"] - summaries[second]["end_time_yr"])

    _write_csv(path, RESULT_FIELDS, (rows_by_key[_job_key(j)] for j in jobs if _job_key(j) in rows_by_key))
    pending = sum(s == "pending" for s in statuses.values())
    stats = dict(csv=path, completed=len(rows_by_key), pending=pending,
                 incomplete=len(jobs)-len(rows_by_key)-pending, comparison=None,
                 compared=0, outcome_mismatches=0, unmatched=0, numerical_comparisons=0)
    if reference is not None:
        stats.update(_compare(reference, output, jobs, rows_by_key, statuses))
    return stats
