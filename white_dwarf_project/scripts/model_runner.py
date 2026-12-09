"""Schedule named orbital models using the same SeBa and SecularMultiple workers as the grid."""
from collections import Counter
from copy import deepcopy
from hashlib import file_digest, sha256
import json
import math
import os
from pathlib import Path
import shutil
import signal
import tempfile

TAIL = "WD continuation"
PLAN_SCHEMA = "planet_survival_models_v1"


def job_key(job):
    return job["id"], job["data_level"]


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    from survey_orbits import fh_json
    path.parent.mkdir(parents=True, exist_ok=True)
    fh_json(path, value)


def note_path(root, job):
    return root / "jobs" / job["id"] / (job["data_level"] + ".json")


def read_note(root, job):
    path = note_path(root, job)
    return read_json(path) if path.is_file() else {}


def star_key(settings):
    from stellar_track import normalized_settings
    star = normalized_settings(settings)
    digest = sha256(json.dumps(star, sort_keys=True).encode()).hexdigest()[:16]
    return f"m{star['initial_mass_MSun']:g}_z{star['metallicity']:g}_wd{star['wd_after_yr']:g}_{digest}"


def fingerprint(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def dependencies(jobs, catalog, age):
    """Include just the same-resolution parent of each selected physical WD continuation."""
    lookup = {job_key(j): j for j in catalog}
    selected = {job_key(j): j for j in jobs}
    if age is None:
        for j in jobs:
            if j["stage"] != TAIL:
                continue
            key = (j["parent_id"], j["data_level"])
            if key not in lookup or lookup[key]["stage"] == TAIL:
                raise ValueError(f"Unknown short parent {key} for {job_key(j)}")
            selected.setdefault(key, lookup[key])
    return list(selected.values())


def register(root, jobs, age):
    path = root / "plan.json"
    if path.exists():
        plan = read_json(path)
        if plan.get("schema") != PLAN_SCHEMA or plan["pilot_age_myr"] != age:
            raise ValueError(f"Different campaign in {root}. Choose a fresh --output directory.")
    else:
        if any((root / p).exists() for p in ("runs", "jobs", "campaign.json")):
            raise ValueError(f"Unrecognized campaign in {root}. Choose a fresh --output directory.")
        plan = {"schema": PLAN_SCHEMA, "pilot_age_myr": age, "jobs": []}
    known = {job_key(j): j for j in plan["jobs"]}
    for job in json.loads(json.dumps(jobs, allow_nan=False)):
        key = job_key(job)
        if key in known and known[key] != job:
            raise ValueError(f"Settings changed for {'/'.join(key)}. Choose a fresh --output directory.")
        known[key] = job
    plan["jobs"] = list(known.values())
    write_json(path, plan)


def supplied_track(path, jobs, age):
    """Identify the single compatible stellar track; all other stars are generated normally."""
    import numpy as np
    from stellar_track import normalized_settings
    from survival import check_driver, REFERENCE_DRIVER_SHA256
    with np.load(path, allow_pickle=False) as archive:
        if "preparation_json" in archive:
            settings = json.loads(archive["preparation_json"].item())["settings"]
        elif fingerprint(path) == REFERENCE_DRIVER_SHA256:
            settings = normalized_settings({})
        else:
            raise ValueError("The supplied driver needs a SeBa preparation record or the original driver checksum.")
    matches = [j for j in jobs if normalized_settings(j["stellar"]) == settings]
    if not matches:
        raise ValueError("The supplied driver matches none of the selected stellar settings.")
    check_driver(path, matches, {"stellar": settings}, age)
    return star_key(settings)


def describe_plan(jobs, selected, list_jobs, driver):
    counts = Counter(j["group"] for j in jobs)
    print(f"{len(selected)} selected case–resolution jobs, {len(jobs) - len(selected)} additional parents.")
    for name, count in sorted(counts.items()):
        print(f"  {name}: {count}")
    requested = {job_key(j) for j in selected}
    if list_jobs:
        for j in jobs:
            cfg, star = j["spec"]["cfg"], j["stellar"]
            label = " (parent)" if job_key(j) not in requested else ""
            inc = j["spec"]["inclination_deg"]
            orientation = "isolated control" if inc is None else f"i={inc:g} deg"
            cadence = f"history_stride={j['history_stride']}"
            if j["stage"] == TAIL:
                cadence += f"  post-WD+100_stride={j.get('wd_history_stride', 1)}"
            tide = j["spec"].get("tide_variant") or ("on" if cfg["tides"] else "off")
            print(f"{'/'.join(job_key(j))}{label}  M={star['initial_mass_MSun']:g} Msun  "
                  f"Z={star['metallicity']:g}  WD+{star['wd_after_yr']:g} yr  "
                  f"a_in={cfg['a_in_AU']:g} AU  a_out={cfg['a_out_AU']:g} AU  "
                  f"e_in={cfg['e_in']:g}  e_out={cfg['e_out']:g}  "
                  f"{orientation}  tides={tide}  {cadence}")
    if driver is not None:
        from survival import HISTORY_ROW_BYTES, plan
        key = supplied_track(driver, jobs, None)
        matching = [j for j in jobs if star_key(j["stellar"]) == key]
        # The grid planner also accounts for mass/radius refinement and forced output rows.
        partitions = {}
        for j in matching:
            settings = j["settings"]
            key = (settings.get("max_mass_fraction"), settings.get("max_radius_fraction"), j["stage"] == TAIL)
            # A WD tail saves every post-seam state. A stride of one gives a safe storage upper bound.
            display = {**j, "suite": j["group"], "case": j["id"]}
            if j["stage"] == TAIL:
                display["history_stride"] = 1
            partitions.setdefault(key, []).append(display)
        for (_, _, tail), group in partitions.items():
            if tail:
                print("Conservative tail storage bound uses all coupling states and six extra vector components.")
            plan(group, group[0]["settings"], driver, True, row_bytes=HISTORY_ROW_BYTES + (6*8 if tail else 0))
        if len(matching) < len(jobs):
            print(f"{len(jobs)-len(matching)} other jobs require their own prepared stellar tracks.")


def child_process():
    if os.name == "posix":
        os.setpgrp()
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def prepare(task):
    from stellar_track import normalized_settings, prepare_track
    child_process()
    path, star, channel, age, supplied = task
    if supplied is not None:
        expected = fingerprint(supplied)
        if not path.is_file():
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
                temp_name = Path(temp.name)
            try:
                shutil.copyfile(supplied, temp_name)
                if fingerprint(temp_name) != expected:
                    raise ValueError(f"Supplied driver changed during copy: {supplied}")
                temp_name.replace(path)
            finally:
                temp_name.unlink(missing_ok=True)
        if fingerprint(path) != expected:
            raise ValueError(f"A different stellar driver already exists in {path}. Choose a fresh --output.")
    else:
        # A previous invocation may have copied the known export just before being interrupted.
        from survival import REFERENCE_DRIVER_SHA256
        if path.is_file() and fingerprint(path) == REFERENCE_DRIVER_SHA256:
            if normalized_settings(star) != normalized_settings({}):
                raise ValueError(f"Original stellar driver is incompatible with {path.name}.")
        else:
            prepare_track(path, star, channel, until_age_Myr=age)


def track_label(task):
    return task[0], task[0].stem


def track_result(path):
    if not path.is_file():
        raise ValueError(f"Missing generated stellar driver {path}")
    return "stellar track ready"


def native_result(folder):
    record = read_json(folder / "run.json")
    summary = read_json(folder / "summary.json")
    checkpoint = read_json(folder / "checkpoint.json")
    if (record["status"] != "completed" or not checkpoint["terminal"] or not (folder / "history.npy").is_file()
            or checkpoint["time_yr"] != summary["end_time_yr"] or record["outcome"] != summary["outcome"]
            or any(record[k] != summary[k] or checkpoint[k] != summary[k] for k in ("n_states", "n_saved"))):
        raise ValueError(f"Inconsistent terminal checkpoint and native result in {folder}")
    return summary


def verify_seam(root, job, short_driver, long_driver):
    """Compare vectors and spins to the actual parent's WD+100 yr state, reading only the saved seam row."""
    import numpy as np
    from stellar_track import validate_parent_prefix
    from survey_orbits import G, wd_require_state
    parent_folder = root / "runs" / job["parent_id"] / job["data_level"]
    parent = read_json(parent_folder / "checkpoint.json")
    seam = validate_parent_prefix(long_driver, short_driver)
    if not parent["terminal"] or abs(parent["time_yr"] - seam) > 1e-4:
        raise ValueError(f"Parent checkpoint disagrees with the stellar endpoint in {parent_folder}")
    folder = root.joinpath("runs", *job_key(job))
    count = native_result(folder)["n_saved"]
    history = np.load(folder / "history.npy", mmap_mode="r", allow_pickle=False)
    if history.ndim != 1 or not 1 <= count <= len(history):
        raise ValueError(f"Invalid orbital history allocation in {folder}")
    times = history["time_yr"][:count]
    i = min(int(np.searchsorted(times, seam)), count - 1)
    i = min((i, max(i-1, 0)), key=lambda n: abs(times[n] - seam))
    if abs(times[i] - seam) > 1e-4:
        raise ValueError(f"WD+100 yr state was not saved in {folder}")
    cfg = job["spec"]["cfg"]
    n0 = math.sqrt(G * (job["stellar"]["initial_mass_MSun"] + cfg["m_planet_MSun"]) / cfg["a_in_AU"]**3)
    errors = wd_require_state(history[i], parent["state"], n0, full=True)
    for field in ("a_in_AU", "e_in", "a_out_AU", "e_out", "mutual_inclination_deg"):
        if not math.isclose(history[i][field], parent["state"][field], rel_tol=1e-6, abs_tol=1e-7):
            raise ValueError(f"WD+100 yr replay disagrees with its parent in {field}")
    return {"matched": True, "time_yr": seam, "checkpoint_state_errors": errors}


def execute_named_job(task):
    from orbit_worker import run_job
    child_process()
    root, track, job, max_outputs, age, short = task
    folder = root.joinpath("runs", *job_key(job))
    note = {"status": "running", "parent_id": job.get("parent_id")}
    path = note_path(root, job)
    write_json(path, note)
    try:
        extra = {"wd_history_stride": job.get("wd_history_stride", 1)} if job["stage"] == TAIL else {}
        summary = run_job(folder, track, job["spec"], job["settings"], job["data_level"], job["history_stride"],
                          max_outputs=max_outputs, pilot_age_Myr=age, suite=job["suite"], **extra)
        if short is not None:
            note["seam_check"] = verify_seam(root, job, short, track)
        note.update(status="completed", outcome=summary["outcome"])
    except Exception as exc:
        note.update(status="failed", reason=str(exc))
        raise
    finally:
        write_json(path, note)


def prepare_tracks(root, jobs, channel, age, external, external_key, slots):
    from survival import schedule_jobs
    folder = root / "tracks"
    folder.mkdir(exist_ok=True)
    stars = {star_key(j["stellar"]): j["stellar"] for j in jobs}
    paths = {key: folder / (key + ".npz") for key in stars}
    manifest = root / "track_digests.json"
    digests = read_json(manifest) if manifest.is_file() else {}
    tasks = []
    for key, path in paths.items():
        supplied = external if key == external_key else None
        if key in digests:
            if not path.is_file() or fingerprint(path) != digests[key]:
                raise ValueError(f"Stellar driver changed or is missing for {key}. Restore it or choose a fresh --output.")
            if supplied and fingerprint(supplied) != digests[key]:
                raise ValueError(f"Supplied driver differs from the original input for {key}. Choose a fresh --output.")
        else:
            tasks.append((path, stars[key], channel, age, supplied))
    failures = schedule_jobs(iter(tasks), slots, len(tasks), target=prepare, describe=track_label, result=track_result)
    if failures:
        raise ValueError(f"{failures} stellar track preparation(s) failed. See the worker error above.")
    for path, star, *_ in tasks:
        digests[star_key(star)] = fingerprint(path)
    write_json(manifest, digests)
    return paths


def simulate(root, jobs, age, driver, channel, slots, max_outputs):
    from survival import schedule_jobs
    from stellar_track import validate_parent_prefix
    selected = {job_key(j): j for j in jobs}
    external_key = supplied_track(driver, jobs, age) if driver else None
    tracks, failures = {}, 0
    # Prepare each unique star once. Independent native workers run in parallel within each stage.
    for continuation in (False, True):
        stage = [j for j in jobs if (j["stage"] == TAIL and age is None) == continuation]
        ready = []
        for j in stage:
            if continuation:
                parent = selected[j["parent_id"], j["data_level"]]
                if read_note(root, parent).get("status") != "completed":
                    reason = "Parent job did not complete."
                else:
                    summary = native_result(root.joinpath("runs", *job_key(parent)))
                    reached = summary["outcome"] == "completed_window" and summary["reached_wd_endpoint"]
                    reason = "" if reached else f"Parent ended in {summary['outcome']}."
                if reason:
                    write_json(note_path(root, j), {"status": "blocked", "reason": reason, "parent_id": j["parent_id"]})
                    print(f"{'/'.join(job_key(j))}: {reason}")
                    continue
            ready.append(j)
        if not ready:
            continue
        tracks.update(prepare_tracks(root, ready, channel, age, driver, external_key, slots))
        tasks = []
        for j in ready:
            track = tracks[star_key(j["stellar"])]
            short = None
            if continuation:
                parent = selected[j["parent_id"], j["data_level"]]
                short = tracks[star_key(parent["stellar"])]
                validate_parent_prefix(track, short)
            note = read_note(root, j)
            if note.get("status") == "completed" and (short is None or note.get("seam_check", {}).get("matched")):
                native_result(root.joinpath("runs", *job_key(j)))
                print(f"{'/'.join(job_key(j))}: reused completed result")
                continue
            tasks.append((root, track, j, max_outputs, age, short))
        tasks.sort(key=lambda t: t[2]["level"] / t[2]["spec"]["step_yr"], reverse=True)
        failures += schedule_jobs(iter(tasks), slots, len(tasks), target=execute_named_job)
    return int(bool(failures))


def run_models(action, jobs, catalog, *, output, workers="auto", pilot_age_myr=1., history_stride=None,
               max_outputs=50_000_000, channel="sockets", driver=None, draws=None, bins=10, seed=414,
               ref=None, list_jobs=False, wd_history_stride=None):
    """Entry point for survival.py. Collection and scoring only use explicitly selected job keys."""
    root = Path(output).expanduser().resolve()
    selected = list(jobs)
    if not selected:
        raise ValueError("No matching models.")
    if action == "status":
        for j in selected:
            note = read_note(root, j)
            print(f"{'/'.join(job_key(j)):<40} {note.get('status', 'pending'):<14} "
                  f"{note.get('outcome') or note.get('reason') or ''}")
        return 0
    if action == "collect":
        from collect_results import collect_results
        stats = collect_results(root, selected, reference=ref)
        print(f"{stats['csv']} ({stats['completed']} completed, {stats['incomplete']} incomplete, "
              f"{stats['pending']} pending)")
        if stats["comparison"]:
            print(f"{stats['compared']} outcomes compared; {stats['outcome_mismatches']} differ. "
                  f"{stats['numerical_comparisons']} numerical references. {stats['comparison']}")
        return 0
    if action == "score":
        from geometry_score import score_campaign
        return score_campaign(root, selected, draws=draws, bins=bins, seed=seed)
    age = pilot_age_myr if action == "pilot" else None
    if age is not None and not (math.isfinite(age) and age > 0):
        raise ValueError("--age-myr must be finite and positive.")
    if driver:
        driver = Path(driver).expanduser().resolve()
    jobs = deepcopy(dependencies(selected, catalog, age))
    for job in jobs:
        if channel is not None:
            job["settings"]["worker_options"]["channel_type"] = channel
        if history_stride is not None:
            job["history_stride"] = history_stride
        if job["stage"] == TAIL:
            job["wd_history_stride"] = wd_history_stride if wd_history_stride is not None else 1
    if action == "plan":
        print(f"Output directory: {root}")
        describe_plan(jobs, selected, list_jobs, driver)
        return 0
    if action not in ("run", "pilot"):
        raise ValueError(f"Unknown named campaign action: {action}")
    from orbit_worker import case_lock
    from survival import available_jobs
    if age is not None:
        root = root / "pilots" / f"{age!r}Myr"
    if channel is None:
        channel = jobs[0]["settings"]["worker_options"]["channel_type"]
    slots = min(len(jobs), available_jobs() if workers == "auto" else int(workers))
    if slots < 1:
        raise ValueError("Expected at least one worker.")
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[name] = "1"
    print(f"{len(jobs)} case–resolution jobs, up to {slots} workers. Output: {root}", flush=True)
    with case_lock(root / ".models.lock"):
        register(root, jobs, age)
        return simulate(root, jobs, age, driver, channel, slots, max_outputs)
