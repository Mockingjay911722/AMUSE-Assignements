"""Read the populated portion of a finished native orbit history for a movie."""
from functools import lru_cache
from pathlib import Path

import numpy as np

from model_runner import PLAN_SCHEMA, TAIL, read_json, read_note, star_key
from survey_orbits import FH_WD_TYPES, fh_array_digest, fh_read_case


class IneligibleRun(ValueError):
    """The selected orbit has no production contact or verified WD endpoint to animate."""


def _campaign(folder, root, job):
    # A directly selected run may still belong to a campaign. Honour its status
    # and continuation checks just as we do when selecting by preset or group.
    if root is None:
        for directory in folder.parents:
            if directory.name == "runs" and any((directory.parent / name).is_file()
                                                for name in ("plan.json", "campaign.json")):
                root = directory.parent
                break
    if root is None:
        return None, job, {}
    root = Path(root).resolve()
    if (root / "plan.json").is_file():
        plan = read_json(root / "plan.json")
        if plan.get("schema") != PLAN_SCHEMA:
            raise ValueError(f"Unrecognized model plan in {root}")
        if plan["pilot_age_myr"] is not None:
            raise IneligibleRun("pilot")
        if job is None:
            job = next((entry for entry in plan["jobs"] if
                        (entry["id"], entry["data_level"]) == (folder.parent.name, folder.name)), None)
            if job is None:
                raise ValueError(f"Run is absent from {root / 'plan.json'}")
        if folder != root / "runs" / job["id"] / job["data_level"]:
            raise ValueError(f"Selected model and run directory disagree: {folder}")
        note = read_note(root, job)
        if note.get("status") != "completed":
            raise IneligibleRun(note.get("status", "pending"))
        if job["stage"] == TAIL and (note.get("seam_check") or {}).get("matched") is not True:
            raise IneligibleRun("WD continuation has no verified parent state")
        return root, job, note
    if (root / "campaign.json").is_file() and read_json(root / "campaign.json").get("pilot_age_Myr") is not None:
        raise IneligibleRun("pilot")
    return root, job, {}


def _outcome(folder, run, summary, notebook, note):
    outcome = run["outcome"]
    if summary["outcome"] != outcome or note.get("outcome", outcome) != outcome:
        raise ValueError(f"Recorded outcomes disagree in {folder}")
    inputs = run["inputs"]
    if inputs.get("pilot") or summary.get("pilot"):
        raise IneligibleRun("pilot")
    if notebook:
        # Notebook 06 uses the same dense-history schema for short validation
        # replays. Only the full stellar evolution records a WD formation age.
        if summary.get("source_first_WD_age_Myr") is None:
            raise IneligibleRun("notebook replay has no full stellar track to WD formation")
    elif summary.get("pilot") is not False and inputs.get("pilot") is not False:
        raise IneligibleRun("missing production/pilot metadata")
    if summary.get("within_model_domain") is not True:
        raise IneligibleRun(f"outside the model domain ({outcome})")
    tail = inputs.get("wd_history_stride") is not None or summary.get("wd_history_stride") is not None
    if tail and (note.get("seam_check") or {}).get("matched") is not True:
        raise IneligibleRun("WD continuation has no verified parent state")
    if outcome == "surface_contact":
        return "Surface contact"
    if (outcome == "completed_window" and summary.get("reached_requested_end") is True
            and (summary.get("reached_wd_endpoint") is True or notebook)):
        return "Reached the white dwarf endpoint"
    raise IneligibleRun(f"{outcome} without a verified contact or WD endpoint")


def _stage_intervals(age, stage):
    stage = np.where(stage == 0, 1, stage)  # SeBa codes 0 and 1 are both main sequence.
    starts = np.r_[0, np.flatnonzero(np.diff(stage)) + 1]
    return np.r_[age[starts], age[-1]], stage[starts].astype(int)


@lru_cache(maxsize=8)
def _driver_intervals(path, mtime_ns, size, native_digest, uses_envelope):
    # Cache only the small stage table; several selected orbits may share a
    # multi-million-knot track. A changed file or different native hash misses.
    from orbit_worker import load_driver
    track = load_driver(path, evolving_tide=uses_envelope)
    if fh_array_digest(track.values()) != native_digest:
        raise ValueError(f"The stellar track differs from the driver recorded for the orbit: {path}")
    return _stage_intervals(track["age_Myr"], track["stellar_type"])


def _notebook_intervals(path, columns, inputs, summary):
    # This schema kept its own stellar driver beside the orbit, without a hash.
    # Reconstruct the notebook's stellar inputs at the exact coupling times.
    from orbit_worker import load_driver
    track = load_driver(path)
    wd = np.flatnonzero(np.isin(track["stellar_type"], FH_WD_TYPES))
    if not len(wd):
        raise ValueError(f"No white dwarf phase in the notebook stellar driver: {path}")
    if not np.isclose(track["age_Myr"][wd[0]], summary["source_first_WD_age_Myr"], rtol=0, atol=2e-9):
        raise ValueError(f"Notebook WD formation age disagrees with its stellar driver: {path}")
    t = track["time_yr"]
    times = columns["time_yr"]
    if times[0] < t[0] or times[-1] > t[-1]:
        raise ValueError(f"Notebook stellar driver misses recorded orbital epochs: {path}")
    limits = inputs.get("limits", {})
    # Interpolate in years as in the notebook; converting Gyr-old samples to
    # Myr and back can move an epoch across a sharp stellar-type transition.
    fields = (("mass_MSun", limits.get("mass_transfer_relative", 1e-9), 0.),
              ("radius_AU", limits.get("radius_transfer_relative", 1e-8),
               limits.get("radius_transfer_absolute_AU", 1e-11)))
    for offset in range(0, len(times), 65_536):
        part = slice(offset, offset + 65_536)
        epochs = times[part]
        stage = track["stellar_type"][np.searchsorted(t, epochs, side="right") - 1]
        if not np.array_equal(stage, columns["stellar_type"][part]):
            raise ValueError(f"Notebook stellar types disagree with its driver: {path}")
        for key, rtol, atol in fields:
            expected = np.interp(epochs, t, track[key])
            if not np.allclose(columns[key][part], expected, rtol=rtol, atol=atol):
                raise ValueError(f"Notebook {key} disagrees with its stellar driver: {path}")
    return _stage_intervals(track["age_Myr"], track["stellar_type"])


def _timeline(folder, root, job, inputs, summary, data, columns, driver, notebook):
    # Every stellar phase change was saved, including with a large history stride.
    # Only a verified stellar track can extend a contact movie's timeline.
    if driver is not None:
        path = Path(driver).expanduser().resolve()
        if not path.is_file():
            raise ValueError(f"Stellar driver does not exist: {path}")
    else:
        path = None
        if summary["outcome"] == "surface_contact":
            if root is not None and job and job.get("id"):
                path = root / "tracks" / (star_key(job["stellar"]) + ".npz")
            elif root is not None:
                path = root / "stellar_driver.npz"
            if path is None or not path.is_file():
                path = folder / "driver.npz"
            if not path.is_file():
                path = None
    if path is None:
        return _stage_intervals(data["age"], data["stage"]), "saved orbit history"
    if notebook:
        if path.resolve() != (folder / "driver.npz").resolve():
            raise ValueError("Notebook 06 records its input as driver.npz beside history.npy. Use that track.")
        intervals = _notebook_intervals(path, columns, inputs, summary)
    else:
        digest = inputs.get("driver_digest")
        if not digest:
            raise ValueError("Cannot verify the stellar track: the native orbit has no driver digest.")
        info = path.stat()
        intervals = _driver_intervals(path, info.st_mtime_ns, info.st_size, digest,
                                      inputs["cfg"].get("stellar_tide_prescription") == 1)
    if not np.isclose(intervals[0][-1], summary["requested_end_age_Myr"], rtol=0, atol=2e-9):
        raise ValueError(f"Driver endpoint and recorded requested age disagree for {folder}")
    return intervals, f"stellar driver {path}"


def load_movie_history(folder, *, job=None, root=None, driver=None):
    """Return display arrays, original columns, (summary, run), and the terminal label.

    The native NPY is memory mapped. Only n_saved rows were populated; the
    remaining capacity can be very large for orbits that encountered contact.
    """
    folder = Path(folder).expanduser().resolve()
    root, job, note = _campaign(folder, root, job)
    path = folder / "run.json"
    if not path.is_file():
        if note:
            raise ValueError(f"Completed job has no {path}")
        raise IneligibleRun("missing run.json (no completed native run)")
    run = read_json(path)
    if run.get("status") != "completed":
        raise IneligibleRun(run.get("status", "missing status"))
    inputs = run["inputs"]
    notebook = inputs.get("schema") == "full_history_v1"
    if (folder / "job.json").is_file():
        provenance = read_json(folder / "job.json")
        if provenance.get("pilot_age_Myr") is not None:
            raise IneligibleRun("pilot")
        if job is not None and (provenance["suite"], provenance["case"], provenance["data_level"]) != (
            job["suite"], job["spec"]["label"], job["data_level"]
        ):
            raise ValueError(f"Native job metadata and selected model disagree in {folder}")
    summary = read_json(folder / "summary.json")
    endpoint = _outcome(folder, run, summary, notebook, note)
    checkpoint = read_json(folder / "checkpoint.json")
    n_saved = run.get("n_saved", run["n_states"])
    if (type(n_saved) is not int or not 1 <= n_saved <= run["n_states"]
            or checkpoint["terminal"] is not True
            or checkpoint["n_states"] != run["n_states"]
            or checkpoint.get("n_saved", checkpoint["n_states"]) != n_saved
            or checkpoint.get("outcome", run["outcome"]) != run["outcome"]
            or checkpoint["time_yr"] != summary["end_time_yr"]):
        raise ValueError(f"Inconsistent terminal checkpoint and native metadata in {folder}")
    columns, summary = fh_read_case(folder)
    companion = inputs["physics"]["companion"]
    if type(companion) is not bool:
        raise ValueError(f"Missing companion setting in {folder}")
    data = dict(age=columns["age_Myr"], stage=columns["stellar_type"], mass=columns["mass_MSun"],
                radius=columns["radius_AU"], a_in=columns["a_in_AU"], e_in=columns["e_in"],
                a_out=columns["a_out_AU"] if companion else None, e_out=columns["e_out"] if companion else None,
                inc=columns["mutual_inclination_deg"] if companion else None, clearance=columns["clearance_AU"])
    for key, values in data.items():
        if values is not None and (values.shape != (n_saved,) or not np.isfinite(values).all()):
            raise ValueError(f"Invalid saved {key} column in {folder}")
    if (any(np.any(data[key] <= 0) for key in ("mass", "radius", "a_in"))
            or np.any((data["e_in"] < 0) | (data["e_in"] >= 1))
            or (companion and (np.any(data["a_out"] <= 0) or np.any((data["e_out"] < 0) | (data["e_out"] >= 1))
                                or np.any((data["inc"] < 0) | (data["inc"] > 180))))):
        raise ValueError(f"Invalid mass, radius or orbital elements in {folder}")
    age, stage = data["age"], data["stage"]
    if (np.any(np.diff(age) <= 0) or age[-1] != summary["end_age_Myr"]
            or not np.allclose(age, age[0] + columns["time_yr"] / 1e6, rtol=0, atol=2e-9)
            or np.any(stage != np.floor(stage))):
        raise ValueError(f"Invalid stellar age or phase sequence in {folder}")
    if endpoint != "Surface contact" and (stage[-1] not in FH_WD_TYPES
            or not np.isclose(age[-1], summary["requested_end_age_Myr"], rtol=0, atol=2e-9)):
        raise ValueError(f"The final saved state does not match the recorded WD endpoint in {folder}")
    data["q"] = data["a_in"] * (1 - data["e_in"])
    data["stage"] = stage.astype(int)
    data["timeline"], data["timeline_source"] = _timeline(folder, root, job, inputs, summary, data, columns, driver, notebook)
    return data, columns, (summary, run), endpoint
