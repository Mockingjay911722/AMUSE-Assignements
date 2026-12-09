"""Small synthetic WD histories exercise the replay checks and incremental scoring without AMUSE."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_score import score_campaign
from model_catalog import models, select_models
from model_runner import job_key, note_path, read_json, register, verify_seam, write_json


def sample_result(root, job, times):
    key = job_key(job)
    folder = root.joinpath("runs", *key)
    folder.mkdir(parents=True)
    state = dict(mass_MSun=.53, radius_AU=.00005, a_in_AU=2.2, a_out_AU=23., e_in=.1, e_out=.2,
                 mutual_inclination_deg=0.)
    for side in ("in", "out"):
        for axis in "xyz":
            state[f"h_{side}_{axis}"] = float(axis == "z")
            state[f"ev_{side}_{axis}"] = state[f"e_{side}"] if axis == "x" else 0.
    for body in ("star", "planet"):
        for axis in "xyz":
            state[f"omega_{body}_{axis}"] = 0.
    table = np.zeros(len(times), dtype=[(k, "f8") for k in ("time_yr", "stellar_type", *state)])
    for field, value in state.items():
        table[field] = value
    table["time_yr"] = times
    table["stellar_type"] = [1] + [11] * (len(times) - 1)
    np.save(folder / "history.npy", table)
    counts = dict(n_saved=len(times), n_states=len(times))
    write_json(folder / "checkpoint.json", {**counts, "terminal": True, "time_yr": times[-1], "state": state})
    write_json(folder / "summary.json", {**counts, "outcome": "completed_window", "within_model_domain": True,
               "reached_wd_endpoint": True, "end_time_yr": times[-1],
               "phase_records": [{"time_yr": times[1], "stellar_type": 11}]})
    write_json(folder / "run.json", {**counts, "status": "completed", "outcome": "completed_window",
               "inputs": {"physics": {"companion": True}, "cfg": {"m_planet_MSun": 5e-6}}})
    driver = root / (job["id"] + ".npz")
    np.savez(driver, time_yr=times, age_Myr=np.array(times)/1e6, stellar_type=table["stellar_type"],
             mass_MSun=table["mass_MSun"], radius_AU=table["radius_AU"])
    return driver


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


class ReplayAndScoring(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        jobs = select_models(models(), presets=["B2", "GC_B2"], levels=["n2"])
        self.parent, self.tail = sorted(jobs, key=lambda j: bool(j["parent_id"]))
        self.tail["stellar"]["wd_after_yr"] = 200.
        register(self.root, jobs, None)
        self.short = sample_result(self.root, self.parent, [0., 10., 110.])
        self.long = sample_result(self.root, self.tail, [0., 10., 110., 160., 210.])

    def test_replay_rejects_different_apsidal_direction(self):
        checkpoint = self.root.joinpath("runs", *job_key(self.parent), "checkpoint.json")
        data = read_json(checkpoint)
        data["state"]["ev_in_x"] *= -1  # Same eccentricity magnitude and semimajor axis.
        write_json(checkpoint, data)
        with self.assertRaisesRegex(RuntimeError, "reproduce"):
            verify_seam(self.root, self.tail, self.short, self.long)

    def test_partial_score_update_keeps_other_windows_and_bins(self):
        seam = verify_seam(self.root, self.tail, self.short, self.long)
        self.assertEqual(seam["time_yr"], 110.)
        write_json(note_path(self.root, self.parent), {"status": "completed"})
        write_json(note_path(self.root, self.tail), {"status": "completed", "seam_check": seam})
        self.assertEqual(score_campaign(self.root, [self.tail], draws=160, bins=2), 0)
        path, detail = self.root / "geometry_scores.csv", self.root / "geometry_scores_bins.csv"
        tail_rows, tail_bins = read_rows(path), read_rows(detail)
        self.assertEqual({r["window"] for r in tail_rows}, {"wd100", "wd_history"})
        self.assertEqual(len(tail_bins), 2)
        self.assertEqual(score_campaign(self.root, [self.parent], draws=300, bins=2), 0)
        rows = read_rows(path)
        self.assertEqual([r for r in rows if r["run_id"] == self.tail["id"]], tail_rows)
        self.assertEqual(read_rows(detail), tail_bins)
        self.assertEqual([(r["window"], r["draws"]) for r in rows if r["run_id"] == self.parent["id"]],
                         [("endpoint", "300")])


if __name__ == "__main__":
    unittest.main()
