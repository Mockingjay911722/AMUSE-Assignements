"""Movie inputs use the production terminal record and only the populated history rows."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from campaign import build_jobs, load_config
from model_catalog import models, select_models
from model_runner import note_path, register, write_json
from movie_history import IneligibleRun, load_movie_history
from orbit_movie import kepler_point, planet_phase, prepare_movie


def saved_run(folder, job, *, companion=True, contact=False):
    """Three native samples in a larger allocation, including dummy outer elements in isolation."""
    folder.mkdir(parents=True)
    spec = job["spec"]
    cfg = spec["cfg"]
    outcome = "surface_contact" if contact else "completed_window"
    counts = dict(n_saved=3, n_states=17)
    inputs = dict(pilot=False, physics={"companion": companion}, cfg=cfg)
    write_json(folder / "run.json", dict(**counts, status="completed", outcome=outcome, inputs=inputs))
    write_json(folder / "job.json", dict(schema="planet_survival_job_v1", suite=job["suite"],
               case=spec["label"], spec=spec, data_level=job["data_level"], pilot_age_Myr=None))

    fields = ("time_yr age_Myr mass_MSun radius_AU stellar_type a_in_AU e_in a_out_AU e_out "
              "mutual_inclination_deg h_in_x h_in_y h_in_z h_out_x h_out_y h_out_z q_in_AU clearance_AU").split()
    history = np.zeros(7, dtype=[(field, "f8") for field in fields])
    rows = history[:3]
    rows["time_yr"] = [0., 50., 150.]
    rows["age_Myr"] = rows["time_yr"] / 1e6
    rows["stellar_type"] = [1, 3, 3] if contact else [1, 11, 11]
    rows["mass_MSun"] = [1.2, 1., 1.] if contact else [1.2, .54, .54]
    rows["a_in_AU"], rows["e_in"] = cfg["a_in_AU"], cfg["e_in"]
    rows["a_out_AU"], rows["e_out"] = cfg["a_out_AU"], cfg["e_out"]
    rows["q_in_AU"] = rows["a_in_AU"] * (1. - rows["e_in"])
    rows["radius_AU"] = [.001, .5, rows["q_in_AU"][-1] - cfg["r_planet_AU"]] if contact else [.001, .0001, .0001]
    rows["clearance_AU"] = rows["q_in_AU"] - rows["radius_AU"] - cfg["r_planet_AU"]
    if contact:
        rows["clearance_AU"][-1] = 0.
    inc = cfg["mutual_inclination_deg"]
    rows["mutual_inclination_deg"] = inc
    rows["h_out_z"], rows["h_in_y"], rows["h_in_z"] = 1., -np.sin(np.deg2rad(inc)), np.cos(np.deg2rad(inc))
    np.save(folder / "history.npy", history)
    epochs = [dict(index=i, time_yr=row["time_yr"], age_Myr=row["age_Myr"], stellar_type=int(row["stellar_type"]))
              for i, row in enumerate(rows[:2])]
    terminal = rows[-1]
    write_json(folder / "summary.json", dict(**counts, pilot=False, within_model_domain=True,
               outcome=outcome, reached_wd_endpoint=not contact, reached_requested_end=not contact,
               end_time_yr=terminal["time_yr"], end_age_Myr=terminal["age_Myr"],
               requested_end_age_Myr=.001 if contact else terminal["age_Myr"],
               source_first_WD_age_Myr=.0009 if contact else rows[1]["age_Myr"],
               event_origin="solver_root" if contact else "end_of_driver", phase_records=epochs))
    state = {field: float(terminal[field]) for field in fields}
    write_json(folder / "checkpoint.json", dict(**counts, terminal=True, outcome=outcome,
               time_yr=terminal["time_yr"], last_saved_time_yr=terminal["time_yr"], state=state, row=state))


def revise(folder, filename, **items):
    path = folder / filename
    write_json(path, {**json.loads(path.read_text()), **items})


class SavedMovies(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.b2, = select_models(models(), presets="B2", levels="n2")

    def movie(self, *args):
        return subprocess.run([sys.executable, str(ROOT / "scripts/survival.py"), "movie", *map(str, args)],
                              cwd=self.root, capture_output=True, text=True, timeout=30)

    def test_isolated_wd_uses_valid_prefix_and_omits_dummy_companion(self):
        folder = self.root / "isolated"
        solo = next(j for j in models() if j["spec"]["inclination_deg"] is None)
        saved_run(folder, solo, companion=False)
        data, columns, meta, label = load_movie_history(folder)
        self.assertIn("white dwarf", label.lower())
        np.testing.assert_array_equal(data["age"], np.array([0., 50., 150.]) / 1e6)
        self.assertIsNone(data["a_out"])
        _, basis, header, _ = prepare_movie(data, columns, meta, frames=12, fps=4)
        self.assertEqual(len(basis), 1)
        self.assertNotIn("brown dwarf", header.lower())

    def test_contact_frame_and_endpoint_hold_place_the_planet_at_pericentre(self):
        folder = self.root / "contact"
        saved_run(folder, self.b2, contact=True)
        data, columns, meta, label = load_movie_history(folder)
        self.assertEqual(label, "Surface contact")
        rows, _, _, _ = prepare_movie(data, columns, meta, frames=24, fps=6)
        self.assertEqual(len(rows), 24)
        self.assertTrue(np.all(np.diff(rows) >= 0))
        terminal = np.flatnonzero(rows == len(data["age"]) - 1)
        self.assertGreater(len(terminal), 1)
        for frame in terminal:
            point = kepler_point(planet_phase(frame, terminal[0], 6, True),
                                 data["a_in"][-1], data["e_in"][-1])
            np.testing.assert_allclose(point, [data["q"][-1], 0.], atol=1e-12)

    def test_rejects_nonterminal_outcomes_and_inconsistent_history(self):
        # Even a completed case whose saved history includes a WD can be a model stop or pilot.
        for change in ("sampled_roche_crossing", "short_window", "pilot", "interrupted"):
            with self.subTest(change=change):
                folder = self.root / change
                saved_run(folder, self.b2)
                if change == "pilot":
                    revise(folder, "summary.json", pilot=True)
                elif change == "interrupted":
                    revise(folder, "run.json", status="interrupted")
                elif change == "short_window":
                    revise(folder, "summary.json", reached_wd_endpoint=False)
                else:
                    for filename in ("summary.json", "run.json", "checkpoint.json"):
                        revise(folder, filename, outcome=change)
                with self.assertRaises(IneligibleRun):
                    load_movie_history(folder)
        broken = self.root / "broken"
        saved_run(broken, self.b2)
        revise(broken, "run.json", n_saved=2)
        with self.assertRaises(ValueError) as error:
            load_movie_history(broken)
        self.assertNotIsInstance(error.exception, IneligibleRun)

    def test_batch_selects_registered_alias_once_and_skips_pending(self):
        b4, = select_models(models(), presets="B4", levels="n2")
        register(self.root, [self.b2, b4], None)
        folder = self.root / "runs" / self.b2["id"] / "n2"
        saved_run(folder, self.b2, contact=True)
        write_json(note_path(self.root, self.b2), dict(status="completed", outcome="surface_contact"))
        result = self.movie("--output", self.root, "--groups-file", ROOT / "configs/example_groups.toml",
                            "--group", "compact", "--preset", "B2", "--level", "n2", "--inspect")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(result.stdout.lower().count("surface contact"), 1)
        self.assertIn("1 inspected", result.stdout)
        self.assertFalse((self.root / "movies").exists())

    def test_direct_continuation_requires_the_registered_parent_check(self):
        tail, = select_models(models(), presets="GC_B2", levels="n2")
        register(self.root, [tail], None)
        folder = self.root / "runs" / tail["id"] / "n2"
        saved_run(folder, tail)
        write_json(note_path(self.root, tail), dict(status="completed", outcome="completed_window"))
        with self.assertRaises(IneligibleRun):
            load_movie_history(folder)
        result = self.movie("--run-dir", folder, "--inspect")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("ineligible", result.stdout)

    def test_custom_toml_selection_and_existing_movie(self):
        config = load_config(ROOT / "configs/single_system.toml")
        job, = build_jobs(config)
        write_json(self.root / "campaign.json", dict(schema=1, config=config, pilot_age_Myr=None))
        folder = self.root / "runs" / job["suite"] / job["case"] / job["data_level"]
        saved_run(folder, job)
        result = self.movie("--output", self.root, "--suite", job["suite"], "--case", job["case"], "--inspect")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("white dwarf", result.stdout.lower())

        destination = folder / "orbit.mp4"
        destination.write_bytes(b"existing movie")
        result = self.movie("--run-dir", folder)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(destination.read_bytes(), b"existing movie")


if __name__ == "__main__":
    unittest.main()
