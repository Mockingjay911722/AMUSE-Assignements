import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from campaign import build_jobs, load_config, select_jobs, settings_for
from collect_results import PROJECT_RESULTS_CSV, RESULT_FIELDS, _wd_metrics, collect_results
from model_catalog import models
from orbit_worker import load_driver
from survey_orbits import fh_coupling_counts


def identity(row):
    return row["suite"], row["case"], row["data_level"]


class ReferenceCampaign(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = load_config()
        cls.jobs = build_jobs(cls.config)
        cls.by_key = {identity(job): job for job in cls.jobs}
        with PROJECT_RESULTS_CSV.open(newline="", encoding="utf-8") as f:
            cls.project_results = list(csv.DictReader(f))
        cls.archive = [{**r, "suite": r["legacy_suite"], "case": r["legacy_case"]}
                       for r in cls.project_results if r["legacy_suite"]]

    def test_exact_reference_schedule(self):
        self.assertCountEqual(map(identity, self.jobs), map(identity, self.archive))
        self.assertEqual(len(self.by_key), 214)

    def test_project_results_match_model_catalog(self):
        keys = [(j["group"], j["model"], j["data_level"]) for j in models()]
        self.assertCountEqual(keys, map(identity, self.project_results))
        self.assertEqual(len(set(keys)), 284)
        self.assertEqual(list(self.project_results[0]), RESULT_FIELDS)

    def test_compare_subsets_and_older_references(self):
        # A legacy output can compare against the merged table using its original
        # identity. A named rerun can also compare against an older three-key CSV.
        legacy = self.by_key["survey", "a1_i60", "n2"]
        named = next(j for j in models() if j["legacy_case"] == legacy["case"]
                     and j["legacy_suite"] == legacy["suite"] and j["data_level"] == "n2")
        original = next(row for row in self.archive if identity(row) == identity(legacy))
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            stats = collect_results(root, [legacy], reference=PROJECT_RESULTS_CSV)
            self.assertEqual((stats["pending"], stats["unmatched"]), (1, 0))
            with stats["comparison"].open() as f:
                self.assertEqual(list(map(identity, csv.DictReader(f))), [identity(legacy)])
            # A mapped legacy rerun retains its old on-disk path and reports its
            # scientific identity even when the native worker was interrupted.
            native = root / "runs" / legacy["suite"] / legacy["case"] / "n2"
            native.mkdir(parents=True)
            (native / "run.json").write_text(json.dumps({"status": "interrupted"}))
            mapped = {k: v for k, v in named.items() if k != "id"}
            stats = collect_results(root, [mapped], reference=PROJECT_RESULTS_CSV)
            self.assertEqual((stats["incomplete"], stats["unmatched"]), (1, 0))
            with stats["comparison"].open() as stream:
                comparison, = csv.DictReader(stream)
            self.assertEqual(identity(comparison), (named["group"], named["model"], "n2"))
            self.assertEqual(comparison["status"], "interrupted")
            path = root / "historical.csv"
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=["suite", "case", "data_level", "record_type", "outcome"],
                                        extrasaction="ignore")
                writer.writeheader()
                writer.writerow(original)
            stats = collect_results(root, [named], reference=path)
            self.assertEqual((stats["pending"], stats["unmatched"]), (1, 0))

    def test_named_completed_record_and_score(self):
        job = next(j for j in models() if j["alias"] == "B2" and j["data_level"] == "n2")
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            folder = root / "runs" / job["id"] / "n2"
            folder.mkdir(parents=True)
            note = root / "jobs" / job["id"] / "n2.json"
            note.parent.mkdir(parents=True)
            note.write_text(json.dumps({"status": "completed"}))
            (folder / "job.json").write_text(json.dumps(dict(case=job["spec"]["label"], data_level="n2",
                                                              suite=job["suite"], spec=job["spec"])))
            record = dict(n_states=20, n_saved=3, status="completed", outcome="completed_window",
                          inputs={"cfg": job["spec"]["cfg"]})
            summary = dict(n_states=20, n_saved=3, outcome="completed_window", reached_wd_endpoint=True,
                           within_model_domain=True, reached_requested_end=True, end_age_Myr=6500.,
                           minimum_sampled_clearance_AU=.04, sampled_emax=.1, final_a_in_AU=2.1, final_e_in=.1,
                           final_a_out_AU=22., final_e_out=.001, source_WD_mass_MSun=.54)
            (folder / "run.json").write_text(json.dumps(record))
            (folder / "summary.json").write_text(json.dumps(summary))
            (root / "geometry_scores.csv").write_text(
                "run_id,data_level,status,window,score,mc_relative_error,all_1sigma_hits,draws\n"
                f"{job['id']},n2,scored,endpoint,0.42,0.02,1,1000\n")
            stats = collect_results(root, [job], reference=PROJECT_RESULTS_CSV)
            self.assertEqual((stats["completed"], stats["compared"], stats["outcome_mismatches"]), (1, 1, 0))
            with stats["csv"].open() as stream:
                row, = csv.DictReader(stream)
            self.assertEqual(identity(row), (job["group"], job["model"], "n2"))
            self.assertEqual((row["geometry_score"], row["geometry_hits"]), ("0.42", "1"))
            self.assertAlmostEqual(float(row["final_q_in_AU"]), 1.89)
            with stats["comparison"].open() as stream:
                compared, = csv.DictReader(stream)
            self.assertEqual(compared["outcome_matches"], "True")
            self.assertAlmostEqual(float(compared["delta_WD_mass_MSun"]), .54 - .5402237592911248)

    def test_wd_statistics_use_only_the_populated_wd_interval(self):
        import numpy as np

        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            dtype = [(k, "f8") for k in ("time_yr", "e_in", "q_in_AU", "stellar_type")]
            history = np.zeros(7, dtype=dtype)
            history[:4] = [(0, .99, .1, 1), (100, .1, 1.8, 11),
                           (110, .3, 1.4, 11), (140, .3, 1.4, 11)]
            np.save(folder / "history.npy", history)
            summary = dict(phase_records=[dict(time_yr=100, stellar_type=11)],
                           n_saved=4, end_time_yr=140, reached_wd_endpoint=True)
            metrics = _wd_metrics(folder, summary, duration=40)
            self.assertEqual(metrics["wd_sample_count"], 3)
            self.assertAlmostEqual(metrics["wd_time_fraction_e_lt_0p2"], 5 / 40)
            self.assertEqual(metrics["wd_e_max"], .3)
            self.assertEqual(metrics["wd_sampled_min_pericentre_AU"], 1.4)
            self.assertEqual(metrics["wd_max_sample_gap_yr"], 30)
            with self.assertRaisesRegex(ValueError, "Recorded WD interval"):
                _wd_metrics(folder, summary, duration=50)

    def test_project_results_tables_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            results_csv = root / "data" / "planet_survival_results.csv"
            results_csv.parent.mkdir()
            results_csv.write_text("project results")
            output = root / "rerun"
            output.mkdir()
            (output / results_csv.name).symlink_to(results_csv)
            alias = root / "alias"
            alias.symlink_to(results_csv.parent, target_is_directory=True)
            with patch("collect_results.PROJECT_RESULTS_CSV", results_csv):
                for destination in (results_csv.parent, alias, output):
                    with self.subTest(destination=destination), self.assertRaises(ValueError):
                        collect_results(destination, [])
                self.assertEqual(results_csv.read_text(), "project results")

    def test_historical_save_cadence(self):
        for row in self.archive:
            with self.subTest(job=identity(row)):
                stride = self.by_key[identity(row)]["history_stride"]
                wide_stride = row["suite"] in ("kmt-eccentric", "kmt-envelope")
                self.assertEqual(stride, 16 if wide_stride else 8)
                if row["integrated_states"] and row["saved_history_rows"]:
                    # Five stellar type transitions and one terminal row may be off-stride.
                    regular = 1 + (int(row["integrated_states"]) - 1) // stride
                    self.assertIn(int(row["saved_history_rows"]) - regular, range(7))

    def test_save_override_preserves_physics_and_coupling(self):
        changed = select_jobs(self.jobs, history_stride=3)
        self.assertEqual(changed, [{**job, "history_stride": 3} for job in self.jobs])
        self.assertEqual({job["history_stride"] for job in self.jobs}, {8, 16})
        with self.assertRaises(ValueError):
            select_jobs(self.jobs, history_stride=0)

    def test_cli_plan_outside_project(self):
        script = ROOT / "scripts/survival.py"
        command = [sys.executable, str(script), "plan", "--suite", "survey", "--case", "a1_i60",
                   "--level", "n2", "--history-stride", "3", "--list"]
        with tempfile.TemporaryDirectory() as cwd:
            result = subprocess.run(command, cwd=cwd, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertRegex(result.stdout, r"(?m)^survey\s+a1_i60\s+n2\s+stride=3\b")
            self.assertEqual(list(Path(cwd).iterdir()), [])

    def test_shared_model_matches_original_run(self):
        record = json.loads((ROOT / "reference/run.json").read_text(encoding="utf-8"))
        settings = settings_for(self.config)
        for name in ("cfg", "physics", "rtol", "atol", "worker_options", "limits"):
            with self.subTest(setting=name):
                self.assertEqual(settings[name], record["inputs"][name])
        self.assertEqual(settings["max_mass_fraction"], 0.002)
        self.assertEqual(settings["max_radius_fraction"], 0.01)
        self.assertEqual(settings["tight_factor"], 10)

    def test_distinct_tide_models_and_orientations(self):
        off = self.by_key["kmt", "a1_i0_outer15_friction_off", "n1"]["spec"]["cfg"]
        self.assertFalse(off["tides"])
        self.assertTrue(off["tidal_bulges"] and off["rotation_bulges"])
        key = ("kmt-adaptive", "a1_i0_outer15_planet_tides_only", "n2")
        planet = self.by_key[key]["spec"]["cfg"]
        self.assertTrue(planet["tides"])
        self.assertFalse(planet["tides_star"])
        isolated = self.by_key["kmt-envelope", "a1_isolated_hurley", "n2"]["spec"]
        self.assertIsNone(isolated["inclination_deg"])
        self.assertEqual(isolated["cfg"]["stellar_tide_prescription"], 1)
        key = ("kmt-eccentric", "a1_i40_outer15_e0.3_w90_star_tv300", "n2")
        eccentric = self.by_key[key]["spec"]["cfg"]
        outer = (eccentric["a_out_AU"], eccentric["e_out"], eccentric["omega_out_deg"])
        self.assertEqual(outer, (15, 0.3, 90))

    @unittest.skipUnless(os.environ.get("SURVIVAL_REFERENCE_DRIVER"),
                         "set SURVIVAL_REFERENCE_DRIVER to the original driver.npz")
    def test_original_driver_target_count(self):
        driver = load_driver(os.environ["SURVIVAL_REFERENCE_DRIVER"])
        job = self.by_key["survey", "a1_i60", "n2"]
        settings = settings_for(self.config)
        count, level = fh_coupling_counts(driver, job["spec"]["step_yr"],
                                          max_mass_fraction=settings["max_mass_fraction"],
                                          max_radius_fraction=settings["max_radius_fraction"],
                                          subdivisions=job["level"])
        self.assertEqual(len(driver["time_yr"]), 1_668_280)
        self.assertEqual(1 + int(count.sum()) * level, 3_914_275)


if __name__ == "__main__":
    unittest.main()
