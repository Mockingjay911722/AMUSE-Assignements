"""Public CLI regression checks for custom selections and rerun directories."""
from contextlib import redirect_stdout
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from campaign import build_jobs, load_config
from model_catalog import models, select_models
import survival


class ModelCLI(unittest.TestCase):
    def invoke(self, *args):
        output = io.StringIO()
        with patch.object(sys, "argv", ["survival.py", *map(str, args)]), redirect_stdout(output):
            status = survival.main()
        self.assertEqual(status, 0)
        return output.getvalue()

    def test_combine_named_groups_and_presets(self):
        names = self.invoke("catalog", "--groups-file", ROOT / "configs/example_groups.toml",
                            "--group", "compact", "--preset", "GW40", "--preset", "B2", "--level", "n2", "--list")
        self.assertIn("3 recorded jobs across 3 named models", names)
        for label in ("bd10.5-i40", "bd12-i40", "bd40-i40"):
            self.assertEqual(names.count(label), 1)
        with self.assertRaisesRegex(ValueError, "Choose named"):
            self.invoke("plan", "--group", "orbits", "--case", "a1_i60")

    def test_single_system_inherits_only_physics(self):
        config = load_config(ROOT / "configs/single_system.toml")
        job, = build_jobs(config)
        baseline, = select_models(models(), presets="B2", levels="n2")
        self.assertEqual(job["spec"], baseline["spec"])
        self.assertEqual(job["data_level"], "n2")
        self.assertEqual(job["history_stride"], 8)
        with tempfile.TemporaryDirectory() as work:
            scratch = Path(work)
            description = self.invoke("plan", "--config", ROOT / "configs/single_system.toml",
                                      "--output", scratch / "preview", "--list")
            self.assertIn("a1_i40_outer10.5_star_tv300", description)
            self.assertFalse((scratch / "preview").exists())
            config = scratch / "empty.toml"
            config.write_text('base = "survival_reference"\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "at least one suite"):
                load_config(config)

    def test_default_collect_uses_registered_named_jobs(self):
        with tempfile.TemporaryDirectory() as work:
            project_data = Path(work)
            named, grid = project_data / "model_runs", project_data / "survival_campaign"
            named.mkdir()
            job, = select_models(models(), presets="B2", levels="n2")
            plan = {"schema": "planet_survival_models_v1", "pilot_age_myr": None, "jobs": [job]}
            (named / "plan.json").write_text(json.dumps(plan), encoding="utf-8")
            with patch.object(survival, "MODEL_OUTPUT", named), patch.object(survival, "DEFAULT_OUTPUT", grid):
                self.invoke("collect", "--compare")
                self.assertFalse(grid.exists())
                with (named / "reference_comparison.csv").open(newline="", encoding="utf-8") as file:
                    row, = csv.DictReader(file)
                self.assertEqual((row["case"], row["data_level"], row["status"]), ("bd10.5-i40", "n2", "pending"))
                grid.mkdir()
                (grid / "campaign.json").write_text("{}", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "Both default run directories"):
                    self.invoke("collect", "--compare")
                self.invoke("collect", "--output", named, "--compare")


if __name__ == "__main__":
    unittest.main()
