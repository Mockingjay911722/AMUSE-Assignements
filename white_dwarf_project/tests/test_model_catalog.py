"""Scientific identifiers and native inputs behind the project model selector."""

from pathlib import Path
import math
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from model_catalog import models, select_models


class ModelCatalog(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs = models()
        cls.by_key = {(j["id"], j["data_level"]): j for j in cls.jobs}

    def select(self, **kwargs):
        return select_models(self.jobs, **kwargs)

    def test_select_whole_catalog(self):
        self.assertEqual(self.select(groups="all"), self.jobs)
        self.assertEqual(len(self.by_key), 284)
        self.assertEqual(len({j["model"] for j in self.jobs}), 165)
        self.assertEqual({j["group"] for j in self.jobs},
                         {"survey", "orbits", "stellar", "tides", "validation", "wd-evolution"})

    def test_group_union_and_level_filter(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "groups.toml"
            path.write_text('[groups]\nshortlist = ["B2", "GC_B2", "bd12-i40"]\n')
            selected = self.select(presets=["B2", "GW40"], groups=["shortlist", "validation"],
                                   levels=["n2", "n4"], groups_file=path)
        self.assertCountEqual([(j["alias"], j["data_level"]) for j in selected],
                              [("B2", "n2"), ("GC_B2", "n2"), ("B4", "n2"),
                               ("GW40", "n2"), ("N1", "n4")])

    def test_historical_aliases_preserve_numerical_jobs(self):
        source = "kmt-eccentric/a1_i40_outer15_e0.3_w0_star_tv300"
        self.assertEqual(self.select(presets=source), self.select(presets="K00"))
        original, _ = self.select(presets=source)
        fine, tight = self.select(groups="validation")
        self.assertEqual((fine["data_level"], tight["data_level"]), ("n4", "n4_tight"))
        for j in (fine, tight):
            self.assertEqual(j["id"], original["id"])
            self.assertEqual(j["spec"], original["spec"])
            self.assertEqual(j["settings"], original["settings"])
            self.assertEqual(j["level"], 4)
        self.assertFalse(fine["tight"])
        self.assertTrue(tight["tight"])
        self.assertEqual(len(self.select(presets=original["id"])), 4)
        coarse, finer = self.select(presets=["W3", "W4"])
        self.assertEqual(coarse["id"], finer["id"])
        self.assertEqual(self.select(presets="W3"), [coarse])
        self.assertEqual(self.select(presets="W4"), [finer])
        self.assertEqual(self.select(presets=coarse["id"]), [coarse, finer])
        with self.assertRaises(ValueError):
            self.select(presets="W3", levels="n2")

    def test_every_continuation_inherits_its_actual_parent(self):
        tails = self.select(groups="wd-evolution")
        self.assertEqual(len(tails), 8)
        for job in tails:
            with self.subTest(alias=job["alias"]):
                parent = self.by_key[job["parent_id"], job["data_level"]]
                self.assertEqual(parent["stellar"]["wd_after_yr"], 100)
                self.assertEqual(job["stellar"], {**parent["stellar"], "wd_after_yr": 1_000_000,
                                                 "wd_tail_step_yr": 200})
                for field in ("spec", "settings", "history_stride", "tight", "level"):
                    self.assertEqual(job[field], parent[field])
        fallback, = self.select(presets="W5")
        self.assertEqual(self.by_key[fallback["parent_id"], "n2"]["alias"], "E1")
        self.assertEqual(fallback["spec"]["cfg"]["e_in"], 0.1)
        self.assertEqual(fallback["spec"]["inclination_deg"], 0)

    def test_lighter_star_preserves_physical_spin_and_initial_orbit(self):
        reference, = self.select(presets="B2", levels="n2")
        lighter, = self.select(presets="GL_B2", levels="n2")
        self.assertEqual(lighter["comparison"], reference["id"])
        self.assertEqual(lighter["stellar"]["initial_mass_MSun"], 1.1)
        self.assertEqual(lighter["stellar"]["metallicity"], 0.03)
        base = reference["spec"]["cfg"]
        cfg = lighter["spec"]["cfg"]
        for field in ("a_in_AU", "a_out_AU", "mutual_inclination_deg", "e_in", "e_out",
                      "tV_star_yr", "tV_planet_yr", "m_bd_MSun", "m_planet_MSun"):
            self.assertEqual(cfg[field], base[field])
        spin_ratio = math.sqrt((1.2 + base["m_planet_MSun"]) / (1.1 + base["m_planet_MSun"]))
        for field in ("spin_star_over_n", "spin_planet_over_n"):
            self.assertAlmostEqual(cfg[field], base[field] * spin_ratio)
        self.assertEqual(lighter["history_stride"], 8)
        self.assertEqual(self.select(presets="T1")[0]["history_stride"], 16)


if __name__ == "__main__":
    unittest.main()
