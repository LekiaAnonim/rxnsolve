"""levers: ranked ways to raise or lower target species (needs Cantera)."""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from rxnsolve import levers as LV  # noqa: E402

try:
    import cantera as ct
    HAVE_CANTERA = True
except ImportError:
    HAVE_CANTERA = False


class TestTargets(unittest.TestCase):
    def test_parse_targets(self):
        self.assertEqual(LV.parse_targets(["NO:down", "H2:up", "CO"]), [("NO", -1), ("H2", 1), ("CO", -1)])
        with self.assertRaises(ValueError):
            LV.parse_targets(["NO:sideways"])


@unittest.skipUnless(HAVE_CANTERA, "Cantera is not installed")
class TestStirredReactor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gas = ct.Solution("gri30.yaml")
        cls.res = LV.levers("gri30.yaml", ["NO:down", "CO:down"], "CH4", phi=0.9, max_rates=8, steps=2,
                            top=3, gas=cls.gas)

    def test_every_operating_setting_is_tried_both_ways(self):
        labels = " ".join(r["change"] for r in self.res["operating"] + self.res["operating_failed"])
        for word in ("phi", "pressure", "inlet temperature", "residence time"):
            self.assertEqual(labels.count(word), 2, word)

    def test_rows_are_ranked_by_the_first_target(self):
        gains = [r["gain"][0] for r in self.res["operating"]]
        self.assertEqual(gains, sorted(gains, reverse=True))

    def test_rate_multipliers_are_reset(self):
        self.assertTrue(all(self.gas.multiplier(i) == 1.0 for i in range(self.gas.n_reactions)))

    def test_chemistry_changes(self):
        labels = [r["change"] for r in self.res["chemistry"] + self.res["chemistry_failed"]]
        self.assertTrue(any(x.startswith("promote x10") for x in labels))
        self.assertTrue(any(x.startswith("remove: ") for x in labels))
        self.assertTrue(any(x.startswith("remove species") for x in labels))
        self.assertFalse(any(x.startswith("remove species H ") for x in labels))   # radical pool left out

    def test_recipe_lowers_the_first_target_without_a_large_trade_off(self):
        prev = self.res["base"]["ppm"]
        for st in self.res["recipe"]:
            self.assertLess(st["ppm"][0], prev[0])
            self.assertLess(st["ppm"][1], prev[1] * 1.1 + 1e-12)
            prev = st["ppm"]

    def test_contributions_add_up_to_the_outlet(self):
        spec = {"fuel": "CH4", "oxidizer": "O2:1, N2:3.76", "phi": 0.9, "p": 1.0, "t_in": 600.0, "tau": 0.01}
        res = LV.run(self.gas, spec)
        total = sum(v for _, _, v in LV.contributions(self.gas, res, "NO"))
        self.assertAlmostEqual(total, res["X"][self.gas.species_index("NO")] * 1e6, delta=1e-3 * total)

    def test_feed_and_contributions_add_up_when_the_target_is_fed(self):
        spec = {"fuel": "CH4", "oxidizer": "O2:1, N2:3.76", "phi": 0.9, "p": 1.0, "t_in": 600.0, "tau": 0.01,
                "additives": {"NO": 0.001}}
        res = LV.run(self.gas, spec)
        feed = LV.feed_ppm(self.gas, res, "NO")
        self.assertGreater(feed, 900.0)
        total = feed + sum(v for _, _, v in LV.contributions(self.gas, res, "NO"))
        self.assertAlmostEqual(total, res["X"][self.gas.species_index("NO")] * 1e6, delta=1e-3 * total)

    def test_reasons_net_out_the_no_no2_cycle(self):
        for r in self.res["best"]:
            for w in r["why"]["routes"]:
                self.assertTrue(w["route"].startswith("NO <-> "))


@unittest.skipUnless(HAVE_CANTERA, "Cantera is not installed")
class TestStagedReactor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gas = ct.Solution("gri30.yaml")
        cls.res = LV.levers("gri30.yaml", ["NO:down"], "CH4:0.5, NH3:0.5", phi=1.3, lean=0.7, max_rates=4,
                            steps=1, top=2, additives=["H2O", "H2"], gas=cls.gas)

    def test_lean_stage_settings_are_tried(self):
        labels = " ".join(r["change"] for r in self.res["operating"] + self.res["operating_failed"])
        for word in ("rich phi", "lean phi", "lean residence time", "added oxidizer temperature"):
            self.assertIn(word, labels)

    def test_contributions_of_both_stages_add_up_to_the_outlet(self):
        spec = {"fuel": "CH4:0.5, NH3:0.5", "oxidizer": "O2:1, N2:3.76", "phi": 1.3, "p": 1.0, "t_in": 600.0,
                "tau": 0.01, "lean": 0.7, "lean_tau": 0.01}
        res = LV.run(self.gas, spec)
        total = sum(v for _, _, v in LV.contributions(self.gas, res, "NO"))
        self.assertAlmostEqual(total, res["X"][self.gas.species_index("NO")] * 1e6, delta=1e-3 * total)
        self.assertEqual(len(res["temps"]), 2)
        # nitrogen in the added air is fed to the lean stage, so N2 closes only with both feeds
        n2 = LV.feed_ppm(self.gas, res, "N2") + sum(v for _, _, v in LV.contributions(self.gas, res, "N2"))
        self.assertAlmostEqual(n2, res["X"][self.gas.species_index("N2")] * 1e6, delta=1e-4 * n2)

    def test_a_lean_stage_change_leaves_the_rich_chemistry_unchanged(self):
        spec = {"fuel": "CH4:0.5, NH3:0.5", "oxidizer": "O2:1, N2:3.76", "phi": 1.3, "p": 1.0, "t_in": 600.0,
                "tau": 0.01, "lean": 0.7, "lean_tau": 0.01}
        base = LV.run(self.gas, spec)
        res = LV.run(self.gas, {**spec, "lean": 0.6})
        why = LV.reasons(self.gas, base, res, "NO")
        k = self.gas.species_index("NO")
        change = (res["X"][k] - base["X"][k]) * 1e6
        self.assertAlmostEqual(sum(why["net_ppm"].values()), change, delta=1e-3 * abs(change))
        self.assertLess(abs(why["net_ppm"]["rich"]), 1e-3 * base["X"][k] * 1e6)   # only the mixing changed it
        self.assertTrue(all(w["stage"] == "lean" for w in why["routes"]))


if __name__ == "__main__":
    unittest.main()
