"""pathways: bond edits without Cantera; the stirred-reactor analysis when Cantera is installed."""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from rxnsolve import pathways as PW  # noqa: E402
from rxnsolve.smiles import parse_smiles  # noqa: E402

try:
    import cantera  # noqa: F401
    HAVE_CANTERA = True
except ImportError:
    HAVE_CANTERA = False


def mols(*smiles):
    return [parse_smiles(s) for s in smiles]


class TestBonds(unittest.TestCase):
    def test_parse_composition(self):
        self.assertEqual(PW.parse_composition("NH3"), {"NH3": 1.0})
        self.assertEqual(PW.parse_composition("NH3:0.7, H2:0.3"), {"NH3": 0.7, "H2": 0.3})

    def test_n_plus_no_forms_nn_and_breaks_no(self):
        self.assertEqual(PW.bond_edits(mols("[N]", "[N]=O"), mols("N#N", "[O]")), {"N-N": 1, "N-O": -1})

    def test_nh2_plus_no_to_n2_and_water(self):
        e = PW.bond_edits(mols("[NH2]", "[N]=O"), mols("N#N", "O"))
        self.assertEqual(e, {"N-N": 1, "N-O": -1, "H-N": -2, "H-O": 2})

    def test_hno_formation_forms_no_bond(self):
        self.assertEqual(PW.bond_edits(mols("[NH]", "[OH]"), mols("N=O", "[H]")), {"N-O": 1, "H-O": -1})

    def test_bond_order_change_alone_is_not_counted(self):
        # NO + O -> NO2 forms one N-O connection; the existing N=O is not counted again
        self.assertEqual(PW.bond_edits(mols("[N]=O", "[O]"), mols("[O]N=O")), {"N-O": 1})

    def test_default_bonds(self):
        st = {"NO": parse_smiles("[N]=O"), "N2O": parse_smiles("[N-]=[N+]=O"), "NH3": parse_smiles("N")}
        self.assertEqual(PW.default_bonds(st, ["NO", "N2O"], ["N"]), ["N-N", "N-O"])
        # a target with no bond between heavy atoms is followed through its X-H bonds
        self.assertEqual(PW.default_bonds(st, ["NH3"], ["N"]), ["H-N", "N-N"])


class _Rx:
    def __init__(self, reactants, products):
        self.reactants, self.products = reactants, products


class _Gas:
    """The parts of a Cantera Solution that solve_reactions uses."""

    def __init__(self, reactions, structures):
        self.reactions, self.structures = reactions, structures
        self.n_reactions = len(reactions)

    def reaction(self, i):
        return self.reactions[i]

    def n_atoms(self, name, element):
        return self.structures[name].formula().get(element, 0)


class TestAtomHistory(unittest.TestCase):
    def test_first_bond_and_oxygen_flag(self):
        hno, nh2, n2o = parse_smiles("N=O"), parse_smiles("[NH2]"), parse_smiles("[N-]=[N+]=O")
        self.assertEqual(PW._update_history("", False, hno, 0), ("O", True))
        self.assertEqual(PW._update_history("", False, nh2, 0), ("", False))
        self.assertEqual(PW._update_history("", False, n2o, 0), ("N", False))      # terminal N
        self.assertEqual(PW._update_history("N", False, n2o, 1), ("N", True))      # central N
        self.assertEqual(PW._update_history("O", True, n2o, 0), ("O", True))       # history is kept

    def test_nh_plus_no_puts_each_nitrogen_in_its_place(self):
        st = {"NH": parse_smiles("[NH]"), "NO": parse_smiles("[N]=O"),
              "N2O": parse_smiles("[N-]=[N+]=O"), "H": parse_smiles("[H]")}
        gas = _Gas([_Rx({"NH": 1, "NO": 1}, {"N2O": 1, "H": 1}), _Rx({"NH": 1}, {"NH": 1})], st)
        solved = PW.solve_reactions(gas, st, elements=["N"])
        self.assertEqual(solved[0]["r"], ["NH", "NO"])
        n2o = st["N2O"]
        # the N of NH becomes the terminal N (bonded only to N); the N of NO keeps its O
        pk, pa = solved[0]["map"][(0, 0)]
        self.assertEqual((solved[0]["p"][pk], PW._heavy_neighbors(n2o, pa)), ("N2O", {"N"}))
        pk, pa = solved[0]["map"][(1, 0)]
        self.assertEqual((solved[0]["p"][pk], PW._heavy_neighbors(n2o, pa)), ("N2O", {"N", "O"}))

    def test_reactions_without_the_element_are_not_solved(self):
        st = {"H2": parse_smiles("[H][H]"), "H": parse_smiles("[H]")}
        gas = _Gas([_Rx({"H2": 1}, {"H": 2})], st)
        self.assertEqual(PW.solve_reactions(gas, st, elements=["N"]), [None])
        self.assertIsNotNone(PW.solve_reactions(gas, st)[0])


@unittest.skipUnless(HAVE_CANTERA, "Cantera is not installed")
class TestStirredReactor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = PW.analyze("gri30.yaml", ["NO"], "CH4:0.5, NH3:0.5", phis=(0.9,), pressures=(1.0,),
                             at=[(0.9, 1.0)], max_sens=10)

    def test_burns_and_tracks_fuel_nitrogen(self):
        (scan,) = self.res["scan"]
        self.assertTrue(scan["burning"])
        self.assertGreater(scan["T"], 1500)
        self.assertEqual(self.res["tracked"], ["N"])
        self.assertEqual(self.res["bonds"], ["N-N", "N-O"])

    def test_fuel_nitrogen_is_conserved(self):
        fate = self.res["details"][0]["fate"]["N"]
        self.assertAlmostEqual(sum(fate.values()), 1.0, delta=0.01)
        self.assertGreater(fate["N2"], 0.5)

    def test_budget_and_bond_flux(self):
        d = self.res["details"][0]
        made = d["budgets"]["NO"]["made"]
        self.assertTrue(made)
        self.assertLessEqual(sum(f for f, _ in made), 1.0 + 1e-9)
        self.assertTrue(d["bonds"]["N-O"]["formed"])
        self.assertTrue(d["bonds"]["N-N"]["formed"])

    def test_atom_histories_agree_with_the_mass_balance(self):
        d = self.res["details"][0]
        a, fate = d["atoms"]["N"], d["fate"]["N"]
        self.assertAlmostEqual(sum(a["fate"].values()), 1.0, places=6)
        for name in ("N2", "NO"):
            self.assertAlmostEqual(a["fate"][name], fate[name], delta=2e-3)
        self.assertLessEqual(a["to_NO"], a["oxidized"])
        self.assertAlmostEqual(a["survival"], a["to_NO"] / a["oxidized"])
        self.assertLessEqual(sum(x["share"] for x in a["decisions"]), 1.0 + 1e-9)
        self.assertEqual(a["stages"], ["reactor"])

    def test_sensitivity_runs_on_the_most_active_reactions(self):
        s = self.res["sensitivity"]
        self.assertEqual(s["n_reactions_tested"], 10)
        self.assertTrue(all(len(r[0]) == 1 and len(r[2]) == 1 for r in s["rates"]))
        self.assertTrue(s["thermo"])


@unittest.skipUnless(HAVE_CANTERA, "Cantera is not installed")
class TestStagedReactor(unittest.TestCase):
    FUEL, OX = "CH4:0.5, NH3:0.5", "O2:1, N2:3.76"

    @classmethod
    def setUpClass(cls):
        cls.res = PW.analyze("gri30.yaml", ["NO"], cls.FUEL, phis=(0.6, 1.3), lean=0.7,
                             at=[(1.3, 1.0)], max_sens=5)

    def test_secondary_air_gives_the_lean_phi(self):
        import cantera as ct
        gas = ct.Solution("gri30.yaml")
        m = PW.secondary_air(gas, self.FUEL, self.OX, 1.3, 0.65)
        gas.set_equivalence_ratio(1.3, self.FUEL, self.OX)
        y_rich = gas.Y.copy()
        gas.TPX = 300.0, ct.one_atm, self.OX
        gas.TPY = 300.0, ct.one_atm, (y_rich + m * gas.Y) / (1.0 + m)
        self.assertAlmostEqual(gas.equivalence_ratio(self.FUEL, self.OX), 0.65, places=6)

    def test_lean_phi_above_the_rich_phi_is_an_error_row(self):
        (bad,) = [s for s in self.res["scan"] if s["phi"] == 0.6]
        self.assertIn("must be below", bad["error"])

    def test_both_stages_burn_and_the_oxidizer_only_dilutes(self):
        d = self.res["details"][0]
        self.assertTrue(d["rich"]["burning"])
        self.assertTrue(d["burning"])
        self.assertLess(d["mixed"]["T"], d["rich"]["T"])
        # mixing changes no amounts: NO and NH3 are diluted by the same factor
        f_no = d["mixed"]["ppm"]["NO"] / d["rich"]["ppm"]["NO"]
        f_nh3 = d["mixed"]["fuel_ppm"]["NH3"] / d["rich"]["fuel_ppm"]["NH3"]
        self.assertLess(f_no, 1.0)
        self.assertAlmostEqual(f_no, f_nh3, places=6)

    def test_atom_histories_follow_both_stages(self):
        d = self.res["details"][0]
        a = d["atoms"]["N"]
        self.assertEqual(a["stages"], ["rich", "lean"])
        self.assertAlmostEqual(sum(a["fate"].values()), 1.0, places=6)
        for name in ("N2", "NO"):
            self.assertAlmostEqual(a["fate"][name], d["fate"]["N"][name], delta=2e-3)
        self.assertAlmostEqual(sum(a["decided_in"].values()), 1.0 - a["history"].get(
            "never bonded to a heavy atom", 0.0), places=6)

    def test_fuel_nitrogen_is_conserved_through_both_stages(self):
        d = self.res["details"][0]
        for st in (d["rich"], d):
            self.assertAlmostEqual(sum(st["fate"]["N"].values()), 1.0, delta=0.01)

    def test_sensitivity_gives_both_stage_temperatures(self):
        s = self.res["sensitivity"]
        self.assertEqual(s["n_reactions_tested"], 5)
        self.assertEqual(s["phi_lean"], 0.7)
        self.assertTrue(all(len(r[2]) == 2 for r in s["rates"] + s["thermo"]))


if __name__ == "__main__":
    unittest.main()
