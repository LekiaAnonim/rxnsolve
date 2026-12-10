"""Barrier rules and forward prediction: python3 -m unittest discover -s tests -v"""

import math
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rxnsolve import barriers as B  # noqa: E402
from rxnsolve.chemkin import R_KCAL, parse_chemkin  # noqa: E402
from rxnsolve.mcd import solve_reaction  # noqa: E402
from rxnsolve.smiles import parse_smiles  # noqa: E402


def solve(r, p, max_total=4):
    return solve_reaction([parse_smiles(x) for x in r], [parse_smiles(x) for x in p], max_total=max_total)


THERMO = """THERMO
   300.000  1000.000  5000.000
H                 L 6/94H   1    0    0    0G   200.000  6000.000 1000.        1
 0.25000000E+01 0.00000000E+00 0.00000000E+00 0.00000000E+00 0.00000000E+00    2
 0.25473660E+05-0.44668285E+00 0.25000000E+01 0.00000000E+00 0.00000000E+00    3
 0.00000000E+00 0.00000000E+00 0.25473660E+05-0.44668285E+00                   4
O2                RUS 89O   2    0    0    0G   200.000  6000.000 1000.        1
 3.66096065E+00 6.56365811E-04-1.41149627E-07 2.05797935E-11-1.29913436E-15    2
-1.21597718E+03 3.41536279E+00 3.78245636E+00-2.99673416E-03 9.84730201E-06    3
-9.68129509E-09 3.24372837E-12-1.06394356E+03 3.65767573E+00                   4
OH                IU3/03O   1H   1    0    0G   200.000  6000.000 1000.        1
 2.83853033E+00 1.10741289E-03-2.94000209E-07 4.20698729E-11-2.42289890E-15    2
 3.69780808E+03 5.84494652E+00 3.99198424E+00-2.40106655E-03 4.61664033E-06    3
-3.87916306E-09 1.36319502E-12 3.36889836E+03-1.03998477E-01                   4
O                 L 1/90O   1    0    0    0G   200.000  6000.000 1000.        1
 2.54363697E+00-2.73162486E-05-4.19029520E-09 4.95481845E-12-4.79553694E-16    2
 2.92260120E+04 4.92229457E+00 3.16826710E+00-3.27931884E-03 6.64306396E-06    3
-6.12806624E-09 2.11265971E-12 2.91222592E+04 2.05193346E+00                   4
END
"""


class TestChemkinUnitsAndAux(unittest.TestCase):
    def parse(self, reactions, units=""):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "chem.inp")
        with open(p, "w") as fh:
            fh.write("ELEMENTS H O END\nSPECIES H O2 OH O END\n" + THERMO +
                     f"REACTIONS {units}\n" + reactions + "\nEND\n")
        return parse_chemkin(p)

    def test_units_on_reactions_line(self):
        m = self.parse("H+O2=O+OH 1.0E14 0.0 8000.0", "KELVINS MOLECULES")
        self.assertEqual(m.ea_unit, "KELVINS")
        self.assertEqual(m.a_unit, "MOLECULES")
        self.assertAlmostEqual(m.ea_kcal(1000.0), 1000.0 * R_KCAL)
        self.assertEqual(self.parse("H+O2=O+OH 1 0 1", "KJOULES/MOLE").ea_unit, "KJOULES/MOLE")
        self.assertEqual(self.parse("H+O2=O+OH 1 0 1").ea_unit, "CAL/MOLE")

    def test_plog_lines_are_kept_and_highest_pressure_used(self):
        m = self.parse("H+O2=O+OH 1.0 0.0 0.0\n  PLOG / 0.1 1.0E10 0.0 0.0 /\n"
                       "  PLOG / 10.0 2.0E12 0.0 0.0 /\n  PLOG / 10.0 3.0E12 0.0 0.0 /")
        r = m.reactions[0]
        self.assertEqual(len(r.aux["PLOG"]), 3)
        k, why = B.written_rate(r, m)
        self.assertEqual(why, "plog")
        self.assertAlmostEqual(k(1000.0), 5.0e12)

    def test_third_body_and_chebyshev_are_skipped(self):
        m = self.parse("H+O2+M=O+OH+M 1.0E14 0.0 0.0\nH+O2=O+OH 1.0 0.0 0.0\n  CHEB / 7 3 /")
        self.assertEqual(B.written_rate(m.reactions[0], m), (None, "third body"))
        self.assertEqual(B.written_rate(m.reactions[1], m), (None, "chebyshev"))

    def test_molecules_unit_converts_a(self):
        m = self.parse("H+O2=O+OH 1.0E-10 0.0 0.0", "MOLECULES")
        k, _ = B.written_rate(m.reactions[0], m)
        self.assertAlmostEqual(k(1000.0) / (1e-10 * B.AVOGADRO), 1.0)


class TestEffectiveArrhenius(unittest.TestCase):
    def test_ea_eff_includes_n_r_t(self):
        lk, ea = B.effective(lambda T: 1e8 * T ** 1.5 * math.exp(-5.0 / (R_KCAL * T)))
        self.assertAlmostEqual(ea, 5.0 + 1.5 * R_KCAL * 1000.0, places=2)
        self.assertAlmostEqual(lk, math.log10(1e8 * 1000 ** 1.5 * math.exp(-5.0 / (R_KCAL * 1000))))

    def test_negative_sum_is_rejected(self):
        self.assertIsNone(B.effective(lambda T: -1.0))


class TestCollectTurnsAround(unittest.TestCase):
    def test_endothermic_reaction_is_reversed_with_kc(self):
        d = tempfile.mkdtemp()
        with open(os.path.join(d, "chem.inp"), "w") as fh:
            fh.write("ELEMENTS H O END\nSPECIES H O2 OH O END\n" + THERMO +
                     "REACTIONS\nH+O2=O+OH 3.5E15 -0.4 16600.0\nEND\n")
        with open(os.path.join(d, "SMILES.txt"), "w") as fh:
            fh.write("H [H]\nO2 [O][O]\nOH [OH]\nO [O]\n")
        with open(os.path.join(d, "import.sh"), "w") as fh:
            fh.write("python importChemkin.py --reactions chem.inp --known SMILES.txt\n")
        res = B.collect_model(d, os.path.dirname(d))
        (rec,) = res["records"]
        self.assertLess(rec["dh298"], 0)                      # stored exothermic: O + OH -> H + O2
        self.assertEqual(sorted(rec["r"]), ["[OH]", "[O]"])
        lk_f, ea_f = B.effective(lambda T: 3.5e15 * T ** -0.4 * math.exp(-16.6 / (R_KCAL * T)))
        # dnu = 0: Ea(reverse) = Ea(forward) - dH_forward = Ea(forward) + dH_exo,
        # and k(reverse) = k(forward) / Kc_forward = k(forward) * Kc_exo
        self.assertAlmostEqual(rec["ea"], ea_f + rec["dhT"], places=1)
        self.assertAlmostEqual(rec["lk"], lk_f + B.log_kc_exo(rec), places=2)

    def test_species_with_another_models_thermo_is_dropped(self):
        def res(model, h_oh):
            return {"model": model, "records": [{"hs": [["O0|~m3", 59.6], ["O1|~m2", h_oh]]}]}
        # three models agree on OH; a fourth calls OH* (excited, 93 kcal/mol higher) [OH]
        out = B._thermo_outliers([res("a", 8.9), res("b", 9.0), res("c", 9.4), res("d", 102.0)])
        self.assertEqual(out, {("d", "O1|~m2", 102.0)})
        self.assertEqual(B._thermo_outliers([res("a", 8.9), res("d", 102.0)]), set())   # too few to judge


class TestCentre(unittest.TestCase):
    def test_ring_sizes(self):
        s = solve(["CCCC[O]"], ["[CH2]CCCO"])         # 1,5-H shift
        self.assertEqual(B.ts_ring_size(s.R, s.r_owner, s.formed), 6)
        s = solve(["CCO[O]"], ["C=C", "[O]O"], 5)        # concerted HO2 elimination
        self.assertEqual(B.ts_ring_size(s.R, s.r_owner, B.canonical_formed(s)), 5)
        s = solve(["CCC", "[OH]"], ["C[CH]C", "O"])     # bimolecular: no ring
        self.assertIsNone(B.ts_ring_size(s.R, s.r_owner, s.formed))

    def test_degeneracy(self):
        self.assertEqual(B.degeneracy(solve(["CCC", "[OH]"], ["[CH2]CC", "O"])), 6)
        self.assertEqual(B.degeneracy(solve(["CCC", "[OH]"], ["C[CH]C", "O"])), 2)
        self.assertEqual(B.degeneracy(solve(["[H]", "[O][O]"], ["[O]O"])), 2)

    def test_centre_does_not_depend_on_input_order(self):
        a = B.centre_signatures(solve(["C=CCC", "[O]O"], ["CCC(C)O[O]"]))
        b = B.centre_signatures(solve(["[O]O", "C=CCC"], ["CCC(C)O[O]"]))
        self.assertEqual(a, b)
        self.assertIn("O*(OH0)", a[1])      # the radical O of HO2 forms the C-O bond

    def test_bimolecular_map_joins_the_molecules(self):
        # insertion into C-H, not an H shift inside ethylene plus a C-C bond
        s = solve(["C=C", "singlet[CH2]"], ["C=CC"])
        f = B.canonical_formed(s)
        self.assertTrue(all(s.r_owner[a] != s.r_owner[b] for a, b in f))
        self.assertFalse(B.internal_rearrangement(2, B.ts_ring_size(s.R, s.r_owner, f)))
        # an isomer mismatch has no such map and stays flagged
        s = solve(["C[CH]CC", "[O][O]"], ["CCCCO[O]"])
        self.assertTrue(B.internal_rearrangement(2, B.ts_ring_size(s.R, s.r_owner, B.canonical_formed(s))))

    def test_species_spin(self):
        self.assertEqual(B.species_spin(parse_smiles("[CH]")), 2)     # RMG SMILES says quartet
        self.assertEqual(B.species_spin(parse_smiles("[O]")), 3)
        self.assertEqual(B.species_spin(parse_smiles("singlet[CH2]")), 1)
        self.assertEqual(B.species_spin(parse_smiles("C[CH2]")), 2)
        self.assertEqual(B.species_spin(parse_smiles("[O][O]")), 3)    # ground-state O2
        self.assertEqual(B.species_spin(parse_smiles("O=O")), 1)       # written closed-shell: singlet O2

    def test_active_centres(self):
        c2 = B.centre_signatures(solve(["CCC", "[OH]"], ["C[CH]C", "O"]))[1]
        self.assertEqual(B.active_centres(c2), 1)
        self.assertEqual(B.active_tags(c2), "O*")


class TestClassify(unittest.TestCase):
    def test_h_displacement_is_not_abstraction(self):
        self.assertEqual(solve(["CCC", "[OH]"], ["CCCO", "[H]"]).reaction_class,
                         "substitution (H displaced)")
        self.assertEqual(solve(["C", "[OH]"], ["[CH3]", "O"]).reaction_class, "H-abstraction")
        self.assertEqual(solve(["c1ccccc1", "[H]"], ["[c]1ccccc1", "[H][H]"]).reaction_class,
                         "H-abstraction")

    def test_displaced_group_is_not_transferred(self):
        self.assertEqual(solve(["CCCO", "[H]"], ["CCC", "[OH]"]).reaction_class,
                         "substitution (HO displaced)")
        self.assertEqual(solve(["C=CC", "[H]"], ["C=C", "[CH3]"]).reaction_class,
                         "substitution (CH3 displaced)")
        # the CH3 forms the new C-O bond: a transfer
        self.assertEqual(solve(["CO[O]", "[OH]"], ["CO", "[O][O]"]).reaction_class, "CH3-atom transfer")


def _rec(cls, dh, ea, c1="b:C-H f:H-O", c2="b:C-H f:H-O | C(CH3) H(CH0) O*(H1)", lk=None, n_r=2):
    lk = 12.0 - ea / (R_KCAL * B.T_REF * B.LN10) if lk is None else lk
    return {"key": f"{cls}{dh}{ea}{c2}", "r": ["X"] * n_r, "p": ["Y"], "cls": cls, "ring": None,
            "c1": c1, "c2": c2, "d": 2, "deg": 1, "dh298": dh, "ea": ea, "lk": lk}


class TestFit(unittest.TestCase):
    def test_recovers_evans_polanyi_line(self):
        recs = [_rec("H-abstraction", dh, 11.0 + 0.3 * dh) for dh in range(-30, 0)]
        rules = B.fit_rules(recs)
        g = rules["rules"][B.group_keys("H-abstraction", None, recs[0]["c1"], recs[0]["c2"])[0]]
        self.assertAlmostEqual(g["alpha"], 0.3, places=2)
        ea, lk, key = B.predict_exo(rules, "H-abstraction", None, recs[0]["c1"], recs[0]["c2"], 2, -10.0)
        self.assertAlmostEqual(ea, 8.0, places=1)
        self.assertAlmostEqual(lk, 12.0 - 8.0 / (R_KCAL * B.T_REF * B.LN10), places=1)

    def test_no_precedent_gives_no_rate(self):
        recs = [_rec("H-abstraction", dh, 11.0 + 0.3 * dh) for dh in range(-30, 0)]
        rules = B.fit_rules(recs)
        ea, lk, why = B.predict_exo(rules, "H-abstraction", None, "b:C-H f:H-N",
                                    "b:C-H f:H-N | C(CH3) H(CH0) N*(H2)", 2, -10.0)
        self.assertIsNone(lk)
        self.assertIn("no precedent", why)
        self.assertIsNone(B.predict_exo(rules, "H-abstraction", None, recs[0]["c1"],
                                        recs[0]["c2"], 3, -10.0)[1])

    def test_inconsistent_group_gives_no_rate(self):
        recs = [_rec("isomerization", -5.0, ea) for ea in (2.0, 40.0, 5.0, 45.0)]
        rules = B.fit_rules(recs)
        ea, lk, why = B.predict_exo(rules, "isomerization", None, recs[0]["c1"], recs[0]["c2"], 2, -5.0)
        self.assertIsNone(lk)
        self.assertIn("no consistent precedent", why)


class TestCorpusRate(unittest.TestCase):
    def test_both_directions_are_consistent(self):
        r, p = [parse_smiles("[O]"), parse_smiles("[OH]")], [parse_smiles("[H]"), parse_smiles("[O][O]")]
        rec = {"dhT": -16.0, "dsT": -5.0, "dnu": 0}
        table = {B.reaction_key(r, p): [13.0, 0.5, rec["dhT"], rec["dsT"], 0, 107, 0.1]}
        fwd = B.corpus_rate(table, r, p)
        rev = B.corpus_rate(table, p, r)
        self.assertEqual(fwd[:3], (13.0, 0.5, 107))
        self.assertAlmostEqual(fwd[0] - rev[0], B.log_kc_exo(rec))      # k_f / k_r = Kc
        self.assertAlmostEqual(rev[1] - fwd[1], 16.0)                     # Ea_r - Ea_f = -dU
        self.assertIsNone(B.corpus_rate(table, r, [parse_smiles("O")]))


class TestPredict(unittest.TestCase):
    """End to end with the shipped rules and thermochemistry."""

    @classmethod
    def setUpClass(cls):
        cls.rules = B.load_rules()
        if cls.rules is None:
            raise unittest.SkipTest("no data/barrier_rules.json")

    def test_library_thermo_follows_spin(self):
        from rxnsolve.predict import _set_spin, species_thermo
        h = {smi: species_thermo(_set_spin(parse_smiles(smi))) for smi in
             ("singlet[CH2]", "[CH2]", "O=O", "[O][O]")}
        if not all(v[2] == "lib" for v in h.values()):
            self.skipTest("no thermo library")
        self.assertGreater(h["singlet[CH2]"][0] - h["[CH2]"][0], 5)    # about 9 kcal/mol
        self.assertGreater(h["O=O"][0] - h["[O][O]"][0], 15)            # about 23 kcal/mol

    def test_no_group_additivity_for_a_carbene_centre(self):
        from rxnsolve.predict import _set_spin, electron_deficient, predict, species_thermo
        m = _set_spin(parse_smiles("singletC[C]CC"))
        self.assertTrue(electron_deficient(m))
        self.assertFalse(electron_deficient(_set_spin(parse_smiles("CC[CH]C"))))
        self.assertFalse(electron_deficient(_set_spin(parse_smiles("[O][O]"))))
        h, s, src = species_thermo(m)
        self.assertEqual(src, "none")
        self.assertTrue(math.isnan(h))
        # sec-butyl + O2 -> 2-butylidene + HO2 had a fake dH of -6 kcal/mol and a rate
        carb = [c for c in predict(["CC[CH]C", "[O][O]"], rules=self.rules) if "C[C]CC" in c.smiles]
        self.assertTrue(carb)
        self.assertTrue(all(c.log_k is None and "no thermochemistry" in c.notes[0] for c in carb))

    def test_propane_plus_oh(self):
        from rxnsolve.predict import predict
        chs = [c for c in predict(["CCC", "[OH]"], rules=self.rules) if c.log_k is not None]
        self.assertEqual({c.reaction_class for c in chs[:2]}, {"H-abstraction"})
        self.assertEqual({c.degeneracy for c in chs[:2]}, {6, 2})
        # every CH3 transfer in the corpus attacks a pi bond or a radical
        self.assertFalse([c for c in chs if c.reaction_class == "CH3-atom transfer"])

    def test_alkoxy_h_shifts_follow_ring_size(self):
        from rxnsolve.predict import predict
        shifts = {c.ring: c.log_k for c in predict(["CCCC[O]"], rules=self.rules)
                  if c.reaction_class == "intramolecular H-migration" and c.log_k is not None}
        self.assertGreater(shifts[6], shifts[5])
        if 3 in shifts:          # 1,2-shifts may have no consistent precedent
            self.assertGreater(shifts[5], shifts[3])

    def test_singlet_carbene_inserts_and_adds(self):
        from rxnsolve.predict import predict
        ins = [c for c in predict(["C", "singlet[CH2]"], rules=self.rules) if c.smiles == "CC"]
        self.assertEqual([c.reaction_class for c in ins], ["insertion"])
        smiles = {c.smiles for c in predict(["C=C", "singlet[CH2]"], rules=self.rules)}
        self.assertIn("C1CC1", smiles)        # addition across the pi bond
        self.assertIn("C=CC", smiles)         # insertion into C-H

    def test_charge_separated_products_need_precedent(self):
        from rxnsolve.predict import predict
        ro2 = [c.smiles for c in predict(["CCO[O]"], max_break=2, rules=self.rules)]
        self.assertFalse([x for x in ro2 if "[O+][O-]" in x])          # carbonyl oxides go
        hco = [c.smiles for c in predict(["[CH]=O", "[O][O]"], rules=self.rules)]
        self.assertTrue([x for x in hco if "[C-]#[O+]" in x])           # CO stays

    def test_exact_corpus_rate_is_used(self):
        from rxnsolve.predict import predict
        if B.load_corpus_table() is None:
            self.skipTest("no data/corpus_rates.json.gz")
        (ch,) = [c for c in predict(["[H]", "[O][O]"], rules=self.rules) if c.smiles in ("[OH] + [O]", "[O] + [OH]")]
        self.assertTrue(ch.source.startswith("corpus"))
        self.assertIsNotNone(ch.log_k)
        self.assertNotIn("singlet", ch.smiles)
        (nh2,) = [c for c in predict(["N", "[OH]"], rules=self.rules) if c.reaction_class == "H-abstraction"]
        self.assertTrue(nh2.source.startswith("corpus"))
        self.assertAlmostEqual(nh2.log_k, 12.29, delta=0.1)

    def test_channels_do_not_depend_on_earlier_calls(self):
        # CH4 + O makes [OH] with H before O; a cached Lewis structure of that layout once put
        # the radical of a later [OH] reactant on H, and CH4 + OH lost its H-abstraction channel
        from rxnsolve.mcd import lewis_set
        from rxnsolve.predict import predict
        predict(["C", "[O]"], rules=self.rules, corpus={})
        chs = [c for c in predict(["C", "[OH]"], rules=self.rules, corpus={}) if c.log_k is not None]
        self.assertIn("[CH3] + O", [c.smiles for c in chs])
        oh = parse_smiles("[OH]")
        o = [i for i, a in enumerate(oh.atoms) if a.element == "O"][0]
        self.assertEqual(lewis_set(oh)[0].radicals[o], 1)

    def test_o2_product_is_triplet(self):
        from rxnsolve.predict import predict
        diss = [c for c in predict(["CCO[O]"], rules=self.rules) if "O=O" in c.smiles or "[O][O]" in c.smiles]
        self.assertTrue(diss)
        self.assertEqual(diss[0].reaction_class, "radical recombination")


if __name__ == "__main__":
    unittest.main()
