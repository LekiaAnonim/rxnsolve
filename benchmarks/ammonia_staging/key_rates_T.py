"""Usage: python key_rates_T.py data/key_rates_T.json

Forward rate constants of the key N steps of key_rates.py in every mechanism, from 1000 to 2500 K at
1 atm (written direction; duplicates and reactions written the other way are added, the latter with
their reverse rate constant). Units cm3/mol/s."""
import json
import sys

import cantera as ct

import staged_batch as B

ct.suppress_thermo_warnings()
STEPS = [("NH H2O", "HNO H2"), ("NH O2", "NO OH"), ("NH O2", "HNO O"), ("NH NH2", "N2H2 H"),
         ("N NO", "N2 O"), ("NH NO", "N2O H"), ("NH NO", "N2 OH"), ("NH2 NO", "NNH OH"), ("NH2 NO", "N2 H2O"),
         ("NH OH", "HNO H"), ("N OH", "NO H"), ("H N2O", "N2 OH"), ("NH H", "N H2"), ("NH2 H", "NH H2")]
TEMPS = [1000.0 + 100.0 * i for i in range(16)]


def side(d):
    return sorted(s.upper() for s, n in d.items() for _ in range(int(n)) if s != "M")


out = {"T": TEMPS, "mechanisms": {}}
for r in B.selection():
    folder = r["folder"].split(";")[0].strip()
    gas, _ = B.load(B.mech_path(r)[0], folder)
    name = {s.upper(): s for s in gas.species_names}
    sides = [(side(gas.reaction(i).reactants), side(gas.reaction(i).products)) for i in range(gas.n_reactions)]
    row = {f"{a} -> {b}": [] for a, b in STEPS}
    for T in TEMPS:
        gas.TPX = T, ct.one_atm, f"{name['N2']}:0.7, {name['H2O']}:0.2, {name['O2']}:0.1"
        kf, kr = gas.forward_rate_constants, gas.reverse_rate_constants
        for a, b in STEPS:
            A, Bp = sorted(a.split()), sorted(b.split())
            k = sum(kf[i] for i, (R, P) in enumerate(sides) if R == A and P == Bp) + \
                sum(kr[i] for i, (R, P) in enumerate(sides) if R == Bp and P == A)
            row[f"{a} -> {b}"].append(float(k) * 1e3)
    out["mechanisms"][folder] = row
    print(folder, flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
