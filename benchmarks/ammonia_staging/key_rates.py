"""Usage: python key_rates.py data/key_rates.json

Forward rate constants of key N steps (written direction) in every mechanism, at 2000 K and 1 atm."""
import json, sys
import staged_batch as B
import cantera as ct
ct.suppress_thermo_warnings()
STEPS = [("NH H2O", "HNO H2"), ("NH O2", "NO OH"), ("NH O2", "HNO O"), ("NH NH2", "N2H2 H"),
         ("N NO", "N2 O"), ("NH NO", "N2O H"), ("NH NO", "N2 OH"), ("NH2 NO", "NNH OH"), ("NH2 NO", "N2 H2O"),
         ("NH OH", "HNO H"), ("N OH", "NO H"), ("H N2O", "N2 OH"), ("NH H", "N H2"), ("NH2 H", "NH H2")]
out = {}
for r in B.selection():
    folder = r["folder"].split(";")[0].strip()
    gas, _ = B.load(B.mech_path(r)[0], folder)
    name = {s.upper(): s for s in gas.species_names}
    gas.TPX = 2000.0, ct.one_atm, f"{name['N2']}:0.7, {name['H2O']}:0.2, {name['O2']}:0.1"
    kf, kr = gas.forward_rate_constants, gas.reverse_rate_constants
    row = {}
    for a, b in STEPS:
        A, Bp = sorted(a.split()), sorted(b.split())
        k = 0.0
        for i in range(gas.n_reactions):
            rx = gas.reaction(i)
            R = sorted(s.upper() for s, n in rx.reactants.items() for _ in range(int(n)) if s != "M")
            P = sorted(s.upper() for s, n in rx.products.items() for _ in range(int(n)) if s != "M")
            if R == A and P == Bp:
                k += kf[i]
            elif R == Bp and P == A:
                k += kr[i]
        row[f"{a} -> {b}"] = k * 1e3   # cm3/mol/s
    out[folder] = row
json.dump(out, open(sys.argv[1], "w"), indent=1)
