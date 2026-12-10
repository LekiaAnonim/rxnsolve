"""Atom histories of fuel N in the staged reactor, for every mechanism of staged_batch.py.

Usage: python atoms_batch.py data/atoms.json [--workers N]
Cases: overall phi 0.5, rich 50 ms, lean 10 ms, inlet 600 K; rich phi 1.15 at 1 atm and 1.10 at
20 atm (the best rich phi of most mechanisms in the scan). The N of the fuel and the N2 of the air are
followed in two chains; together they give the NO and NO2 of the reactor's mass balance.
"""
import json
import sys
import time
import traceback
from multiprocessing import Pool

import staged_batch as B

CASES = [(1.0, 1.15), (20.0, 1.10)]


def run_one(r):
    import cantera as ct
    from rxnsolve import pathways as PW
    ct.suppress_thermo_warnings()
    path, src = B.mech_path(r)
    out = {"row": r["row"], "folder": r["folder"].split(";")[0].strip(), "lab": r["lab_group"],
           "scope": r["scope"], "pick": r["pick"]}
    t0 = time.time()
    try:
        gas, _ = B.load(path, out["folder"])
    except BaseException as e:  # noqa: BLE001
        out["error"] = f"load: {e}"
        return out
    name = {s.upper(): s for s in gas.species_names}
    fuel, oxidizer = name["NH3"], f"{name['O2']}:1, {name['N2']}:3.76"
    structures, _, missing = PW.species_structures(gas)
    n_species = [s for s in gas.species_names if gas.n_atoms(s, "N")]
    out["n_species"] = gas.n_species
    out["n_species_with_N"] = len(n_species)
    out["N_species_without_structure"] = [s for s in n_species if s not in structures]
    solved = PW.solve_reactions(gas, structures, elements=["N"])
    n_rx = [i for i in range(gas.n_reactions)
            if any(gas.n_atoms(s, "N") for s in gas.reaction(i).reactants if s != "M")]
    out["N_reactions"] = len(n_rx)
    out["N_reactions_unmapped"] = sum(1 for i in n_rx if solved[i] is None)
    neg = set()
    for i in n_rx:
        rate = gas.reaction(i).rate
        try:
            if rate.pre_exponential_factor < 0:
                neg.add(gas.reaction(i).equation)
        except AttributeError:
            pass
    out["N_reactions_negative_A"] = sorted(neg)
    out["cases"] = []
    for p, phi in CASES:
        c = {"p": p, "phi": phi}
        try:
            res = PW.staged_reactor(gas, fuel, oxidizer, phi, B.PHI_LEAN, p, B.T_IN, B.TAU_RICH, B.TAU_LEAN)
            a = PW.atom_histories(gas, [(res["rich"], B.TAU_RICH), (res, B.TAU_LEAN)], solved, structures,
                                  "N", {fuel: 1.0}, top=12)
            single = PW.atom_histories(gas, [(res["rich"], B.TAU_RICH)], solved, structures, "N", {fuel: 1.0},
                                       top=12)
            # the same fuel chain with each term of a rate expression followed as its own reaction
            split = PW.atom_histories(gas, [(res["rich"], B.TAU_RICH), (res, B.TAU_LEAN)], solved, structures,
                                      "N", {fuel: 1.0}, top=1, merge_duplicates=False)
            c["to_NO_terms_separate"] = split["to_NO"]
            # the N2 of the air, primary air into the rich stage and secondary air into the lean stage
            n2 = name["N2"]
            x_rich = res["rich"]["x_in"]
            primary = 2 * x_rich[gas.species_index(n2)] / x_rich[gas.species_index(fuel)]
            gas.set_equivalence_ratio(B.PHI_LEAN, fuel, oxidizer)
            air_n = 2 * gas.X[gas.species_index(n2)] / gas.X[gas.species_index(fuel)]
            air = PW.atom_histories(gas, [(res["rich"], B.TAU_RICH), (res, B.TAU_LEAN)], solved, structures,
                                    "N", {n2: 1.0}, top=6, added={1: {n2: (air_n - primary) / primary}})
            c["air"] = {"N_per_fuel_N": air_n, "primary_N_per_fuel_N": primary,
                        "to_NO_per_fuel_N": air["to_NO"] * air_n, "oxidized_per_fuel_N": air["oxidized"] * air_n,
                        "oxidations": [dict(x, share=x["share"] * air_n) for x in air["oxidations"]]}
            # mass balance: all NO and NO2 per fuel N atom, air N included (the fuel chain follows fuel N only)
            fate = PW.element_fate(gas, res, "N", {fuel: 1.0}, min_share=0.0)
            c["NOx_share_mass_balance"] = sum(v for k, v in fate.items() if k.upper() in ("NO", "NO2"))
            c.update({"NO_ppm": float(res["X"][gas.species_index(name["NO"])] * 1e6),
                      "N2O_ppm": float(res["X"][gas.species_index(name["N2O"])] * 1e6),
                      "NO_rich_ppm": float(res["rich"]["X"][gas.species_index(name["NO"])] * 1e6),
                      "NH3_rich_ppm": float(res["rich"]["X"][gas.species_index(fuel)] * 1e6),
                      "atoms": a, "atoms_rich_only": single})
        except Exception as e:  # noqa: BLE001
            c["error"] = f"{type(e).__name__}: {e}"[:300]
        out["cases"].append(c)
    out["seconds"] = round(time.time() - t0, 1)
    return out


def main():
    out_file = sys.argv[1]
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 6
    picks = B.selection()
    results = []
    with Pool(workers, maxtasksperchild=1) as pool:
        for res in pool.imap_unordered(run_one, picks):
            results.append(res)
            tag = res.get("error") or f"{res['seconds']} s, N species without structure: " \
                f"{len(res['N_species_without_structure'])}, unmapped N reactions " \
                f"{res['N_reactions_unmapped']}/{res['N_reactions']}"
            print(f"  {res['folder']:24s} {tag}", flush=True)
            json.dump(results, open(out_file, "w"), indent=1, default=float)
    print("done", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise
