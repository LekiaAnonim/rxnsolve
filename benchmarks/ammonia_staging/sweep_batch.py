"""The staged scan and the fuel-nitrogen chain at more pressures and at changed reactor settings.

Usage:
  python sweep_batch.py scan data/sweep_scan.json [--workers N]
  python sweep_batch.py atoms data/sweep_atoms.json [--workers N]

"scan" runs the rich-phi scan of staged_batch.py for every setting below. "atoms" reads
data/sweep_scan.json, takes for each setting the rich phi where most of the 29 core mechanisms give
the least NO, and follows the fuel nitrogen there with the chain of atoms_batch.py.

The settings are the base case (rich 50 ms, lean 10 ms, inlet 600 K, overall phi 0.5) at 1, 2, 5, 10,
20 and 40 atm, and at 1 and 20 atm the base case with one value changed: rich residence time 20 or
100 ms, lean residence time 5 or 20 ms, inlet temperature 300 or 800 K, overall phi 0.4 or 0.7.
"""
import json
import statistics
import sys
import time
import traceback
from multiprocessing import Pool

import staged_batch as B
from figure_colours import OUTLIERS

BASE = {"tau_rich": B.TAU_RICH, "tau_lean": B.TAU_LEAN, "T_in": B.T_IN, "phi_lean": B.PHI_LEAN}
CHANGES = [("tau_rich", 0.02), ("tau_rich", 0.10), ("tau_lean", 0.005), ("tau_lean", 0.02),
           ("T_in", 300.0), ("T_in", 800.0), ("phi_lean", 0.4), ("phi_lean", 0.7)]


def settings():
    out = [dict(BASE, name=f"base {p:g} atm", p=p, changed=None) for p in (1.0, 2.0, 5.0, 10.0, 20.0, 40.0)]
    for p in (1.0, 20.0):
        for k, v in CHANGES:
            out.append(dict(BASE, **{k: v}, name=f"{k} {v:g}, {p:g} atm", p=p, changed=k))
    return out


_GAS = {}


def _mechanism(r, structures=False):
    """Cantera Solution (and atom maps) of one mechanism, kept for the next task of this worker."""
    import cantera as ct
    from rxnsolve import pathways as PW
    ct.suppress_thermo_warnings()
    folder = r["folder"].split(";")[0].strip()
    if folder not in _GAS:
        _GAS.clear()
        gas, _ = B.load(B.mech_path(r)[0], folder)
        _GAS[folder] = {"gas": gas}
    m = _GAS[folder]
    if structures and "solved" not in m:
        m["structures"] = PW.species_structures(m["gas"])[0]
        m["solved"] = PW.solve_reactions(m["gas"], m["structures"], elements=["N"])
    return folder, m


def _names(gas):
    name = {s.upper(): s for s in gas.species_names}
    return name, name["NH3"], f"{name['O2']}:1, {name['N2']}:3.76"


def scan_one(task):
    r, s = task
    from rxnsolve import pathways as PW
    t0 = time.time()
    folder, m = _mechanism(r)
    gas = m["gas"]
    name, fuel, oxidizer = _names(gas)
    idx = {k: gas.species_index(name[k]) for k in ("NO", "N2O", "NH3", "NO2") if k in name}
    cases = []
    for phi in B.PHI_RICH:
        c = {"phi": phi}
        try:
            res = PW.staged_reactor(gas, fuel, oxidizer, phi, s["phi_lean"], s["p"], s["T_in"],
                                    s["tau_rich"], s["tau_lean"])
            c.update({"T1": float(res["rich"]["T"]), "T2": float(res["T"]),
                      "burn1": bool(res["rich"]["burning"]), "burn2": bool(res["burning"]),
                      "rich_ppm": {k: float(res["rich"]["X"][i] * 1e6) for k, i in idx.items()},
                      "out_ppm": {k: float(res["X"][i] * 1e6) for k, i in idx.items()}})
        except Exception as e:  # noqa: BLE001
            c["error"] = str(e).strip().splitlines()[-1][:200] if str(e).strip() else type(e).__name__
        cases.append(c)
    return {"folder": folder, "setting": s["name"], "cases": cases, "seconds": round(time.time() - t0, 1)}


def best_phi(scan):
    """Per setting, the rich phi where most core mechanisms give the least outlet NO."""
    out = {}
    for name in {x["setting"] for x in scan}:
        best = []
        for x in scan:
            if x["setting"] != name or x["folder"] in OUTLIERS:
                continue
            ok = [c for c in x["cases"] if "error" not in c and c["burn1"] and c["burn2"]]
            best.append(min(ok, key=lambda c: c["out_ppm"]["NO"])["phi"])
        out[name] = statistics.mode(best)
    return out


def atoms_one(task):
    r, s, phi = task
    from rxnsolve import pathways as PW
    t0 = time.time()
    folder, m = _mechanism(r, structures=True)
    gas = m["gas"]
    name, fuel, oxidizer = _names(gas)
    out = {"folder": folder, "setting": s["name"], "phi": phi}
    try:
        res = PW.staged_reactor(gas, fuel, oxidizer, phi, s["phi_lean"], s["p"], s["T_in"],
                                s["tau_rich"], s["tau_lean"])
        a = PW.atom_histories(gas, [(res["rich"], s["tau_rich"]), (res, s["tau_lean"])], m["solved"],
                              m["structures"], "N", {fuel: 1.0}, top=12)
        fate = PW.element_fate(gas, res, "N", {fuel: 1.0}, min_share=0.0)
        out.update({"burning": bool(res["rich"]["burning"] and res["burning"]),
                    "NO_ppm": float(res["X"][gas.species_index(name["NO"])] * 1e6),
                    "NOx_share_mass_balance": sum(v for k, v in fate.items() if k.upper() in ("NO", "NO2")),
                    **{k: a[k] for k in ("oxidized", "to_NO", "to_N2", "survival", "reburned_share_of_N2",
                                         "oxidations", "pair_bonds", "oxidized_then_paired",
                                         "paired_since_inlet", "untracked_steps", "n_states")}})
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"[:300]
    out["seconds"] = round(time.time() - t0, 1)
    return out


def main():
    what, out_file = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 8
    picks = B.selection()
    if what == "scan":
        tasks = [(r, s) for r in picks for s in settings()]
        fn = scan_one
    else:
        phis = best_phi(json.load(open(out_file.replace("sweep_atoms", "sweep_scan"))))
        tasks = [(r, s, phis[s["name"]]) for r in picks for s in settings()]
        fn = atoms_one
    print(f"{len(tasks)} tasks", flush=True)
    results, t0 = [], time.time()
    with Pool(workers) as pool:
        for res in pool.imap_unordered(fn, tasks):
            results.append(res)
            if len(results) % 50 == 0 or len(results) == len(tasks):
                print(f"  {len(results)}/{len(tasks)} after {time.time() - t0:.0f} s", flush=True)
                json.dump(results, open(out_file, "w"), indent=1, default=float)
    bad = [(x["folder"], x["setting"]) for x in results
           if "error" in x or any("error" in c for c in x.get("cases", []))]
    print(f"done, {len(bad)} tasks with an error: {bad[:10]}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise
