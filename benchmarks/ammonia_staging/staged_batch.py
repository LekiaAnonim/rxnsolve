"""Staged (rich-then-lean) stirred-reactor scan over the ammonia mechanism collection.

Usage: python staged_batch.py data/staged_scan.json [--workers N]

One mechanism per lab group (carbon-free LATEST if the lab has one, else with-carbon LATEST),
plus the single-paper carbon-free models. A repaired file in cantera_yaml/ is used when it exists.
"""
import csv
import json
import os
import sys
import time
import traceback
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
ROOT = os.path.join(HERE, "..", "..", "..", "ammonia_mechanisms")
PHI_RICH = [1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.35, 1.4]
PHI_LEAN, TAU_RICH, TAU_LEAN, T_IN = 0.5, 0.05, 0.01, 600.0
PRESSURES = [1.0, 20.0]
MAX_SPECIES = 700


def selection():
    rows = list(csv.DictReader(open(os.path.join(ROOT, "mechanism_index.csv"))))
    have = [r for r in rows if r["main_mechanism_file"] and r["role"] == "new or updated model"]
    by_lab = {}
    for r in have:
        if r["latest_in_group"].startswith("LATEST"):
            by_lab.setdefault(r["lab_group"], []).append(r)
    picks = []
    for lab, rs in by_lab.items():
        cf = [r for r in rs if r["scope"].startswith("carbon-free")]
        picks.append(dict((cf or rs)[0], pick="lab latest"))
    for r in have:
        if r["latest_in_group"].startswith("only paper") and r["scope"].startswith("carbon-free"):
            picks.append(dict(r, pick="single-paper carbon-free"))
    return picks


STAGNI = os.path.join(ROOT, "downloads", "187_Stagni_2025_CRECK-GitHub", "chem_LMR-R.yaml")


def mech_path(r):
    if r["row"] == "187":
        return STAGNI, "CRECK GitHub"
    fixed = os.path.join(ROOT, "cantera_yaml", r["folder"].split(";")[0].strip() + ".yaml")
    if os.path.exists(fixed):
        return fixed, "cantera_yaml"
    return os.path.join(ROOT, "downloads", r["main_mechanism_file"]), "as published"


CACHE = os.path.join(HERE, "yaml_cache")   # CHEMKIN files converted by ck2yaml (not kept in git)


def _thermo_candidates(paper_dir, mech_file):
    out = []
    for dirpath, _, files in os.walk(paper_dir):
        for f in files:
            full = os.path.join(dirpath, f)
            if full == mech_file or os.path.getsize(full) > 30e6 or "tran" in f.lower():
                continue
            if f.lower().endswith((".pdf", ".docx", ".xlsx", ".zip", ".rar", ".7z", ".png", ".jpg", ".yaml", ".cti")):
                continue
            try:
                head = open(full, errors="ignore").read(200000)
            except OSError:
                continue
            if any(line.strip().upper().startswith("THERMO") for line in head.splitlines()):
                out.append(full)
    return sorted(out, key=lambda x: ("therm" not in os.path.basename(x).lower(), x))


def load(path, folder):
    """Cantera Solution; CHEMKIN is converted with ck2yaml, pairing a thermo file from the paper folder."""
    import cantera as ct
    from rxnsolve import pathways as PW
    if path.lower().endswith((".yaml", ".yml")):
        return ct.Solution(path), None
    os.makedirs(CACHE, exist_ok=True)
    cached = os.path.join(CACHE, folder + ".yaml")
    if os.path.exists(cached):
        return ct.Solution(cached), "cached"
    if path.lower().endswith(".cti"):
        from cantera import cti2yaml
        cti2yaml.convert(path, cached)
        return ct.Solution(cached), "cti2yaml"
    from cantera import ck2yaml
    errors = []
    for thermo in [None] + _thermo_candidates(os.path.join(ROOT, "downloads", folder), path):
        try:
            ck2yaml.Parser.convert_mech(path, thermo_file=thermo, out_name=cached, quiet=True, permissive=True)
            return ct.Solution(cached), thermo
        except BaseException as e:  # noqa: BLE001
            errors.append(f"{os.path.basename(thermo) if thermo else 'no thermo file'}: "
                          f"{str(e).strip().splitlines()[0][:120] if str(e).strip() else type(e).__name__}")
            if os.path.exists(cached):
                os.remove(cached)
    raise RuntimeError(" | ".join(errors))


def run_one(r):
    import cantera as ct
    from rxnsolve import pathways as PW
    ct.suppress_thermo_warnings()
    path, src = mech_path(r)
    out = {"row": r["row"], "folder": r["folder"].split(";")[0].strip(), "lab": r["lab_group"], "scope": r["scope"],
           "pick": r["pick"], "file": path, "source": src}
    t0 = time.time()
    try:
        gas, thermo = load(path, out["folder"])
    except BaseException as e:  # noqa: BLE001
        out["error"] = f"load: {str(e).strip()[:400] if str(e).strip() else type(e).__name__}"
        return out
    out.update({"n_species": gas.n_species, "n_reactions": gas.n_reactions, "thermo_file": thermo})
    name = {s.upper(): s for s in gas.species_names}
    need = {"NH3", "NO", "N2O", "O2", "N2"}
    if not need <= set(name):
        out["error"] = f"missing species {sorted(need - set(name))}"
        return out
    fuel, oxidizer = name["NH3"], f"{name['O2']}:1, {name['N2']}:3.76"
    if gas.n_species > MAX_SPECIES:
        out["error"] = f"{gas.n_species} species, above {MAX_SPECIES}"
        return out
    idx = {s: gas.species_index(name[s]) for s in ("NO", "N2O", "NH3", "NO2") if s in name}
    cases = []
    for p in PRESSURES:
        for phi in PHI_RICH:
            c = {"p": p, "phi": phi}
            try:
                res = PW.staged_reactor(gas, fuel, oxidizer, phi, PHI_LEAN, p, T_IN,
                                        TAU_RICH, TAU_LEAN)
                rich = res["rich"]
                c.update({"T1": rich["T"], "T2": res["T"], "burn1": bool(rich["burning"]),
                          "burn2": bool(res["burning"]),
                          "rich_ppm": {s: float(rich["X"][k] * 1e6) for s, k in idx.items()},
                          "out_ppm": {s: float(res["X"][k] * 1e6) for s, k in idx.items()},
                          "eq_ppm": {s: float(res["X_eq"][k] * 1e6) for s, k in idx.items()}})
            except Exception as e:  # noqa: BLE001
                c["error"] = str(e).strip().splitlines()[-1][:200] if str(e).strip() else type(e).__name__
            cases.append(c)
    out["cases"] = cases
    out["seconds"] = round(time.time() - t0, 1)
    return out


def main():
    out_file = sys.argv[1]
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 6
    picks = selection()
    print(f"{len(picks)} mechanisms", flush=True)
    results = []
    with Pool(workers, maxtasksperchild=1) as pool:
        for res in pool.imap_unordered(run_one, picks):
            results.append(res)
            tag = res.get("error") or f"{res['n_species']} sp, {res['seconds']} s"
            print(f"  {res['folder']:28s} {tag}", flush=True)
            json.dump(results, open(out_file, "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise
