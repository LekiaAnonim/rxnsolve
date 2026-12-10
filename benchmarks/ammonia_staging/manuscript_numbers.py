"""Every number that the manuscript quotes, computed from the data files.

Usage: python manuscript_numbers.py data/manuscript_numbers.json
Reads data/staged_scan.json, data/atoms.json, data/key_rates.json, data/sweep_atoms.json and
data/repair_check.json, and the mechanism index for author names. Also writes
manuscript/table_mechanisms.tex and manuscript/table_spearman.tex. "Core" means the 29 mechanisms that
are not drawn separately in the figures (figure_colours.OUTLIERS).
"""
import json
import math
import pathlib
import statistics
import sys

from scipy.stats import spearmanr

from figure_colours import OUTLIERS
from naming import RADICALS, canon, mechanism_labels, oxidizing_radical, pairing_radical

HERE = pathlib.Path(__file__).parent
SCAN = json.load(open(HERE / "data" / "staged_scan.json"))
ATOMS = json.load(open(HERE / "data" / "atoms.json"))
RATES = json.load(open(HERE / "data" / "key_rates.json"))
SWEEP = json.load(open(HERE / "data" / "sweep_atoms.json"))
PRESSURES = (1.0, 20.0)


def rng(xs):
    return {"min": min(xs), "median": statistics.median(xs), "max": max(xs), "n": len(xs)}


def best(r, p):
    cs = [c for c in r["cases"] if c["p"] == p and c["burn1"] and c["burn2"]]
    return min(cs, key=lambda c: c["out_ppm"]["NO"])


def at_phi(r, p, phi):
    return next(c for c in r["cases"] if c["p"] == p and abs(c["phi"] - phi) < 1e-9)


def main():
    out = {"n_mechanisms": len(SCAN), "n_core": sum(1 for r in SCAN if r["folder"] not in OUTLIERS)}
    out["burning_all"] = all(c["burn1"] and c["burn2"] for r in SCAN for c in r["cases"])
    core = [r for r in SCAN if r["folder"] not in OUTLIERS]
    out["picks"] = {"lab latest": sum(r["pick"] == "lab latest" for r in SCAN),
                    "single paper": sum(r["pick"] != "lab latest" for r in SCAN),
                    "carbon-free": sum(r["scope"].startswith("carbon-free") for r in SCAN)}
    out["species"] = rng([r["n_species"] for r in SCAN])
    out["reactions"] = rng([r["n_reactions"] for r in SCAN])

    # staged scan
    scan = {}
    for p in PRESSURES:
        phis = [best(r, p)["phi"] for r in core]
        mode = statistics.mode(phis)
        at_mode = [at_phi(r, p, mode) for r in core]
        own = [best(r, p) for r in core]
        scan[str(p)] = {
            "best_phi_mode": mode, "best_phi_mode_count": phis.count(mode), "best_phi": rng(phis),
            "NO_at_mode": rng([c["out_ppm"]["NO"] for c in at_mode]),
            "N2O_at_mode": rng([c["out_ppm"]["N2O"] for c in at_mode]),
            "NH3_rich_at_mode": rng([c["rich_ppm"]["NH3"] for c in at_mode]),
            "NO_rich_at_mode": rng([c["rich_ppm"]["NO"] for c in at_mode]),
            "T_rich_at_mode": rng([c["T1"] for c in at_mode]), "T_lean_at_mode": rng([c["T2"] for c in at_mode]),
            "NO_eq_at_mode": rng([c["eq_ppm"]["NO"] for c in at_mode]),
            "NO_own_best": rng([c["out_ppm"]["NO"] for c in own]),
            "NO_phi_1.0": rng([at_phi(r, p, 1.0)["out_ppm"]["NO"] for r in core]),
            "NO_phi_1.4": rng([at_phi(r, p, 1.4)["out_ppm"]["NO"] for r in core]),
        }
        for f in OUTLIERS:
            r = next(x for x in SCAN if x["folder"] == f)
            b = best(r, p)
            scan[str(p)][f] = {"best_phi": b["phi"], "NO": b["out_ppm"]["NO"], "N2O": b["out_ppm"]["N2O"]}
    out["scan"] = scan

    # atom histories
    atoms = {}
    for p in PRESSURES:
        rows = []
        for r in ATOMS:
            c = next(c for c in r["cases"] if c["p"] == p)
            rows.append((r["folder"], c))
        crow = [(f, c) for f, c in rows if f not in OUTLIERS]
        a = [c["atoms"] for _, c in crow]
        lf = [math.log(x["oxidized"]) for x in a]
        ls = [math.log(x["survival"]) for x in a]
        ly = [math.log(x["to_NO"]) for x in a]
        mf, ms = statistics.mean(lf), statistics.mean(ls)
        cov = sum((u - mf) * (v - ms) for u, v in zip(lf, ls)) / len(lf)
        vy, vf, vs = statistics.pvariance(ly), statistics.pvariance(lf), statistics.pvariance(ls)
        rich_ox = [sum(v for k, v in x["decided_in"].items() if k == "rich, to O") / x["oxidized"] for x in a]
        air = [c["air"]["to_NO_per_fuel_N"] / c["NOx_share_mass_balance"] for _, c in crow]
        # radicals: share of fuel N oxidized by each, and oxidized N paired by each per N leaving as NO
        ox_by, red_by = {k: [] for k in RADICALS + ("other",)}, {k: [] for k in RADICALS + ("other",)}
        for x in a:
            o = dict.fromkeys(ox_by, 0.0)
            for d in x["oxidations"]:
                o[oxidizing_radical(d["reaction"])] += d["share"]
            o["other"] += x["oxidized"] - sum(o.values())
            q = dict.fromkeys(red_by, 0.0)
            for d in x["pair_bonds"]:
                if d["oxidized"]:
                    q[pairing_radical(d["reaction"])] += d["share"]
            q["other"] += x["oxidized_then_paired"] - sum(q.values())
            for k in ox_by:
                ox_by[k].append(o[k])
                red_by[k].append(q[k] / x["to_NO"])
        total = [sum(red_by[k][m] for k in red_by) for m in range(len(a))]
        mt = statistics.mean(total)
        vt = statistics.pvariance(total)
        cov_share = {k: sum((v - statistics.mean(red_by[k])) * (t - mt) for v, t in zip(red_by[k], total))
                     / len(total) / vt for k in red_by}
        rich_only = [c["atoms_rich_only"] for _, c in crow]
        lean_added = [c["atoms"]["to_NO"] - c["atoms_rich_only"]["to_NO"] for _, c in crow]
        # first N-O bonds by reaction (share of the oxidized fuel N), median over mechanisms
        by_rx = {}
        for x in a:
            seen = {}
            for d in x["decisions"]:
                if d["partner"] != "O":
                    continue
                k = canon(d["reaction"])
                seen[k] = seen.get(k, 0.0) + d["share"] / x["oxidized"]
            for k, v in seen.items():
                by_rx.setdefault(k, []).append(v)
        first_no = sorted(((" = ".join(" + ".join(s) for s in sorted(k)), statistics.median(v + [0.0] * (len(a) - len(v))),
                            len(v)) for k, v in by_rx.items()), key=lambda t: -t[1])[:6]
        by_n = {}
        for x in a:
            seen = {}
            for d in x["decisions"]:
                if d["partner"] != "N":
                    continue
                k = canon(d["reaction"])
                seen[k] = seen.get(k, 0.0) + d["share"]
            for k, v in seen.items():
                by_n.setdefault(k, []).append(v)
        first_nn = sorted(((" = ".join(" + ".join(s) for s in sorted(k)), statistics.median(v + [0.0] * (len(a) - len(v))),
                            len(v)) for k, v in by_n.items()), key=lambda t: -t[1])[:6]
        atoms[str(p)] = {
            "oxidized": rng([x["oxidized"] for x in a]), "survival": rng([x["survival"] for x in a]),
            "to_NO": rng([x["to_NO"] for x in a]),
            "sd_ratio_survival_over_oxidized": statistics.pstdev(ls) / statistics.pstdev(lf),
            "var_ln_yield": vy, "var_share_oxidized": vf / vy, "var_share_survival": vs / vy,
            "var_share_covariance": 2 * cov / vy,
            "reburned_share_of_N2": rng([x["reburned_share_of_N2"] for x in a]),
            "rich_share_of_oxidation": rng(rich_ox),
            "first_bond_N": rng([x["history"].get("first bonded to N", 0.0) for x in a]),
            "untracked_steps": rng([x["untracked_steps"] for x in a]),
            "untracked_zero": sum(1 for x in a if x["untracked_steps"] < 1e-9),
            "air_share_of_NOx": rng(air),
            "oxidized_by_radical": {k: rng(v) for k, v in ox_by.items()},
            "oxidized_by_radical_share_of_oxidized": {k: rng([u / x["oxidized"] for u, x in zip(v, a)])
                                                     for k, v in ox_by.items()},
            "reduced_per_NO": rng(total),
            "reduced_per_NO_by_radical": {k: rng(v) for k, v in red_by.items()},
            "reduced_per_NO_spread_share": cov_share,
            "reduced_per_NO_spearman_with_yield": float(spearmanr(total, [x["to_NO"] for x in a])[0]),
            "reduced_share_of_oxidized": rng([x["oxidized_then_paired"] / x["oxidized"] for x in a]),
            "rich_only_to_NO": rng([x["to_NO"] for x in rich_only]),
            "rich_only_survival": rng([x["survival"] for x in rich_only]),
            "lean_added_to_NO": rng(lean_added),
            "lean_share_of_NO": rng([d / c["atoms"]["to_NO"] for d, (_, c) in zip(lean_added, crow)]),
            "first_NO_bond_by_reaction_median_share": first_no,
            "first_NN_bond_by_reaction_median_share_of_fuel_N": first_nn,
            "untracked_max_mechanism": max(((x["untracked_steps"], f) for (f, _), x in zip(crow, a)))[1],
            "n_states_all": rng([c["atoms"]["n_states"] for _, c in rows]),
            "oxidized_max_over_min": max(x["oxidized"] for x in a) / min(x["oxidized"] for x in a),
            "survival_max_over_min": max(x["survival"] for x in a) / min(x["survival"] for x in a),
        }
        for f in OUTLIERS:
            c = next(c for g, c in rows if g == f)
            atoms[str(p)][f] = {"oxidized": c["atoms"]["oxidized"], "survival": c["atoms"]["survival"],
                                "to_NO": c["atoms"]["to_NO"],
                                "air_share_of_NOx": c["air"]["to_NO_per_fuel_N"] / c["NOx_share_mass_balance"],
                                "reduced_per_NO": c["atoms"]["oxidized_then_paired"] / c["atoms"]["to_NO"],
                                "air_oxidations": c["air"]["oxidations"]}
    out["atoms"] = atoms

    # the fuel and air chains against the reactor's mass balance, and the rate terms with negative A
    cl, moved = [], {}
    for r in ATOMS:
        for c in r["cases"]:
            mb = c["NOx_share_mass_balance"]
            cl.append(abs((c["atoms"]["to_NO"] + c["air"]["to_NO_per_fuel_N"]) / mb - 1))
            sep = c["to_NO_terms_separate"] / c["atoms"]["to_NO"]
            if abs(sep - 1) > 1e-3:
                moved.setdefault(r["folder"], {})[str(c["p"])] = 1 - sep
    out["closure_max_relative_error"] = max(cl)
    out["negative_A"] = {
        "mechanisms_with_N_steps": sorted(r["folder"] for r in ATOMS if r["N_reactions_negative_A"]),
        "steps": {r["folder"]: r["N_reactions_negative_A"] for r in ATOMS if r["N_reactions_negative_A"]},
        "fuel_NO_lost_when_terms_separate": moved,
        "n_mechanisms_affected": len(moved),
        "n_core_affected": sum(1 for f in moved if f not in OUTLIERS),
        "core_loss_range": {p: rng([v[p] for f, v in moved.items() if f not in OUTLIERS]) for p in ("1.0", "20.0")},
    }

    # rank correlations across the core mechanisms
    corr = {}
    for p in PRESSURES:
        rows = {r["folder"]: next(c for c in r["cases"] if c["p"] == p)["atoms"] for r in ATOMS
                if r["folder"] not in OUTLIERS}
        res = []
        for step in next(iter(RATES.values())):
            fs = [f for f in rows if RATES.get(f, {}).get(step, 0.0) > 0]
            if len(fs) < 20:
                continue
            k = [RATES[f][step] for f in fs]
            med = statistics.median(k)
            near = sum(1 for v in k if 1 / 1.1 <= v / med <= 1.1)        # within 10% of the core median
            distinct = len({float(f"{v:.4g}") for v in k})              # different values, to 4 figures
            for target in ("survival", "oxidized"):
                rho, pv = spearmanr(k, [rows[f][target] for f in fs])
                res.append({"step": step, "target": target, "rho": float(rho), "p": float(pv), "n": len(fs),
                            "near_median": near, "distinct_values": distinct})
        corr[str(p)] = sorted(res, key=lambda d: d["p"])
    # Holm step-down correction over every pair of the Spearman table (both targets, both pressures)
    pairs = sorted((d for v in corr.values() for d in v), key=lambda d: d["p"])
    run = 0.0
    for rank, d in enumerate(pairs):
        run = max(run, min(1.0, (len(pairs) - rank) * d["p"]))
        d["p_holm"] = run
    sig = [dict(d, p_atm=float(p)) for p, v in corr.items() for d in v if d["p"] < 0.05]
    out["spearman"] = corr
    out["spearman_summary"] = {
        "n_pairs": len(pairs), "n_below_005": len(sig),
        "n_below_005_holm": sum(1 for d in pairs if d["p_holm"] < 0.05),
        "below_005_holm": sorted(([d["step"], d["target"], float(p), d["p"], d["p_holm"]] for p, v in corr.items()
                                  for d in v if d["p_holm"] < 0.05), key=lambda t: t[3]),
        "near_median_two_thirds": sorted([d["step"], d["target"], d["p_atm"], d["near_median"], d["n"]] for d in sig
                                         if d["near_median"] >= 2 * d["n"] / 3),
        "distinct_values": rng([d["distinct_values"] for d in corr["1.0"]]),
    }

    # the pressure and robustness sweeps (data/sweep_atoms.json): the share of Var(ln y) that each factor carries
    sweep = {}
    for x in SWEEP:
        sweep.setdefault(x["setting"], []).append(x)
    shares = {}
    for name, xs in sweep.items():
        xs = [x for x in xs if x["folder"] not in OUTLIERS]
        assert len(xs) == out["n_core"] and all(x["burning"] for x in xs), name
        lf, ls, ly = ([math.log(x[k]) for x in xs] for k in ("oxidized", "survival", "to_NO"))
        vy = statistics.pvariance(ly)
        shares[name] = {"phi": xs[0]["phi"], "share_s": statistics.pvariance(ls) / vy,
                        "share_f": statistics.pvariance(lf) / vy,
                        "sd_ratio": statistics.pstdev(ls) / statistics.pstdev(lf),
                        "air_max": max(1 - x["to_NO"] / x["NOx_share_mass_balance"] for x in xs),
                        "survival": rng([x["survival"] for x in xs]), "oxidized": rng([x["oxidized"] for x in xs])}
    base = {n: v for n, v in shares.items() if n.startswith("base ")}
    out["sweep"] = {
        "n_settings": len(shares), "settings": shares,
        "share_s": rng([v["share_s"] for v in shares.values()]),
        "share_f": rng([v["share_f"] for v in shares.values()]),
        "sd_ratio": rng([v["sd_ratio"] for v in shares.values()]),
        "air_max_all": max(v["air_max"] for v in shares.values()),
        "air_max_base": max(v["air_max"] for v in base.values()),
        "pressures": sorted(float(n.split()[1]) for n in base),
    }

    # the three outliers: rate constants against the core median (2000 K, 1 atm)
    ratio = {}
    for f in OUTLIERS:
        ratio[f] = {}
        for step, k in RATES[f].items():
            ks = [RATES[g][step] for g in RATES if g not in OUTLIERS and RATES[g].get(step, 0) > 0]
            ratio[f][step] = (k / statistics.median(ks)) if ks and k > 0 else 0.0
    out["outlier_rate_ratio_to_core_median"] = ratio

    # Li 2026: the share of fuel N that NH + H2O -> HNO + H2 oxidizes
    li = next(r for r in ATOMS if r["folder"] == "193_Li_2026")
    key = canon("NH + H2O = HNO + H2")
    out["li_nh_h2o"] = {}
    for c in li["cases"]:
        a = c["atoms"]
        sh = sum(d["share"] for d in a["oxidations"] if canon(d["reaction"]) == key)
        out["li_nh_h2o"][str(c["p"])] = {"share_of_fuel_N": sh, "share_of_oxidized": sh / a["oxidized"]}
    # the repaired mechanism files (data/repair_check.json, written by repair_check.py)
    rep = json.load(open(HERE / "data" / "repair_check.json"))
    labels = mechanism_labels([r["folder"] for r in SCAN])
    removed = {}
    for r in rep:
        for m in r["published_expressions_not_in_repaired"]:
            removed.setdefault((r["folder"], m["equation"]), []).append(m)
    out["repairs"] = {
        "n_repaired": len(rep), "repaired": [labels[r["folder"]] for r in rep],
        "species_same_all": all(r["species_same"] for r in rep),
        "numbers_not_published": sum(len(r["reactions_with_numbers_not_published"])
                                     + len(r["species_with_thermo_not_published"]) for r in rep),
        "removed_reactions": [{"mechanism": labels[f], "folder": f, "equation": eq,
                               "expressions": [m["expression"] for m in ms],
                               "contains_N": any(m["contains_N"] for m in ms)} for (f, eq), ms in removed.items()],
        "photon_reactions": {labels[r["folder"]]: r["photon_reactions"] for r in rep if r["photon_reactions"]},
        "author_github": [labels[r["folder"]] for r in SCAN if r["source"] == "CRECK GitHub"],
    }
    json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
    write_tables(corr)


STEP_TEX = {"NH H2O -> HNO H2": r"NH + H$_2$O $\rightarrow$ HNO + H$_2$", "NH O2 -> NO OH": r"NH + O$_2$ $\rightarrow$ NO + OH",
            "NH O2 -> HNO O": r"NH + O$_2$ $\rightarrow$ HNO + O", "NH NH2 -> N2H2 H": r"NH + NH$_2$ $\rightarrow$ N$_2$H$_2$ + H",
            "N NO -> N2 O": r"N + NO $\rightarrow$ N$_2$ + O", "NH NO -> N2O H": r"NH + NO $\rightarrow$ N$_2$O + H",
            "NH NO -> N2 OH": r"NH + NO $\rightarrow$ N$_2$ + OH", "NH2 NO -> NNH OH": r"NH$_2$ + NO $\rightarrow$ NNH + OH",
            "NH2 NO -> N2 H2O": r"NH$_2$ + NO $\rightarrow$ N$_2$ + H$_2$O", "NH OH -> HNO H": r"NH + OH $\rightarrow$ HNO + H",
            "N OH -> NO H": r"N + OH $\rightarrow$ NO + H", "H N2O -> N2 OH": r"H + N$_2$O $\rightarrow$ N$_2$ + OH",
            "NH H -> N H2": r"NH + H $\rightarrow$ N + H$_2$", "NH2 H -> NH H2": r"NH$_2$ + H $\rightarrow$ NH + H$_2$"}


def write_tables(corr):
    import csv
    index = {r["folder"].split(";")[0].strip(): r for r in
             csv.DictReader(open(HERE / ".." / ".." / ".." / "ammonia_mechanisms" / "mechanism_index.csv"))}
    labels = mechanism_labels([r["folder"] for r in SCAN])
    atoms = {r["folder"]: r for r in ATOMS}
    lines = [r"% Written by manuscript_numbers.py from data/staged_scan.json and data/atoms.json. Do not edit by hand.",
             r"\begin{tabular}{@{}llrrrrrrrrrr@{}}", r"\toprule",
             r" & & & & \multicolumn{4}{c}{1 atm} & \multicolumn{4}{c}{20 atm} \\",
             r"\cmidrule(lr){5-8}\cmidrule(l){9-12}",
             r"Mechanism & Scope & Sp. & Reac. & best $\phi_1$ & NO & $f_\mathrm{ox}$ & $s$ & best $\phi_1$ & NO & $f_\mathrm{ox}$ & $s$ \\",
             r" & & & & & ppm & \% & \% & & ppm & \% & \% \\", r"\midrule"]
    def row(r):
        f = r["folder"]
        name = labels[f]
        cells = [rf"{name}~\cite{{m{f}}}" + (r"$^\dagger$" if f in OUTLIERS else ""),
                 "H/N/O" if r["scope"].startswith("carbon-free") else "C/H/N/O", f"{r['n_species']:,}", f"{r['n_reactions']:,}"]
        for p in PRESSURES:
            b = best(r, p)
            a = next(c for c in atoms[f]["cases"] if c["p"] == p)["atoms"]
            cells += [f"{b['phi']:.2f}", f"{b['out_ppm']['NO']:,.0f}", f"{100 * a['oxidized']:.1f}",
                      f"{100 * a['survival']:.2f}"]
        return " & ".join(cells) + r" \\"
    for r in sorted(SCAN, key=lambda r: (labels[r["folder"]].lower(), r["folder"])):
        lines.append(row(r))
    lines += [r"\bottomrule", r"\end{tabular}"]
    (HERE / "manuscript").mkdir(exist_ok=True)
    (HERE / "manuscript" / "table_mechanisms.tex").write_text("\n".join(lines) + "\n")

    def cell(p, step, target):
        d = next((x for x in corr[str(p)] if x["step"] == step and x["target"] == target), None)
        if d is None:
            return "--"
        star = "$^{**}$" if d["p"] < 0.01 else ("$^{*}$" if d["p"] < 0.05 else "")
        return f"${d['rho']:+.2f}${star}"
    lines = [r"% Written by manuscript_numbers.py from data/atoms.json and data/key_rates.json. Do not edit by hand.",
             r"\begin{tabular}{@{}lrrrr@{}}", r"\toprule",
             r" & \multicolumn{2}{c}{surviving share $s$} & \multicolumn{2}{c}{oxidized share $f_\mathrm{ox}$} \\",
             r"\cmidrule(lr){2-3}\cmidrule(l){4-5}", r"Step & 1 atm & 20 atm & 1 atm & 20 atm \\", r"\midrule"]
    for step in STEP_TEX:
        if not any(x["step"] == step for x in corr["1.0"]):
            continue
        lines.append(f"{STEP_TEX[step]} & {cell(1.0, step, 'survival')} & {cell(20.0, step, 'survival')} & "
                     f"{cell(1.0, step, 'oxidized')} & {cell(20.0, step, 'oxidized')} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    (HERE / "manuscript" / "table_spearman.tex").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
