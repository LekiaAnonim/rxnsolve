"""Every number that the manuscript quotes, computed from the data files.

Usage: python manuscript_numbers.py data/manuscript_numbers.json
Reads data/staged_scan.json, data/atoms.json and data/key_rates.json, and the mechanism index for
author names. Also writes manuscript/table_mechanisms.tex and manuscript/table_spearman.tex. "Core" means the 29
mechanisms that are not drawn separately in the figures (figure_colours.OUTLIERS).
"""
import json
import math
import pathlib
import re
import statistics
import sys

from scipy.stats import spearmanr

from figure_colours import OUTLIERS

HERE = pathlib.Path(__file__).parent
SCAN = json.load(open(HERE / "data" / "staged_scan.json"))
ATOMS = json.load(open(HERE / "data" / "atoms.json"))
RATES = json.load(open(HERE / "data" / "key_rates.json"))
PRESSURES = (1.0, 20.0)


def rng(xs):
    return {"min": min(xs), "median": statistics.median(xs), "max": max(xs), "n": len(xs)}


def best(r, p):
    cs = [c for c in r["cases"] if c["p"] == p and c["burn1"] and c["burn2"]]
    return min(cs, key=lambda c: c["out_ppm"]["NO"])


def at_phi(r, p, phi):
    return next(c for c in r["cases"] if c["p"] == p and abs(c["phi"] - phi) < 1e-9)


def side(s):
    s = re.sub(r"\(\+[^)]*\)", "", s.upper())
    out = []
    for t in s.split("+"):
        t = t.strip()
        if not t or t == "M":
            continue
        m = re.match(r"^(\d+)\s*(.*)$", t)
        n, sp = (int(m.group(1)), m.group(2)) if m else (1, t)
        out += [sp] * n
    return tuple(sorted(out))


def canon(eq):
    a, b = re.split(r"<=>|=>|=", eq, maxsplit=1)
    return frozenset([side(a), side(b)])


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
        air = [(c["NOx_share_mass_balance"] - c["atoms"]["to_NO"]) / c["NOx_share_mass_balance"] for _, c in crow]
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
            "rich_only_to_NO": rng([x["to_NO"] for x in rich_only]),
            "rich_only_survival": rng([x["survival"] for x in rich_only]),
            "lean_added_to_NO": rng(lean_added),
            "lean_share_of_NO": rng([d / c["atoms"]["to_NO"] for d, (_, c) in zip(lean_added, crow)]),
            "first_NO_bond_by_reaction_median_share": first_no,
            "first_NN_bond_by_reaction_median_share_of_fuel_N": first_nn,
            "untracked_max_mechanism": max(((x["untracked_steps"], f) for (f, _), x in zip(crow, a)))[1],
        }
        for f in OUTLIERS:
            c = next(c for g, c in rows if g == f)
            atoms[str(p)][f] = {"oxidized": c["atoms"]["oxidized"], "survival": c["atoms"]["survival"],
                                "to_NO": c["atoms"]["to_NO"],
                                "air_share_of_NOx": (c["NOx_share_mass_balance"] - c["atoms"]["to_NO"])
                                / c["NOx_share_mass_balance"]}
    out["atoms"] = atoms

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
            for target in ("survival", "oxidized"):
                rho, pv = spearmanr(k, [rows[f][target] for f in fs])
                res.append({"step": step, "target": target, "rho": float(rho), "p": float(pv), "n": len(fs)})
        corr[str(p)] = sorted(res, key=lambda d: d["p"])
    out["spearman"] = corr

    # the three outliers: rate constants against the core median (2000 K, 1 atm)
    ratio = {}
    for f in OUTLIERS:
        ratio[f] = {}
        for step, k in RATES[f].items():
            ks = [RATES[g][step] for g in RATES if g not in OUTLIERS and RATES[g].get(step, 0) > 0]
            ratio[f][step] = (k / statistics.median(ks)) if ks and k > 0 else 0.0
    out["outlier_rate_ratio_to_core_median"] = ratio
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
    atoms = {r["folder"]: r for r in ATOMS}
    lines = [r"% Written by manuscript_numbers.py from data/staged_scan.json and data/atoms.json. Do not edit by hand.",
             r"\begin{tabular}{@{}llrrrrrrrrrr@{}}", r"\toprule",
             r" & & & & \multicolumn{4}{c}{1 atm} & \multicolumn{4}{c}{20 atm} \\",
             r"\cmidrule(lr){5-8}\cmidrule(l){9-12}",
             r"Mechanism & Scope & Sp. & Reac. & best $\phi_1$ & NO & $f_\mathrm{ox}$ & $s$ & best $\phi_1$ & NO & $f_\mathrm{ox}$ & $s$ \\",
             r" & & & & & ppm & \% & \% & & ppm & \% & \% \\", r"\midrule"]
    def row(r):
        f = r["folder"]
        name = index[f]["first_author"].split()[0].rstrip(",") + " " + index[f]["year"]
        cells = [rf"{name}~\cite{{m{f}}}" + (r"$^\dagger$" if f in OUTLIERS else ""),
                 "H/N/O" if r["scope"].startswith("carbon-free") else "C/H/N/O", f"{r['n_species']:,}", f"{r['n_reactions']:,}"]
        for p in PRESSURES:
            b = best(r, p)
            a = next(c for c in atoms[f]["cases"] if c["p"] == p)["atoms"]
            cells += [f"{b['phi']:.2f}", f"{b['out_ppm']['NO']:,.0f}", f"{100 * a['oxidized']:.1f}",
                      f"{100 * a['survival']:.2f}"]
        return " & ".join(cells) + r" \\"
    for r in sorted(SCAN, key=lambda r: (index[r["folder"]]["first_author"].lower(), index[r["folder"]]["year"])):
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
