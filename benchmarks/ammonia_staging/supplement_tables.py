"""The tables and data files of the supplementary material.

Usage: python supplement_tables.py
Reads data/staged_scan.json, data/atoms.json, data/manuscript_numbers.json (run manuscript_numbers.py
first) and the mechanism index. Writes
  manuscript/tableS_provenance.tex      Table S1, where each mechanism file comes from and how it was loaded
  manuscript/tableS_coverage.tex        Table S2, atom maps and chain sizes
  manuscript/tableS_numbers_1atm.tex    Table S3, the numbers of Figs. 4 and 5 for each mechanism, 1 atm
  manuscript/tableS_numbers_20atm.tex   Table S4, the same at 20 atm
  manuscript/tableS_spearman.tex        Table S5, every rank correlation of tab:spearman with p and Holm-corrected p
  manuscript/supplementary_data/staged_scan.csv        Data S1, every case of the staged scan
  manuscript/supplementary_data/mechanism_numbers.csv  Data S2, the chain results for each mechanism
"""
import csv
import json
import pathlib
import re

from figure_colours import OUTLIERS
from manuscript_numbers import STEP_TEX
from naming import RADICALS, mechanism_labels, oxidizing_radical, pairing_radical

HERE = pathlib.Path(__file__).parent
OUT = HERE / "manuscript"
SCAN = json.load(open(HERE / "data" / "staged_scan.json"))
ATOMS = {r["folder"]: r for r in json.load(open(HERE / "data" / "atoms.json"))}
INDEX = {r["folder"].split(";")[0].strip(): r for r in
         csv.DictReader(open(HERE / ".." / ".." / ".." / "ammonia_mechanisms" / "mechanism_index.csv"))}
LABELS = mechanism_labels([r["folder"] for r in SCAN])
ORDER = sorted(SCAN, key=lambda r: (LABELS[r["folder"]].lower(), r["folder"]))
PRESSURES = (1.0, 20.0)
HEAD = "% Written by supplement_tables.py from the data files. Do not edit by hand."


def tex(s):
    return re.sub(r"([_#%&$])", r"\\\1", s)


def name(f):
    return LABELS[f] + (r"$^\dagger$" if f in OUTLIERS else "")


def case(f, p):
    return next(c for c in ATOMS[f]["cases"] if c["p"] == p)


def write(fname, lines):
    (OUT / fname).write_text("\n".join([HEAD] + lines) + "\n")


# ---------------------------------------------------------------- Table S1, provenance
def load_note(r):
    """Why the published file was not used, from the Cantera 3.2 check of the mechanism index."""
    check = INDEX[r["folder"]]["cantera_3.2_check"]
    m = re.search(r"No thermo data found for species '([^']+)'", check)
    if m:
        return f"no thermo data for species {tex(m.group(1))}"
    m = re.search(r"could not convert string to float: '([^']+)'", check)
    if m:
        return f"unreadable number {tex(m.group(1))}"
    m = re.search(r"Error while reading (reaction|entry) in .* starting on line (\d+)", check)
    if m:
        return f"unreadable {'reaction' if m.group(1) == 'reaction' else 'thermo entry'} at line {m.group(2)}"
    if "not paired automatically" in check:
        return "thermo file not found automatically"
    raise ValueError(check)


def provenance():
    lines = [r"\begin{tabular}{@{}lll>{\raggedright\arraybackslash}p{6.2cm}@{}}", r"\toprule",
             r"Mechanism & DOI & Selection & File used \\", r"\midrule"]
    for r in ORDER:
        f, ix = r["folder"], INDEX[r["folder"]]
        pick = "latest of lab" if r["pick"] == "lab latest" else "single paper"
        fmt = ix["format"]
        if r["source"] == "cantera_yaml":
            used = f"repaired YAML; published file: {load_note(r)}"
        elif r["source"] == "CRECK GitHub":
            used = "YAML from the CRECK GitHub repository"
        elif fmt == "cantera_cti":
            used = "published CTI, converted with cti2yaml"
        elif fmt == "yaml":
            used = "published YAML"
        elif r["thermo_file"] and r["thermo_file"] not in ("cached", "cti2yaml"):
            used = f"published CHEMKIN with thermo file \\texttt{{{tex(pathlib.Path(r['thermo_file']).name)}}}"
        else:
            used = "published CHEMKIN, thermo in the same file"
        lines.append(f"{name(f)} & \\texttt{{{tex(ix['doi'])}}} & {pick} & {used} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write("tableS_provenance.tex", lines)


# ---------------------------------------------------------------- Table S2, coverage
def small(v):
    return "0" if v < 5e-4 else f"{v:.3f}"


def coverage():
    lines = [r"\begin{tabular}{@{}lrrrrrrrrr@{}}", r"\toprule",
             r" & & \multicolumn{2}{c}{N species} & \multicolumn{2}{c}{N reactions} & "
             r"\multicolumn{2}{c}{untracked steps} & \multicolumn{2}{c}{chain states} \\",
             r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(l){9-10}",
             r"Mechanism & Sp. & all & no structure & all & no atom map & 1 atm & 20 atm & 1 atm & 20 atm \\",
             r"\midrule"]
    for r in ORDER:
        f, a = r["folder"], ATOMS[r["folder"]]
        cells = [name(f), f"{a['n_species']:,}", str(a["n_species_with_N"]), str(len(a["N_species_without_structure"])),
                 f"{a['N_reactions']:,}", str(a["N_reactions_unmapped"])]
        cells += [small(case(f, p)["atoms"]["untracked_steps"]) for p in PRESSURES]
        cells += [f"{case(f, p)['atoms']['n_states']:,}" for p in PRESSURES]
        lines.append(" & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write("tableS_coverage.tex", lines)


# ---------------------------------------------------------------- Tables S3 and S4, numbers
def numbers(f, p):
    c = case(f, p)
    x = c["atoms"]
    ox = dict.fromkeys(RADICALS + ("other",), 0.0)
    for d in x["oxidations"]:
        ox[oxidizing_radical(d["reaction"])] += d["share"]
    ox["other"] += x["oxidized"] - sum(ox.values())
    red = dict.fromkeys(RADICALS + ("other",), 0.0)
    for d in x["pair_bonds"]:
        if d["oxidized"]:
            red[pairing_radical(d["reaction"])] += d["share"]
    red["other"] += x["oxidized_then_paired"] - sum(red.values())
    b = min((k for k in next(r for r in SCAN if r["folder"] == f)["cases"] if k["p"] == p),
            key=lambda k: k["out_ppm"]["NO"])
    return {"phi_rich": c["phi"], "NO_ppm": c["NO_ppm"], "best_phi": b["phi"], "oxidized": x["oxidized"],
            "survival": x["survival"], "to_NO": x["to_NO"], "reburned_share_of_N2": x["reburned_share_of_N2"],
            "lean_share_of_NO": (x["to_NO"] - c["atoms_rich_only"]["to_NO"]) / x["to_NO"],
            **{f"oxidized_by_{k}": v / x["oxidized"] for k, v in ox.items()},
            "reduced_per_NO": sum(red.values()) / x["to_NO"],
            **{f"reduced_per_NO_by_{k}": v / x["to_NO"] for k, v in red.items()},
            "NOx_share_mass_balance": c["NOx_share_mass_balance"],
            "air_share_of_NOx": c["air"]["to_NO_per_fuel_N"] / c["NOx_share_mass_balance"],
            "to_NO_terms_separate": c["to_NO_terms_separate"], "untracked_steps": x["untracked_steps"],
            "n_states": x["n_states"]}


def numbers_table(p):
    lines = [r"\begin{tabular}{@{}lrrrrrrrrr@{}}", r"\toprule",
             r" & & & & & & \multicolumn{3}{c}{first N--O bond by} & \\", r"\cmidrule(lr){7-9}",
             r"Mechanism & NO & $f_\mathrm{ox}$ & $s$ & $y$ & reburned & NH & N & NH$_2$ & reduced \\",
             r" & ppm & \% & \% & \% & \% of N$_2$ & \% & \% & \% & per NO \\", r"\midrule"]
    for r in ORDER:
        n = numbers(r["folder"], p)
        lines.append(" & ".join([name(r["folder"]), f"{n['NO_ppm']:,.0f}", f"{100 * n['oxidized']:.1f}",
                                 f"{100 * n['survival']:.2f}", f"{100 * n['to_NO']:.3f}",
                                 f"{100 * n['reburned_share_of_N2']:.1f}", f"{100 * n['oxidized_by_NH']:.0f}",
                                 f"{100 * n['oxidized_by_N']:.0f}", f"{100 * n['oxidized_by_NH2']:.0f}",
                                 f"{n['reduced_per_NO']:.0f}"]) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(f"tableS_numbers_{p:g}atm.tex", lines)


# ---------------------------------------------------------------- Table S5, Spearman with Holm
def spearman_rows():
    """Every pair of the Spearman table with its Holm-corrected p, as manuscript_numbers.py computes them."""
    mn = json.load(open(HERE / "data" / "manuscript_numbers.json"))
    return [dict(d, p_atm=float(p)) for p, v in mn["spearman"].items() for d in v]


def pfmt(v):
    if v >= 0.9995:
        return "1"
    if v >= 0.001:
        return f"{v:.3f}"
    mant, e = f"{v:.1e}".split("e")
    return rf"${mant}\times10^{{{int(e)}}}$"


def spearman_table(res):
    lines = [r"\begin{tabular}{@{}lrrrrrrrr@{}}", r"\toprule",
             r" & & & \multicolumn{3}{c}{surviving share $s$} & \multicolumn{3}{c}{oxidized share $f_\mathrm{ox}$} \\",
             r"\cmidrule(lr){4-6}\cmidrule(l){7-9}",
             r"Step & $P$ (atm) & $n$ & $\rho$ & $p$ & $p_\mathrm{Holm}$ & $\rho$ & $p$ & $p_\mathrm{Holm}$ \\",
             r"\midrule"]
    for step in STEP_TEX:
        for p in PRESSURES:
            d = {x["target"]: x for x in res if x["step"] == step and x["p_atm"] == p}
            if not d:
                continue
            cells = [STEP_TEX[step] if p == PRESSURES[0] else "", f"{p:g}", str(d["survival"]["n"])]
            for t in ("survival", "oxidized"):
                cells += [f"${d[t]['rho']:+.2f}$", pfmt(d[t]["p"]), pfmt(d[t]["p_holm"])]
            lines.append(" & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write("tableS_spearman.tex", lines)


# ---------------------------------------------------------------- Data S1 and S2
def data_files():
    d = OUT / "supplementary_data"
    d.mkdir(exist_ok=True)
    with open(d / "staged_scan.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        sp = ("NO", "N2O", "NH3", "NO2")
        w.writerow(["mechanism", "folder", "doi", "p_atm", "phi_rich", "T_rich_K", "T_lean_K"]
                   + [f"rich_{s}_ppm" for s in sp] + [f"outlet_{s}_ppm" for s in sp]
                   + [f"equilibrium_{s}_ppm" for s in sp])
        for r in ORDER:
            for c in r["cases"]:
                w.writerow([LABELS[r["folder"]], r["folder"], INDEX[r["folder"]]["doi"], c["p"], c["phi"],
                            f"{c['T1']:.2f}", f"{c['T2']:.2f}"]
                           + [f"{c[k][s]:.6g}" if s in c[k] else "" for k in ("rich_ppm", "out_ppm", "eq_ppm")
                              for s in sp])
    keys = list(numbers(ORDER[0]["folder"], 1.0))
    with open(d / "mechanism_numbers.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mechanism", "folder", "outlier", "p_atm"] + keys)
        for r in ORDER:
            for p in PRESSURES:
                n = numbers(r["folder"], p)
                w.writerow([LABELS[r["folder"]], r["folder"], r["folder"] in OUTLIERS, p]
                           + [f"{n[k]:.6g}" for k in keys])


if __name__ == "__main__":
    provenance()
    coverage()
    for p in PRESSURES:
        numbers_table(p)
    res = spearman_rows()
    spearman_table(res)
    data_files()
    holm = sorted((x for x in res if x["p_holm"] < 0.05), key=lambda x: x["p"])
    print(f"{len(res)} pairs; below 0.05 after Holm:",
          [(x["step"], x["target"], x["p_atm"], round(x["p_holm"], 4)) for x in holm])
