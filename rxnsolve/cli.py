"""Command line interface.

    python -m rxnsolve identify chem.inp -t therm.dat [-k SMILES.txt] -o out/
    python -m rxnsolve audit    chem.inp -t therm.dat -k SMILES.txt -o out/
    python -m rxnsolve solve    "C + [OH] >> [CH3] + O" [--svg rxn.svg]
    python -m rxnsolve lewis    "C=C[CH2]" [--svg allyl.svg]
    python -m rxnsolve isomers  C3H6O
    python -m rxnsolve build-thermo --models ../RMG-models
    python -m rxnsolve predict  "CCC" "[OH]" [--break 2] [--all]
    python -m rxnsolve fit-barriers --models ../RMG-models
    python -m rxnsolve pathways mech.yaml --target NO N2O --fuel NH3 [--phi ...] [--pressure ...] [--lean ...]
    python -m rxnsolve levers   mech.yaml --target NO:down CO:down --fuel CH4 [--phi 0.9] [--lean 0.5] ...
    python -m rxnsolve serve --models ../RMG-models     # web app on http://127.0.0.1:8770
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import time
from collections import Counter


def _formula(text: str) -> Counter:
    from .elements import normalize_symbol
    c = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", text):
        c[normalize_symbol(el)] += int(n) if n else 1
    return c


def cmd_identify(a, audit=False):
    from .pipeline import run_pipeline

    res = run_pipeline(a.chem, a.thermo, a.known, out_dir=a.out, mode="audit" if audit else "identify",
                       use_names=not a.no_names, use_thermo=not a.no_thermo,
                       use_spin_labels=not a.no_spin_labels,
                       audit_only=getattr(a, "audit_only", False), solve_reactions=not a.no_reactions,
                       threshold=a.threshold, time_limit=a.time_limit, verbose=not a.quiet)
    ident = res["ident"]
    if audit:
        print(f"audit: {res['flagged']} of {len(ident.known)} given structures disagree with the "
              f"evidence; {len(ident.audit_partial)} only partly checked (work budget)")
    out = os.path.abspath(a.out)
    print(f"{res['counts']} in {res['seconds']:.1f} s\nresults saved in {out}/\n"
          f"  index.html           report (open in a browser)\n"
          f"  SMILES.txt           structures, RMG importer format\n"
          f"  identification.json  everything, machine-readable")


def _side(text):
    from .smiles import parse_smiles
    mols = []
    for tok in [t.strip() for t in text.split(" + ") if t.strip()]:
        m = re.match(r"^(\d+)\s+(.*)$", tok)
        n, smi = (int(m.group(1)), m.group(2)) if m else (1, tok)
        for _ in range(n):
            mol = parse_smiles(smi)
            mol.label = smi
            mols.append(mol)
    return mols


def cmd_solve(a):
    from .draw import SVG_CSS, reaction_svg
    from .mcd import solve_reaction

    if ">>" not in a.reaction:
        sys.exit('write the reaction as "A + B >> C + D" (SMILES, separated by " + ")')
    lhs, rhs = a.reaction.split(">>")
    R, P = _side(lhs), _side(rhs)
    sol = solve_reaction(R, P, max_total=a.max_edits)
    print(a.reaction.strip())
    for line in sol.summary_lines():
        print("  " + line)
    if a.svg:
        _write_svg(a.svg, reaction_svg(sol), SVG_CSS)


def cmd_lewis(a):
    from .draw import SVG_CSS, lewis_svg
    from .lewis import lewis_text, solve_lewis
    from .smiles import parse_smiles, to_smiles

    mol = parse_smiles(a.smiles)
    target = None if mol.multiplicity is None else mol.multiplicity - 1
    structs = solve_lewis(mol, unpaired=target) or solve_lewis(mol)
    print(f"{a.smiles}: {mol.formula_string()}, {len(structs)} resonance structure(s)")
    for k, s in enumerate(structs, 1):
        print(f"\n[{k}] {to_smiles(mol, s)}")
        print(lewis_text(mol, s))
    if a.svg and structs:
        _write_svg(a.svg, lewis_svg(mol, structs[0]), SVG_CSS)


def _write_svg(path, svg, css):
    svg = svg.replace(">", "><style>:root{--ink:#111827;--muted:#6b7280;--change:#ea580c;--o:#c0262d;--n:#1d4ed8;"
                           "--mono:Menlo,monospace}" + css + "</style>", 1)
    with open(path, "w") as fh:
        fh.write(svg)
    print(f"wrote {path}")


def cmd_isomers(a):
    from .isomers import enumerate_isomers, plausibility
    from .smiles import canonical_smiles

    f = _formula(a.formula)
    iso = enumerate_isomers(f, max_heavy=a.max_heavy)
    if iso is None:
        sys.exit(f"{a.formula}: too many isomers to enumerate with the current limits")
    ranked = sorted(((plausibility(m), canonical_smiles(m)) for m in iso), key=lambda t: -t[0][0])
    print(f"{a.formula}: {len(iso)} constitutional isomers with a valid Lewis structure")
    for (lp, why), smi in ranked[: a.top]:
        print(f"  {lp:+5.1f}  {smi:28s} {'; '.join(why)}")


def cmd_build_thermo(a):
    from .thermo import GA_FILE, LIBRARY_FILE, build_library, save_group_additivity, save_library

    lib = build_library(a.models, verbose=not a.quiet)
    save_library(lib)
    save_group_additivity(lib, verbose=True)
    print(f"{len(lib['records'])} records, {len(lib['features'])} structures -> {LIBRARY_FILE}")
    print(f"group values -> {GA_FILE}")


def cmd_predict(a):
    from .barriers import load_rules
    from .predict import channel_table, predict

    rules = load_rules()
    if rules is None:
        sys.exit("no barrier rules (data/barrier_rules.json): run  python -m rxnsolve fit-barriers")
    chs = predict(a.reactants, max_break=a.max_break, max_form=a.max_form, rules=rules)
    rated = [c for c in chs if c.log_k is not None]
    shown = chs if a.all else rated
    print(f"{' + '.join(a.reactants)}: {len(chs)} elementary channels "
          f"(<= {a.max_break} bonds broken, <= {a.max_form} formed), {len(rated)} with a rate "
          f"(source: exact corpus rate, else rules from {rules['n_reactions']} reactions); k at {rules['t_ref']:.0f} K, "
          f"{'s-1' if len(a.reactants) == 1 else 'cm3 mol-1 s-1'}")
    print(channel_table(shown, a.top))
    if len(chs) > len(rated):
        print("branching is shared among the channels with a rate only")
    if not a.all and len(chs) > len(rated):
        print(f"({len(chs) - len(rated)} channels without a rate: no precedent or 3+ fragments; --all lists them)")


def _case(text: str) -> tuple:
    """PHI:P[:TAU[:PHI_LEAN[:TAU_LEAN]]] (atm, s); a missing value is the first one scanned."""
    parts = tuple(float(x) for x in text.split(":"))
    return parts if len(parts) > 1 else (parts[0], 1.0)


def cmd_pathways(a):
    import json
    from .pathways import analyze, report

    try:
        res = analyze(a.mechanism, a.target, a.fuel, a.oxidizer, phis=a.phi, pressures=a.pressure,
                      t_in=a.t_in, tau=a.tau, at=[_case(c) for c in a.at] if a.at else None, bonds=a.bonds,
                      smiles_file=a.smiles, thermo_file=a.thermo,
                      sens_at=_case(a.sens_at) if a.sens_at else None, do_sens=not a.no_sens,
                      max_sens=a.max_sens, top=a.top, lean=a.lean, lean_tau=a.lean_tau, t_air=a.air_t)
    except RuntimeError as e:
        sys.exit(str(e))
    print(report(res, a.top))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1, default=float)
        print(f"\nresults -> {a.json}")


def cmd_levers(a):
    import json
    from .levers import levers, report

    try:
        res = levers(a.mechanism, a.target, a.fuel, a.oxidizer, phi=a.phi, p=a.pressure, t_in=a.t_in,
                     tau=a.tau, lean=a.lean, lean_tau=a.lean_tau, t_air=a.air_t, additives=a.additives,
                     amount=a.amount, dilute=a.dilute, max_rates=a.max_rates, steps=a.steps, top=a.top,
                     thermo_file=a.thermo)
    except (RuntimeError, ValueError) as e:
        sys.exit(str(e))
    print(report(res, a.top))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1, default=float)
        print(f"\nresults -> {a.json}")


def cmd_fit_barriers(a):
    import json
    from .barriers import CORPUS_FILE, RULES_FILE, annotate_all, collect, corpus_table, cross_validate, \
        fit_rules, save_corpus_table, save_rules, validation_text

    print(f"collecting reactions from {a.models} ...")
    corpus = collect(a.models, workers=a.workers, verbose=not a.quiet)
    print(f"{corpus['n_records']} reaction records from {corpus['n_models']} models, "
          f"{len(corpus['reactions'])} distinct; skipped: {corpus['skips']}")
    print("solving each distinct reaction ...")
    annotate_all(corpus["reactions"], workers=a.workers, verbose=not a.quiet)
    if a.corpus:
        with open(a.corpus, "w") as fh:
            json.dump(corpus, fh)
        print(f"corpus -> {a.corpus}")
    v = cross_validate(corpus["reactions"])
    print(validation_text(v))
    rules = fit_rules(corpus["reactions"])
    rules.update({"n_models": corpus["n_models"], "n_records": corpus["n_records"], "validation": v})
    save_rules(rules)
    print(f"{len(rules['rules'])} rule groups -> {RULES_FILE}")
    table = corpus_table(corpus["reactions"])
    save_corpus_table(table)
    print(f"{len(table)} exact corpus rates -> {CORPUS_FILE}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="rxnsolve", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("identify", "audit"):
        p = sub.add_parser(name, help=("identify species" if name == "identify"
                                       else "check given structures against the evidence"))
        p.add_argument("chem", help="CHEMKIN mechanism (SPECIES + REACTIONS)")
        p.add_argument("-t", "--thermo", help="thermo file (if not inside chem)")
        p.add_argument("-k", "--known", help="SMILES.txt of species already known (NAME SMILES)")
        p.add_argument("-o", "--out", default="rxnsolve_out", help="output folder")
        p.add_argument("--no-names", action="store_true",
                       help="ignore species names as structure hints")
        p.add_argument("--no-spin-labels", action="store_true",
                       help="also ignore spin labels in names: (S), CH2*, SING, (1D), (T)")
        p.add_argument("--no-thermo", action="store_true", help="ignore thermochemistry")
        p.add_argument("--no-reactions", action="store_true", help="skip solving every reaction")
        p.add_argument("--threshold", type=float, default=0.9)
        if name == "audit":
            p.add_argument("--audit-only", action="store_true",
                           help="check the given structures only; do not identify the rest")
        p.add_argument("--time-limit", type=float, default=None,
                       help="stop after this many seconds; results then depend on machine speed "
                            "(default: no time limit, only the work limits)")
        p.add_argument("-q", "--quiet", action="store_true")
    p = sub.add_parser("solve", help="solve one reaction given as SMILES")
    p.add_argument("reaction")
    p.add_argument("--svg")
    p.add_argument("--max-edits", type=int, default=6)
    p = sub.add_parser("lewis", help="Lewis structures of a SMILES")
    p.add_argument("smiles")
    p.add_argument("--svg")
    p = sub.add_parser("isomers", help="enumerate constitutional isomers of a formula")
    p.add_argument("formula")
    p.add_argument("--top", type=int, default=25)
    p.add_argument("--max-heavy", type=int, default=9)
    p = sub.add_parser("serve", help="web app: connect RMG-models, pick a mechanism, identify it")
    p.add_argument("--models", default=os.environ.get("RXNSOLVE_MODELS"),
                   help="folder of mechanisms (RMG-models layout); can also be set in the page")
    p.add_argument("--runs", default="rxnsolve_runs", help="where run reports are written")
    p.add_argument("--port", type=int, default=8770)
    p = sub.add_parser("build-thermo", help="build the thermo library from identified models")
    p.add_argument("--models", required=True)
    p.add_argument("-q", "--quiet", action="store_true")
    p = sub.add_parser("predict", help="channels open to reactants, ranked by rate (barrier rules)")
    p.add_argument("reactants", nargs="+", help="one SMILES per reactant")
    p.add_argument("--break", dest="max_break", type=int, default=1, help="bonds broken, at most (default 1)")
    p.add_argument("--form", dest="max_form", type=int, default=1, help="bonds formed, at most (default 1)")
    p.add_argument("--top", type=int, default=None, help="show only the first N channels")
    p.add_argument("--all", action="store_true", help="also list channels without a rate")
    p = sub.add_parser("pathways", help="what makes and destroys a species in a stirred reactor, "
                                        "which bonds decide it, and what moves it (needs Cantera)")
    p.add_argument("mechanism", help="Cantera YAML, or CHEMKIN (converted with ck2yaml)")
    p.add_argument("--thermo", help="CHEMKIN thermo file, when the mechanism file has none")
    p.add_argument("--target", nargs="+", required=True, help="species to follow, e.g. NO N2O")
    p.add_argument("--fuel", required=True, help='fuel species, e.g. NH3 or "NH3:0.7, H2:0.3"')
    p.add_argument("--oxidizer", default="O2:1, N2:3.76", help='default "O2:1, N2:3.76" (air)')
    p.add_argument("--phi", nargs="+", type=float,
                   help="equivalence ratios to scan (default 0.6 to 1.4; with --lean, "
                        "the rich stage's, default 1.0 to 1.4)")
    p.add_argument("--pressure", nargs="+", type=float, default=[1.0], help="pressures to scan, atm")
    p.add_argument("--t-in", type=float, default=600.0, help="inlet temperature, K (default 600)")
    p.add_argument("--tau", nargs="+", type=float, default=[0.01],
                   help="residence times to scan, s (default 0.01)")
    p.add_argument("--lean", nargs="+", type=float,
                   help="add a lean stage: oxidizer is added to the rich outlet until the whole "
                        "mixture has this equivalence ratio (one or more to scan)")
    p.add_argument("--lean-tau", nargs="+", type=float, default=[0.01],
                   help="residence times of the lean stage to scan, s (default 0.01)")
    p.add_argument("--air-t", type=float, help="temperature of the added oxidizer, K (default: --t-in)")
    p.add_argument("--at", nargs="+", help="PHI:P[:TAU] cases for budgets, fates and bonds; with --lean "
                                           "PHI:P[:TAU[:PHI_LEAN[:TAU_LEAN]]] (default: where the first "
                                           "target peaks and the richest; with --lean, its lowest and highest)")
    p.add_argument("--bonds", nargs="+", help="bond types to follow, e.g. N-O N-N (default: from the targets)")
    p.add_argument("--smiles", help="NAME SMILES file for species the name table does not know")
    p.add_argument("--sens-at", help="a case as in --at for sensitivities (default: the first --at case)")
    p.add_argument("--no-sens", action="store_true", help="skip the sensitivities")
    p.add_argument("--max-sens", type=int, default=400, help="reactions to perturb, at most (default 400)")
    p.add_argument("--top", type=int, default=6, help="lines per list (default 6)")
    p.add_argument("--json", help="also write the results to this JSON file")
    p = sub.add_parser("levers", help="ranked ways to raise or lower target species in a stirred reactor")
    p.add_argument("mechanism", help="Cantera YAML, or CHEMKIN (converted with ck2yaml)")
    p.add_argument("--thermo", help="CHEMKIN thermo file, when the mechanism file has none")
    p.add_argument("--target", nargs="+", required=True,
                   help="species and direction, e.g. NO:down CO:down or H2:up (default down); "
                        "the first one ranks the changes")
    p.add_argument("--fuel", required=True, help='fuel species, e.g. CH4 or "NH3:0.7, H2:0.3"')
    p.add_argument("--oxidizer", default="O2:1, N2:3.76", help='default "O2:1, N2:3.76" (air)')
    p.add_argument("--phi", type=float, default=1.0, help="equivalence ratio (rich stage with --lean)")
    p.add_argument("--pressure", type=float, default=1.0, help="atm (default 1)")
    p.add_argument("--t-in", type=float, default=600.0, help="inlet temperature, K (default 600)")
    p.add_argument("--tau", type=float, default=0.01, help="residence time, s (default 0.01)")
    p.add_argument("--lean", type=float, help="overall lean phi: adds oxidizer and a second stirred reactor")
    p.add_argument("--lean-tau", type=float, default=0.01, help="lean residence time, s (default 0.01)")
    p.add_argument("--air-t", type=float, help="temperature of the added oxidizer, K (default: --t-in)")
    p.add_argument("--additives", nargs="+", help="species to try adding to the inlet (default: common "
                                                  "co-fuels, diluents and additives in the mechanism)")
    p.add_argument("--amount", type=float, default=0.01, help="mole fraction added (default 0.01)")
    p.add_argument("--dilute", type=float, default=0.05, help="mole fraction of a diluent added (default 0.05)")
    p.add_argument("--max-rates", type=int, default=40, help="reactions whose rate is doubled (default 40)")
    p.add_argument("--steps", type=int, default=3, help="steps of the recipe (default 3)")
    p.add_argument("--top", type=int, default=10, help="lines per list (default 10)")
    p.add_argument("--json", help="also write the results to this JSON file")
    p = sub.add_parser("fit-barriers", help="fit barrier rules from identified models")
    p.add_argument("--models", required=True, help="RMG-models layout: folders with SMILES.txt")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--corpus", help="also save the solved reaction corpus (JSON) here")
    p.add_argument("-q", "--quiet", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "identify":
        cmd_identify(a)
    elif a.cmd == "audit":
        cmd_identify(a, audit=True)
    elif a.cmd == "solve":
        cmd_solve(a)
    elif a.cmd == "lewis":
        cmd_lewis(a)
    elif a.cmd == "isomers":
        cmd_isomers(a)
    elif a.cmd == "serve":
        from .webapp import serve
        serve(a.models, a.runs, port=a.port)
    elif a.cmd == "build-thermo":
        cmd_build_thermo(a)
    elif a.cmd == "predict":
        cmd_predict(a)
    elif a.cmd == "fit-barriers":
        cmd_fit_barriers(a)
    elif a.cmd == "pathways":
        cmd_pathways(a)
    elif a.cmd == "levers":
        cmd_levers(a)


if __name__ == "__main__":
    main()
