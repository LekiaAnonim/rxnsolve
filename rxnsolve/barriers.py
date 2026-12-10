"""Barrier rules learned from the corpus of identified mechanisms.

Every reaction in an RMG-models folder whose species all have structures in
SMILES.txt is turned into one record:

* the rate constant as written, at T_REF = 1000 K: k, the effective
  activation energy Ea_eff = -R d ln k / d(1/T) (so A T^n exp(-Ea/RT) and
  duplicate sums all reduce to one number), and the effective A;
* the reaction enthalpy and entropy from the same mechanism's NASA
  polynomials, so kinetics and thermochemistry are consistent;
* the exothermic direction. A reaction written endothermic is turned around
  with the mechanism's own equilibrium constant:
      Ea_eff(reverse) = Ea_eff(forward) - dU(T),   dU = dH - dnu R T
      log k(reverse)  = log k(forward)  - log Kc(T)
  so H-abstractions written in either direction, and additions written as
  beta-scissions, land in one data set.

The same reaction from many mechanisms is one sample (median over the
mechanisms), so a rate copied into 80 models counts once.

Each distinct reaction is then solved (atom map, bonds broken and formed,
class), and given a transition-state ring size (intramolecular steps), a
reaction-centre signature and a reaction-path degeneracy. ``fit_rules``
fits, for every group,

    Ea_eff = E0 + alpha * dH298          (Evans-Polanyi, exothermic direction)
    log10 A_site = median                (A_eff / degeneracy)

at three levels: class (+ ring size), + centre elements, + centre atoms and
their neighbours. A group with few reactions borrows the slope of its parent
and its E0 and A are shrunk toward the parent's.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import statistics
from collections import Counter, defaultdict

from .chemkin import R_KCAL, parse_chemkin
from .molecule import Molecule
from .smiles import parse_smiles
from .thermo import find_model_inputs

T_REF = 1000.0
AVOGADRO = 6.02214076e23
# standard concentration P0/(R T) in mol/cm^3 at T_REF (P0 = 1 atm)
C0_REF = 101325.0 / (8.314462618 * T_REF) * 1e-6
LN10 = math.log(10.0)
RULES_FILE = os.path.join(os.path.dirname(__file__), "data", "barrier_rules.json")


# ====================================================================
# Rate constants as written
# ====================================================================

def _arrhenius(A, n, ea_kcal, T):
    return A * T ** n * math.exp(-ea_kcal / (R_KCAL * T))


def written_rate(rxn, mech):
    """k(T) of one reaction line as written, or (None, reason).

    Falloff reactions give the high-pressure limit (the main line, or HIGH
    when the main line is the low-pressure limit); PLOG gives the sum of the
    entries at the highest pressure listed. Third-body reactions without
    falloff (their k carries [M]) and Chebyshev fits are skipped.
    """
    aux = rxn.aux
    if "CHEB" in aux or "TCHEB" in aux:
        return None, "chebyshev"
    if rxn.third_body and not rxn.falloff:
        return None, "third body"
    order = len(rxn.reactants)
    a_scale = AVOGADRO ** (order - 1) if mech.a_unit == "MOLECULES" else 1.0
    if "PLOG" in aux:
        rows = [r for r in aux["PLOG"] if len(r) >= 4]
        if not rows:
            return None, "bad PLOG"
        pmax = max(r[0] for r in rows)
        terms = [(r[1] * a_scale, r[2], mech.ea_kcal(r[3])) for r in rows if r[0] == pmax]
    elif "HIGH" in aux and aux["HIGH"] and len(aux["HIGH"][0]) >= 3:
        h = aux["HIGH"][0]
        terms = [(h[0] * a_scale, h[1], mech.ea_kcal(h[2]))]
    else:
        if rxn.A is None:
            return None, "no rate"
        terms = [(rxn.A * a_scale, rxn.n, mech.ea_kcal(rxn.Ea))]

    def k(T):
        return sum(_arrhenius(A, n, e, T) for A, n, e in terms)
    return k, ("plog" if "PLOG" in aux else "falloff" if rxn.falloff else "")


def effective(k, T=T_REF, dT=25.0):
    """(log10 k, Ea_eff kcal/mol) at T from k(T); None if k is not positive."""
    try:
        k0, k1, k2 = k(T), k(T - dT), k(T + dT)
    except (OverflowError, ValueError, ZeroDivisionError):
        return None
    if min(k0, k1, k2) <= 0 or not all(map(math.isfinite, (k0, k1, k2))):
        return None
    ea = -R_KCAL * (math.log(k2) - math.log(k1)) / (1 / (T + dT) - 1 / (T - dT))
    return math.log10(k0), ea


# ====================================================================
# Collection: one model folder -> records
# ====================================================================

def species_spin(mol: Molecule) -> int:
    """Multiplicity used to key species, the same for corpus and predictions.

    An explicit prefix (singlet[CH2]) wins. A structure written closed-shell
    is a singlet: O=O is singlet O2 (two corpus models name it O2X, H298 23
    kcal/mol), and ground-state O2 is written [O][O]. Then the Hund's-rule
    ground state for O, C, CH, CH2, O2, NH ... (bare RMG SMILES read [CH] as a
    quartet and [C] as a quintet; a product made by an edit has no stated
    spin). Then the stated or low-spin Lewis multiplicity.
    """
    from .elements import hill_formula
    from .identify import GROUND_STATE_MULTIPLICITY, effective_multiplicity
    if mol.spin_explicit and mol.multiplicity:
        return mol.multiplicity
    if mol.multiplicity == 1:
        return 1
    g = GROUND_STATE_MULTIPLICITY.get(hill_formula(mol.formula()))
    return g or effective_multiplicity(mol)


def species_key(mol: Molecule) -> str:
    return f"{mol.constitution_key()}~m{species_spin(mol)}"


def reaction_key(left: list[Molecule], right: list[Molecule]) -> str:
    return (" + ".join(sorted(species_key(m) for m in left)) + " > "
            + " + ".join(sorted(species_key(m) for m in right)))


def _species_map(folder_files, mech):
    out = {}
    known = folder_files["known"]
    with open(known, encoding="latin-1") as fh:
        for raw in fh:
            parts = raw.split("!")[0].split(None, 1)
            if len(parts) != 2:
                continue
            name, smi = parts[0], parts[1].strip()
            t = mech.thermo.get(name)
            if t is None or len(t.low) < 7 or len(t.high) < 7:
                continue
            try:
                mol = parse_smiles(smi)
            except Exception:  # noqa: BLE001 - a bad line must not stop the scan
                continue
            if Counter(mol.formula()) != Counter({k: v for k, v in t.composition.items() if v}):
                continue
            out[name] = (species_key(mol), smi, t)
    return out


def _delta(entries, f):
    return sum(sgn * f(t) for sgn, t in entries)


def collect_model(folder: str, root: str) -> dict:
    """Records for every usable reaction of one model, plus skip counts."""
    files = find_model_inputs(folder)
    model = os.path.relpath(folder, root)
    skips = Counter()
    if not files["chem"] or not files["known"]:
        return {"model": model, "records": [], "skips": {"no input": 1}}
    try:
        mech = parse_chemkin(files["chem"], files["thermo"])
    except Exception:  # noqa: BLE001
        return {"model": model, "records": [], "skips": {"unreadable": 1}}
    smap = _species_map(files, mech)

    # duplicates (and repeated lines) of one reaction are summed
    groups = defaultdict(list)
    for r in mech.reactions:
        if not (1 <= len(r.reactants) <= 2 and 1 <= len(r.products) <= 2):
            skips["lumped"] += 1
            continue
        if any(s not in smap for s in r.reactants + r.products):
            skips["unidentified species"] += 1
            continue
        gk = (tuple(sorted(r.reactants)), tuple(sorted(r.products)), r.falloff, bool(r.third_body))
        groups[gk].append(r)

    records = []
    T = T_REF
    for (rs, ps, _f, _tb), rxns in groups.items():
        ks, flags = [], set()
        for r in rxns:
            k, why = written_rate(r, mech)
            if k is None:
                break
            ks.append(k)
            if why:
                flags.add(why)
        else:
            why = None
        if len(ks) != len(rxns):
            skips[why] += 1
            continue
        eff = effective(lambda TT: sum(k(TT) for k in ks))
        if eff is None:
            skips["k not positive"] += 1
            continue
        lk, ea = eff
        rkeys = [smap[s][0] for s in rs]
        pkeys = [smap[s][0] for s in ps]
        if sorted(rkeys) == sorted(pkeys):
            skips["identity"] += 1
            continue
        ent = [(-1, smap[s][2]) for s in rs] + [(1, smap[s][2]) for s in ps]
        try:
            dh298 = _delta(ent, lambda t: t.h_rt(298.15) * R_KCAL * 298.15)
            dhT = _delta(ent, lambda t: t.h_rt(T) * R_KCAL * T)
            dsT = _delta(ent, lambda t: t.s_r(T) * R_KCAL)          # kcal/mol/K
        except (OverflowError, ValueError, IndexError):
            skips["bad thermo"] += 1
            continue
        dnu = len(ps) - len(rs)
        if not (abs(dh298) < 200 and math.isfinite(dsT)):
            skips["bad thermo"] += 1
            continue
        # log10 Kc at T, Kc in (mol/cm3)^dnu
        log_kc = (dsT / R_KCAL - dhT / (R_KCAL * T)) / LN10 + dnu * math.log10(C0_REF)
        if dh298 > 0:  # turn around: exothermic direction
            lk = lk - log_kc
            ea = ea - (dhT - dnu * R_KCAL * T)
            dh298, dhT, dsT, dnu, log_kc = -dh298, -dhT, -dsT, -dnu, -log_kc
            rs, ps, rkeys, pkeys = ps, rs, pkeys, rkeys
        records.append({
            "key": " + ".join(sorted(rkeys)) + " > " + " + ".join(sorted(pkeys)),
            "r": [smap[s][1] for s in rs], "p": [smap[s][1] for s in ps],
            "lk": round(lk, 4), "ea": round(ea, 3), "dh298": round(dh298, 3),
            "dhT": round(dhT, 3), "dsT": round(dsT * 1000, 3), "dnu": dnu,
            "flags": sorted(flags),
            "hs": [[smap[s][0], round(smap[s][2].h298, 2)] for s in rs + ps],
        })
    return {"model": model, "records": records, "skips": dict(skips)}


# A species whose H298 is this far from the median of the other models' values
# for the same key is a different species under the same SMILES: an excited
# state (OH*, CH*), solid carbon written [C], or a wrong SMILES. Its reactions
# are dropped, because its thermo would turn them around wrongly and its rate
# belongs to another reaction.
MAX_H298_DEVIATION = 15.0   # kcal/mol
MIN_MODELS_FOR_H298 = 3


def _thermo_outliers(per_model: list[dict]) -> set:
    """(model, key, h298) of species that disagree with the other models."""
    values = defaultdict(dict)
    for res in per_model:
        for rec in res["records"]:
            for key, h in rec["hs"]:
                values[key].setdefault((res["model"], h), h)
    out = set()
    for key, by_model in values.items():
        if len({m for m, _ in by_model}) < MIN_MODELS_FOR_H298:
            continue
        med = statistics.median(by_model.values())
        out |= {(m, key, h) for (m, h) in by_model if abs(h - med) > MAX_H298_DEVIATION}
    return out


def model_folders(root: str) -> list[str]:
    out = []
    for dirpath, _dirs, files in os.walk(root):
        if "SMILES.txt" in files and "import.sh" in files:
            out.append(dirpath)
    return sorted(out)


def _collect_job(args):
    return collect_model(*args)


def collect(root: str, workers: int = 8, verbose: bool = False) -> dict:
    """Records from every model, merged to one sample per distinct reaction."""
    from multiprocessing import Pool
    folders = model_folders(root)
    per_model, skips = [], Counter()
    with Pool(workers) as pool:
        for res in pool.imap_unordered(_collect_job, [(f, root) for f in folders]):
            per_model.append(res)
            skips.update(res["skips"])
            if verbose:
                print(f"  {res['model']}: {len(res['records'])} reactions", flush=True)
    # workers finish in any order; merge in model order so the record kept for
    # each reaction (and so its SMILES and atom map) is the same on every run
    per_model.sort(key=lambda res: res["model"])
    outliers = _thermo_outliers(per_model)
    by_key = defaultdict(list)
    for res in per_model:
        for rec in res["records"]:
            if any((res["model"], key, h) in outliers for key, h in rec.pop("hs")):
                skips["species H298 disagrees with other models"] += 1
                continue
            by_key[rec["key"]].append((res["model"], rec))
    distinct = []
    for key, items in by_key.items():
        recs = [r for _, r in items]
        med = {f: statistics.median(r[f] for r in recs) for f in ("lk", "ea", "dh298", "dhT", "dsT")}
        distinct.append({
            "key": key, "r": recs[0]["r"], "p": recs[0]["p"], "dnu": recs[0]["dnu"],
            **{f: round(v, 4) for f, v in med.items()},
            "n_models": len({m for m, _ in items}),
            "lk_spread": round(statistics.pstdev([r["lk"] for r in recs]), 3) if len(recs) > 1 else 0.0,
            "flags": sorted({f for r in recs for f in r["flags"]}),
        })
    return {"t_ref": T_REF, "n_models": len(folders),
            "n_records": sum(len(r["records"]) for r in per_model) - skips["species H298 disagrees with other models"],
            "skips": dict(skips), "reactions": distinct}


# ====================================================================
# Annotation: class, ring size, centre, degeneracy
# ====================================================================

def _shortest_path(mol: Molecule, a: int, b: int, skip: set | None = None) -> int | None:
    """Bonds on the shortest path a..b, not using the bonds in ``skip``."""
    skip = skip or set()
    seen, frontier, d = {a}, [a], 0
    while frontier:
        d += 1
        nxt = []
        for u in frontier:
            for v in mol.adj[u]:
                if v in seen or (min(u, v), max(u, v)) in skip:
                    continue
                if v == b:
                    return d
                seen.add(v)
                nxt.append(v)
        frontier = nxt
    return None


def ts_ring_size(R: Molecule, owner: list[int], formed) -> int | None:
    """Atoms in the cyclic transition state of an intramolecular step, else None.

    A bond formed between two atoms of one molecule closes a ring of
    (shortest path between them) + 1 atoms: 6 for a 1,5-H shift, 5 for the
    concerted HO2 elimination from RO2, 5 for a 5-exo ring closure.
    """
    sizes = []
    for i, j in formed:
        if owner[i] != owner[j]:
            continue
        d = _shortest_path(R, i, j)
        if d is not None:
            sizes.append(d + 1)
    return min(sizes) if sizes else None


def _pair(R, e):
    a, b = sorted((R.atoms[e[0]].element, R.atoms[e[1]].element))
    return f"{a}-{b}"


def _atom_env(R, struct, i):
    el = R.atoms[i].element
    tag = el
    if struct is not None:
        if struct.radicals[i]:
            tag += "*" * struct.radicals[i]
        if any(struct.order(i, j) > 1 for j in R.adj[i]):
            tag += "="
    heavy = sorted(R.atoms[j].element for j in R.adj[i] if R.atoms[j].element != "H")
    nh = sum(1 for j in R.adj[i] if R.atoms[j].element == "H")
    return f"{tag}({''.join(heavy)}H{nh})"


def _active_atoms(sol) -> set:
    st = sol.r_struct
    R = sol.R
    if st is None:
        return set()
    return {i for i in range(R.n)
            if st.radicals[i] or any(st.order(i, j) > 1 for j in R.adj[i])}


def canonical_formed(sol) -> list[tuple[int, int]]:
    """The formed bonds, re-chosen among equally short atom maps.

    Minimum-edit maps are often tied, and the solver's pick is arbitrary, so
    one reaction could land in two template groups, or look like a step it is
    not. Among maps that give the same products, prefer

    1. new bonds that join different reactant molecules: CH2(S) + C2H4 ->
       propene is an insertion into C-H, not an H shift inside ethylene plus
       a C-C bond;
    2. new bonds on atoms with a radical or a pi bond: the radical O of HO2
       forms the C-O bond in HO2 + C=C -> RO2, as in the curly-arrow mechanism.

    One end of one formed bond moves at a time, to another atom of the same
    element, while the products stay the same and the preference improves.
    """
    from .mcd import _free
    R = sol.R
    owner = sol.r_owner
    multi = len(set(owner)) > 1
    active = _active_atoms(sol)
    target = _product_key(sol.P)
    formed = [tuple(sorted(e)) for e in sol.formed]
    base = R.copy()
    for i, j in sol.broken:
        base.remove_bond(i, j)
    by_el = defaultdict(list)
    for a in range(R.n):
        by_el[R.atoms[a].element].append(a)

    def score(fs):
        inter = sum(owner[a] != owner[b] for a, b in fs) if multi else 0
        return inter, sum((a in active) + (b in active) for a, b in fs)

    def valid(fs):
        M = base.copy()
        for a, b in fs:
            if a == b or M.has_bond(a, b) or _free(M, a) <= 0 or _free(M, b) <= 0:
                return False
            M.add_bond(a, b)
        return _product_key(M) == target

    best = score(formed)
    for _ in range(8):
        moved = False
        for idx, (i, j) in enumerate(formed):
            for end, other in ((i, j), (j, i)):
                for alt in by_el[R.atoms[end].element]:
                    if alt in (end, other):
                        continue
                    trial = formed[:idx] + [tuple(sorted((other, alt)))] + formed[idx + 1:]
                    sc = score(trial)
                    if sc > best and valid(trial):
                        formed, best, moved = trial, sc, True
                        break
                if moved:
                    break
            if moved:
                break
        if not moved:
            break
    return formed


def centre_signatures(sol) -> tuple[str, str]:
    """(element signature, environment signature) of the reaction centre.

    level 1: element pairs of the bonds broken and formed, "b:C-H f:H-O"
    level 2: + each centre atom with its radical/pi flags and neighbours,
             e.g. "C(CCH1) H(CH0) O*(H1)" for OH abstracting a tertiary H
    """
    R = sol.R
    formed = canonical_formed(sol)
    b = sorted(_pair(R, e) for e in sol.broken)
    f = sorted(_pair(R, e) for e in formed)
    lvl1 = "b:" + ",".join(b) + " f:" + ",".join(f)
    atoms = sorted({a for e in list(sol.broken) + formed for a in e})
    env = sorted(_atom_env(R, sol.r_struct, i) for i in atoms)
    return lvl1, lvl1 + " | " + " ".join(env)


def _product_key(M: Molecule) -> tuple:
    return tuple(sorted(sub.constitution_key() for sub, _ in M.split()))


def degeneracy(sol, limit: int = 20000) -> int:
    """Number of equivalent bond edits that give the same products.

    Edits are drawn from bonds with the same element pairs as the solved
    edit, so 2 for a secondary H of propane, 6 for a primary one, 2 for
    H + O2 -> HO2. Returns 1 when the count is not found within ``limit``.
    """
    from .mcd import _free
    R = sol.R
    target = _product_key(sol.P)
    nb, nf = len(sol.broken), len(sol.formed)
    want_b = Counter(_pair(R, e) for e in sol.broken)
    want_f = Counter(_pair(R, e) for e in sol.formed)
    bonds = [(i, j) for i, j, _ in R.bonds() if _pair(R, (i, j)) in want_b]
    count = tries = 0
    for broken in itertools.combinations(bonds, nb):
        if Counter(_pair(R, e) for e in broken) != want_b:
            continue
        M = R.copy()
        for i, j in broken:
            M.remove_bond(i, j)
        cand = [i for i in range(M.n) if _free(M, i) > 0]
        pairs = [p for p in itertools.combinations(cand, 2)
                 if not M.has_bond(*p) and _pair(R, p) in want_f]
        for formed in itertools.combinations(pairs, nf):
            tries += 1
            if tries > limit:
                return max(1, count)
            if Counter(_pair(R, e) for e in formed) != want_f:
                continue
            if len({a for e in formed for a in e}) < 2 * nf:
                continue
            P = M.copy()
            for i, j in formed:
                P.add_bond(i, j)
            if _product_key(P) == target:
                count += 1
    return max(1, count)


def annotate(rec: dict, max_total: int = 4) -> dict:
    """Solve one distinct reaction (exothermic direction) and describe its centre."""
    from .mcd import solve_reaction
    try:
        rs = [parse_smiles(s) for s in rec["r"]]
        ps = [parse_smiles(s) for s in rec["p"]]
        sol = solve_reaction(rs, ps, max_total=max_total)
    except Exception as exc:  # noqa: BLE001 - one bad structure must not stop the fit
        return {"cls": "error", "err": str(exc)[:80]}
    if sol.distance is None:
        return {"cls": sol.reaction_class}
    l1, l2 = centre_signatures(sol)
    return {
        "cls": sol.reaction_class,
        "d": sol.distance,
        "ring": ts_ring_size(sol.R, sol.r_owner, canonical_formed(sol)),
        "c1": l1, "c2": l2,
        "deg": degeneracy(sol),
        "spin_ok": sol.spin_allowed,
    }


def _annotate_chunk(recs):
    from . import mcd
    mcd.MAX_LEVEL_STATES = 30_000          # 8 workers share the machine's memory
    out = []
    for i, rec in enumerate(recs):
        if i and i % 400 == 0:
            mcd.reset_search_state()
        out.append((rec["key"], annotate(rec)))
    return out


def annotate_all(reactions: list[dict], workers: int = 8, verbose: bool = False) -> None:
    """Annotate every distinct reaction in place, in parallel."""
    from multiprocessing import Pool
    # reactions sharing a large species go to the same chunk, so its
    # bond-deletion levels are built once
    order = sorted(reactions, key=lambda r: max(rec_len(s) for s in r["r"] + r["p"]))
    chunks = [order[i:i + 200] for i in range(0, len(order), 200)]
    by_key = {r["key"]: r for r in reactions}
    done = 0
    with Pool(workers) as pool:
        for res in pool.imap_unordered(_annotate_chunk, chunks):
            for key, ann in res:
                by_key[key].update(ann)
            done += len(res)
            if verbose and done % 2000 < 200:
                print(f"  annotated {done}/{len(reactions)}", flush=True)


def rec_len(smiles: str) -> int:
    return sum(c.isupper() for c in smiles)


# ====================================================================
# Fit: hierarchical Evans-Polanyi rules
# ====================================================================

MIN_OWN_SLOPE = 20       # reactions needed to fit a group's own slope
MIN_DH_SPREAD = 5.0      # kcal/mol of dH spread needed for a slope
SHRINK = 5.0             # pseudo-count pulling a group toward its parent
MIN_USE = 3              # reactions needed before a group is used at all


def internal_rearrangement(molecularity: int, ring) -> bool:
    """A bimolecular step that also forms a bond inside one reactant.

    No elementary step does this. In the corpus (1,944 of 26,466 reactions)
    it marks lumped steps (O + styrene -> phenylacetaldehyde) and isomer
    mismatches in SMILES.txt (sec-butyl + O2 -> n-butylperoxy, n-butyl + OH ->
    2-butanol), which the solver can only connect with an extra 1,2-shift.
    """
    return molecularity >= 2 and ring is not None


def usable(rec: dict) -> bool:
    cls = rec.get("cls", "")
    return ("d" in rec and cls not in ("error", "unbalanced") and not cls.startswith("complex")
            and not internal_rearrangement(len(rec["r"]), rec.get("ring"))
            and -20 < rec["ea"] < 120 and -10 < rec["lk"] < 20)


def ring_tag(ring) -> str:
    if ring is None:
        return "-"
    return str(ring) if ring <= 8 else "9+"


def active_centres(c2: str) -> int:
    """Centre atoms with a radical or a pi bond, read from the environment signature.

    Substitutions and rearrangements in the corpus all pass through a pi bond
    or a radical at the attacked atom (ipso addition-elimination, vinyl
    migration, chemically activated radical + radical). A centre with only the
    attacking radical active (SH2 at a saturated carbon) is a different
    population, with no precedent in the corpus.
    """
    env = c2.split(" | ", 1)[1] if " | " in c2 else ""
    return sum(1 for tok in env.split() if any(ch in tok.split("(")[0] for ch in "*="))


def active_tags(c2: str) -> str:
    """Element and flag of each radical or pi centre atom, e.g. "C* O=" ."""
    env = c2.split(" | ", 1)[1] if " | " in c2 else ""
    tags = sorted(tok.split("(")[0] for tok in env.split() if any(ch in tok.split("(")[0] for ch in "*="))
    return " ".join(tags) or "none"


def group_keys(cls: str, ring, c1: str, c2: str) -> list[str]:
    """Keys from general to specific.

    0  class + ring size + number of radical/pi centre atoms
    1  + elements of the bonds broken and formed, and which centre atoms carry
       the radical or pi bond (RO2 -> RO + aldehyde, radical on O, is not
       CH2CH2OOH -> CH2O + CH2OH, radical on C, though both break C-C and O-O)
    2  + every centre atom with its neighbours
    """
    g0 = f"{cls} | ring {ring_tag(ring)} | active {active_centres(c2)}"
    return [g0, f"{g0} || {c1} act:{active_tags(c2)}", f"{g0} || {c2}"]


def log_a_site(rec: dict) -> float:
    return rec["lk"] + rec["ea"] / (R_KCAL * T_REF * LN10) - math.log10(rec.get("deg") or 1)


def _huber_line(xs, ys, delta=3.0, iters=30):
    """Robust (E0, alpha) for y = E0 + alpha x by iteratively reweighted least squares."""
    w = [1.0] * len(xs)
    b0 = a = 0.0
    for _ in range(iters):
        sw = sum(w)
        mx = sum(wi * x for wi, x in zip(w, xs)) / sw
        my = sum(wi * y for wi, y in zip(w, ys)) / sw
        sxx = sum(wi * (x - mx) ** 2 for wi, x in zip(w, xs))
        if sxx <= 0:
            break
        a = sum(wi * (x - mx) * (y - my) for wi, x, y in zip(w, xs, ys)) / sxx
        a = min(1.0, max(0.0, a))
        b0 = my - a * mx
        w = [1.0 if abs(y - b0 - a * x) <= delta else delta / abs(y - b0 - a * x)
             for x, y in zip(xs, ys)]
    return b0, a


def fit_rules(reactions: list[dict]) -> dict:
    """Rules for every group at every level, each shrunk toward its parent."""
    data = [r for r in reactions if usable(r)]
    groups: list[dict[str, list]] = [defaultdict(list) for _ in range(3)]
    for r in data:
        for lvl, k in enumerate(group_keys(r["cls"], r.get("ring"), r["c1"], r["c2"])):
            groups[lvl][k].append(r)

    def describe(rs, parent):
        xs = [r["dh298"] for r in rs]
        ys = [r["ea"] for r in rs]
        la = [log_a_site(r) for r in rs]
        n = len(rs)
        if n >= MIN_OWN_SLOPE and max(xs) - min(xs) >= MIN_DH_SPREAD:
            e0, alpha = _huber_line(xs, ys)
            own_slope = True
        else:
            alpha = parent["alpha"]
            e0 = statistics.median(y - alpha * x for x, y in zip(xs, ys))
            own_slope = False
        la_med = statistics.median(la)
        wt = n / (n + SHRINK)
        e0 = wt * e0 + (1 - wt) * parent["e0"]
        la_med = wt * la_med + (1 - wt) * parent["log_a"]
        resid = [abs(y - (e0 + alpha * x)) for x, y in zip(xs, ys)]
        return {"n": n, "e0": round(e0, 3), "alpha": round(alpha, 4), "log_a": round(la_med, 3),
                "own_slope": own_slope, "mae": round(statistics.mean(resid), 3)}

    e0, alpha = _huber_line([r["dh298"] for r in data], [r["ea"] for r in data])
    top = {"n": len(data), "e0": e0, "alpha": alpha,
           "log_a": statistics.median(log_a_site(r) for r in data), "own_slope": True}
    # unimolecular and bimolecular A factors have different units: the
    # top-level parent of each group is its molecularity, not one number
    mol_top = {}
    for m in (1, 2):
        rs = [r for r in data if len(r["r"]) == m]
        if rs:
            mol_top[m] = describe(rs, top)
    rules = {}
    for lvl in range(3):
        for k, rs in groups[lvl].items():
            if lvl == 0:
                parent = mol_top.get(len(rs[0]["r"]), top)
            else:
                r0 = rs[0]
                parent = rules[group_keys(r0["cls"], r0.get("ring"), r0["c1"], r0["c2"])[lvl - 1]]
            rules[k] = describe(rs, parent)
    # groups below MIN_USE are never looked up (their parent answers)
    rules = {k: v for k, v in rules.items() if v["n"] >= MIN_USE}
    return {"t_ref": T_REF, "n_reactions": len(data),
            "molecularity": {str(m): v for m, v in mol_top.items()}, "rules": rules}


MIN_LEVEL = 1             # a rate needs precedent at least at the reaction-centre level
MAX_GROUP_MAE = 6.0       # kcal/mol: a group whose members disagree more is not a rule


def lookup(rules: dict, cls: str, ring, c1: str, c2: str, molecularity: int):
    """(rule, key) of the most specific group with at least MIN_USE reactions.

    (None, reason) when the reaction centre (level 1: bonds broken and formed,
    radical and pi sites) has no precedent in the corpus. The rules then say
    nothing, rather than lend a class-average rate to chemistry no mechanism
    contains: OH + C3H8 -> CH3 + C2H5OH has the class "CH3 transfer", but
    every CH3 transfer in the corpus attacks a pi bond or a radical.
    """
    if str(molecularity) not in rules["molecularity"]:
        return None, "no rule: 3 or more species on one side"
    if internal_rearrangement(molecularity, ring):
        return None, "not elementary: a bimolecular step that also forms a bond inside one reactant"
    keys = group_keys(cls, ring, c1, c2)
    found = []
    for lvl, k in enumerate(keys):
        r = rules["rules"].get(k)
        if r is None or r["n"] < MIN_USE:
            break
        if lvl >= MIN_LEVEL:
            found.append((r, k))
    if not found:
        return None, "no precedent in the corpus: " + keys[MIN_LEVEL]
    # the most specific group whose members agree; a small noisy child
    # gives way to its consistent parent
    for r, k in reversed(found):
        if r.get("mae", 0) <= MAX_GROUP_MAE:
            return r, k
    r, k = found[-1]
    return None, (f"no consistent precedent: the {r['n']} corpus reactions of {k} "
                  f"disagree by {r['mae']:.0f} kcal/mol on average")


def predict_exo(rules: dict, cls, ring, c1, c2, molecularity, dh298, deg=1):
    """(Ea_eff kcal/mol, log10 k at T_REF, rule key) in the exothermic direction.

    (None, None, reason) when no rule applies: 3 or more species on one side
    (the rules were fitted on steps with at most 2), or no precedent.
    """
    rule, key = lookup(rules, cls, ring, c1, c2, molecularity)
    if rule is None:
        return None, None, key
    ea = rule["e0"] + rule["alpha"] * dh298
    lk = rule["log_a"] + math.log10(deg or 1) - ea / (R_KCAL * T_REF * LN10)
    return ea, lk, key


def save_rules(rules: dict, path: str = RULES_FILE) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(rules, fh, indent=0, sort_keys=True)


def load_rules(path: str = RULES_FILE) -> dict | None:
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


# ====================================================================
# Exact corpus rates
# ====================================================================

CORPUS_FILE = os.path.join(os.path.dirname(__file__), "data", "corpus_rates.json.gz")


def corpus_table(reactions: list[dict]) -> dict:
    """{reaction key (exothermic direction): [log10 k, Ea_eff, dH(T), dS(T), dnu, models, spread]}.

    Only reactions the rules also accept: a lumped step or an isomer mismatch
    is not a rate to hand back for an elementary channel.
    """
    return {r["key"]: [r["lk"], r["ea"], r["dhT"], r["dsT"], r["dnu"], r["n_models"], r["lk_spread"]]
            for r in reactions if usable(r)}


def save_corpus_table(table: dict, path: str = CORPUS_FILE) -> None:
    import gzip
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        json.dump({"t_ref": T_REF, "reactions": table}, fh, separators=(",", ":"))


def load_corpus_table(path: str = CORPUS_FILE) -> dict | None:
    import gzip
    if not os.path.exists(path):
        return None
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)["reactions"]


def corpus_rate(table: dict, reactants: list[Molecule], products: list[Molecule]):
    """(log10 k, Ea_eff, models, spread) from the reactants' side at T_REF, or None.

    The corpus stores the exothermic direction; the other direction is
    converted with the corpus's own Kc, as in the fit.
    """
    fwd = reaction_key(reactants, products)
    row = table.get(fwd)
    if row is not None:
        lk, ea, _dh, _ds, _dnu, n, spread = row
        return lk, ea, n, spread
    row = table.get(reaction_key(products, reactants))
    if row is None:
        return None
    lk, ea, dhT, dsT, dnu, n, spread = row
    rec = {"dhT": dhT, "dsT": dsT, "dnu": dnu}
    return lk - log_kc_exo(rec), ea - (dhT - dnu * R_KCAL * T_REF), n, spread


# ====================================================================
# Validation
# ====================================================================

def log_kc_exo(rec: dict) -> float:
    """log10 Kc at T_REF of a record's exothermic direction, Kc in (mol/cm3)^dnu."""
    return ((rec["dsT"] / 1000 / R_KCAL - rec["dhT"] / (R_KCAL * T_REF)) / LN10
            + rec["dnu"] * math.log10(C0_REF))


def cross_validate(reactions: list[dict], k: int = 5, seed: int = 0) -> dict:
    """k-fold test of the rules on held-out reactions.

    * rate: |error| of Ea_eff and log10 k at T_REF, using the class level
      only, + centre elements, + centre environments (the full rules); and
      two baselines without dH (global and class median Ea). Split twice: by
      reaction (a new molecule whose template may be known) and by centre
      environment (a template never seen in training).
    * branching: for reactants with two or more channels in the corpus and a
      clear winner (> 0.3 decades), how often the fastest channel is ranked
      first, by the rules and by reaction enthalpy alone. Channels are seen
      from both sides of each reaction, converted with the corpus's own Kc.
    """
    import random
    data = [r for r in reactions if usable(r)]

    def split(by):
        keys = sorted({by(r) for r in data})
        random.Random(seed).shuffle(keys)
        f = {kk: i % k for i, kk in enumerate(keys)}
        return [f[by(r)] for r in data]

    def run(fold_of):
        errs = defaultdict(list)
        pred = {}
        for i in range(k):
            train = [r for r, f in zip(data, fold_of) if f != i]
            rules = fit_rules(train)
            gm = statistics.median(r["ea"] for r in train)
            by_cls = defaultdict(list)
            for r in train:
                by_cls[r["cls"]].append(r["ea"])
            cm = {c: statistics.median(v) for c, v in by_cls.items()}
            for r, f in zip(data, fold_of):
                if f != i:
                    continue
                errs["global median Ea"].append((abs(gm - r["ea"]), None))
                errs["class median Ea"].append((abs(cm.get(r["cls"], gm) - r["ea"]), None))
                keys = group_keys(r["cls"], r.get("ring"), r["c1"], r["c2"])
                g0 = rules["rules"].get(keys[0])
                found = [g0 if g0 is not None and g0["n"] >= MIN_USE else None]
                for kk in keys[1:]:
                    g = rules["rules"].get(kk)
                    found.append(g if found[-1] is not None and g is not None and g["n"] >= MIN_USE
                                 else None)
                deepest, _ = lookup(rules, r["cls"], r.get("ring"), r["c1"], r["c2"], len(r["r"]))
                for name, rule in (("class level only", found[0]),
                                   ("centre level", found[1]),
                                   ("rules (as used by predict)", deepest)):
                    if rule is None:
                        errs[name].append(None)
                        continue
                    ea = rule["e0"] + rule["alpha"] * r["dh298"]
                    lk = rule["log_a"] + math.log10(r.get("deg") or 1) - ea / (R_KCAL * T_REF * LN10)
                    errs[name].append((abs(ea - r["ea"]), abs(lk - r["lk"])))
                    if rule is deepest:
                        pred[r["key"]] = lk
        out = {}
        for name, v in errs.items():
            got = [x for x in v if x is not None]
            lks = [b for _, b in got if b is not None]
            out[name] = {"coverage": round(len(got) / len(v), 4),
                         "ea_mae": round(statistics.mean(a for a, _ in got), 2),
                         "ea_median": round(statistics.median(a for a, _ in got), 2),
                         "logk_mae": round(statistics.mean(lks), 2) if lks else None,
                         "logk_median": round(statistics.median(lks), 2) if lks else None}
        return out, pred

    by_reaction, pred = run(split(lambda r: r["key"]))
    by_template, _ = run(split(lambda r: r["c2"]))

    # a channel with no rule (no precedent at the centre level) can never be
    # ranked first by the rules: it counts against them, not as left out
    sets = defaultdict(list)
    for r in data:
        lhs, rhs = r["key"].split(" > ")
        lkc = log_kc_exo(r)
        p = pred.get(r["key"], -1e9)
        sets[lhs].append((r["lk"], p, r["dh298"]))
        sets[rhs].append((r["lk"] - lkc, p - lkc, -r["dh298"]))
    branching = {}
    for tag in ("unimolecular", "bimolecular", "all"):
        n = top_rules = top_dh = pairs = pr = ph = 0
        for S, ch in sets.items():
            if len(ch) < 2 or (tag != "all" and (" + " in S) != (tag == "bimolecular")):
                continue
            true = sorted(c[0] for c in ch)
            if true[-1] - true[-2] < 0.3:
                continue
            n += 1
            t = max(range(len(ch)), key=lambda i: ch[i][0])
            top_rules += max(range(len(ch)), key=lambda i: ch[i][1]) == t
            top_dh += min(range(len(ch)), key=lambda i: ch[i][2]) == t
            for a, b in itertools.combinations(ch, 2):
                if abs(a[0] - b[0]) < 0.5:
                    continue
                pairs += 1
                pr += (a[1] > b[1]) == (a[0] > b[0])
                ph += (a[2] < b[2]) == (a[0] > b[0])
        if n:
            branching[tag] = {"reactant_sets": n, "top1_rules": round(top_rules / n, 3),
                              "top1_dH": round(top_dh / n, 3), "pairs": pairs,
                              "pairs_rules": round(pr / max(1, pairs), 3),
                              "pairs_dH": round(ph / max(1, pairs), 3)}
    return {"n_reactions": len(data), "by_reaction": by_reaction,
            "by_template": by_template, "branching": branching}


def validation_text(v: dict) -> str:
    lines = [f"{v['n_reactions']} reactions, 5-fold cross-validation, k at {T_REF:.0f} K"]
    for split, title in (("by_reaction", "held out by reaction"),
                         ("by_template", "held out by centre environment (template never seen)")):
        lines.append(f"  {title}")
        for name, m in v[split].items():
            lk = "" if m["logk_mae"] is None else \
                f"   log10 k MAE {m['logk_mae']:.2f}, median {m['logk_median']:.2f}"
            lines.append(f"    {name:<24} coverage {m['coverage']:6.1%}   Ea MAE {m['ea_mae']:5.2f}, "
                         f"median {m['ea_median']:5.2f} kcal/mol{lk}")
    lines.append("  fastest channel ranked first (rules vs reaction enthalpy alone)")
    for tag, b in v["branching"].items():
        lines.append(f"    {tag:<13} {b['reactant_sets']:5} reactant sets: {b['top1_rules']:.0%} vs "
                     f"{b['top1_dH']:.0%};  {b['pairs']} channel pairs ordered: "
                     f"{b['pairs_rules']:.0%} vs {b['pairs_dH']:.0%}")
    return "\n".join(lines)
