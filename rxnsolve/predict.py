"""Forward prediction: from reactants alone, which bonds break and form, and how fast.

1. Enumerate every edit of at most ``max_break`` sigma bonds broken and
   ``max_form`` formed. A new bond i-j needs one electron from each end
   (neutral gas phase, homolytic), from
     * an unpaired electron on the atom (a radical site),
     * a bond to the atom broken in the same step, or
     * a pi bond on the atom (its partner atom becomes the radical),
   and a free valence on both atoms.
2. Keep product sets with a valid Lewis structure and a plausible structure
   (ylides and other multi-penalty structures are dropped).
3. Reaction enthalpy and entropy from the thermo library (median), else group
   additivity; spin conservation by Wigner's rule.
4. Rate at 1000 K from the barrier rules (``barriers.py``): the step is
   solved in its exothermic direction, its class, transition-state ring size,
   reaction centre and degeneracy pick the rule, and
       Ea = E0 + alpha * dH,   k = degeneracy * A_site * exp(-Ea / RT).
   A step that runs uphill from the reactants gets the rate of its reverse
   divided by the equilibrium constant.
"""

from __future__ import annotations

import itertools
import math
from collections import defaultdict
from dataclasses import dataclass, field

from .barriers import (C0_REF, LN10, R_KCAL, T_REF, canonical_formed, centre_signatures, corpus_rate,
                       degeneracy, load_corpus_table, load_rules, predict_exo, species_spin, ts_ring_size)
from .isomers import plausibility
from .lewis import has_lewis
from .mcd import _free, coupled_multiplicities, lewis_set, solve_reaction
from .molecule import Molecule
from .smiles import canonical_smiles, parse_smiles

MIN_PLAUSIBILITY = -4.5   # carbenes (-4) and CO (-3) stay; ylides (-6) go


@dataclass
class Channel:
    products: list[Molecule]
    smiles: str
    dh298: float                  # kcal/mol, from the reactants
    ds298: float                  # cal/mol/K, from the reactants
    thermo_source: str            # "lib", "GA", "GA/lib"; "none" in it means dH298 is NaN
    reaction_class: str = ""      # in the exothermic direction
    uphill: bool = False          # endothermic from the reactants
    ring: int | None = None
    degeneracy: int = 1
    ea: float | None = None       # kcal/mol, from the reactants
    log_k: float | None = None    # log10 k at T_REF from the reactants
    rule: str = ""                # rule group used, or "corpus (N models)"
    rule_log_k: float | None = None   # the rules' estimate, also when the corpus rate is used
    source: str = ""              # "corpus N" (exact reaction in N mechanisms), "rule" or ""
    spin_allowed: bool = True
    notes: list[str] = field(default_factory=list)
    branching: float = 0.0


_THERMO = []


def _thermo():
    if not _THERMO:
        from .thermo import default_model
        _THERMO.append(default_model())
    return _THERMO[0]


def multiplicity(mol: Molecule) -> int:
    """The spin used everywhere in prediction; the corpus is keyed the same way."""
    return species_spin(mol)


def _set_spin(mol: Molecule) -> Molecule:
    mol.multiplicity = species_spin(mol)
    return mol


_LIBRARY = {}
_RECORD_SPIN: dict[str, int | None] = {}


def _library_rows(key: str) -> list[tuple[str, float, float]]:
    """(SMILES, H298, S298) of every library record with this constitution."""
    if "rows" not in _LIBRARY:
        from .thermo import load_library
        rows = defaultdict(list)
        for r in (load_library() or {}).get("records", ()):
            rows[r["key"]].append((r["smiles"], r["h298"], r["s298"]))
        _LIBRARY["rows"] = rows
    return _LIBRARY["rows"].get(key, [])


def _record_spin(smiles: str) -> int | None:
    if smiles not in _RECORD_SPIN:
        try:
            _RECORD_SPIN[smiles] = species_spin(parse_smiles(smiles))
        except Exception:  # noqa: BLE001 - a bad library SMILES is not a match
            _RECORD_SPIN[smiles] = None
    return _RECORD_SPIN[smiles]


def electron_deficient(mol: Molecule) -> bool:
    """True when an atom other than H is 2 or more electrons short of its octet.

    That is a carbene or nitrene centre, singlet or triplet, or a bare atom
    such as O. Group additivity has no values for such a centre bonded to other
    heavy atoms: the library holds only CH2, CH, C, NH, N, O and a few
    halocarbenes, so their group values do not carry over.
    """
    from .lewis import _shell_target
    s = lewis_set(mol)[0]
    return any(mol.atoms[i].element != "H" and
               _shell_target(mol.atoms[i].element)
               - 2 * s.bond_sum(i, mol) - 2 * s.lone_pairs[i] - s.radicals[i] >= 2
               for i in range(mol.n))


def species_thermo(mol: Molecule) -> tuple[float, float, str]:
    """(H298 kcal/mol, S298 cal/mol/K, source) of one species.

    The library median over records with the same structure and the same spin
    (singlet CH2 is about 9 kcal/mol above triplet CH2, singlet O2 about 23
    above triplet O2). Otherwise group additivity. Otherwise, for a carbene or
    nitrene centre that the library does not contain, no value (NaN, source
    "none").
    """
    tm = _thermo()
    if tm is None:
        raise RuntimeError("no thermochemistry available (data/group_additivity.json missing)")
    spin = multiplicity(mol)
    vals = [(h, s) for smi, h, s in _library_rows(mol.constitution_key()) if _record_spin(smi) == spin]
    if vals:
        hs = sorted(v[0] for v in vals)
        ss = sorted(v[1] for v in vals)
        return hs[len(hs) // 2], ss[len(ss) // 2], "lib"
    if electron_deficient(mol):
        return float("nan"), float("nan"), "none"
    h = tm.ga.predict(mol)
    s = tm.scp.predict(mol, spin)[0] if tm.scp is not None else float("nan")
    return h, s, "GA"


def _electron_sources(mols: list[Molecule]) -> tuple[set, set]:
    rad, pi, off = set(), set(), 0
    for m in mols:
        s = lewis_set(m)[0]
        for i in range(m.n):
            if s.radicals[i]:
                rad.add(i + off)
            if any(s.order(i, j) > 1 for j in m.adj[i]):
                pi.add(i + off)
        off += m.n
    return rad, pi


def _carbene_centres(mols: list[Molecule]) -> set:
    """Singlet carbene or nitrene atoms: no unpaired electron, a lone pair, 2 electrons short."""
    from .lewis import _shell_target
    out, off = set(), 0
    for m in mols:
        s = lewis_set(m)[0]
        for i in range(m.n):
            el = m.atoms[i].element
            if el == "H" or s.radicals[i] or s.lone_pairs[i] < 1:
                continue
            if _shell_target(el) - 2 * s.bond_sum(i, m) - 2 * s.lone_pairs[i] == 2:
                out.add(i + off)
        off += m.n
    return out


def enumerate_products(reactants: list[Molecule], max_break: int = 1, max_form: int = 1):
    """Distinct product sets reachable by one elementary edit, with the edit size.

    Homolytic edits follow the electron rule (module docstring). A singlet
    carbene or nitrene also has its two closed-shell steps, which form two
    bonds at once: insertion into a sigma bond (CH2(S) + CH4 -> C2H6) and
    addition across a pi bond (CH2(S) + C2H4 -> cyclopropane). Its lone pair
    and empty orbital take both electrons of the bond it attacks.
    """
    R, _ = Molecule.union(reactants)
    rad, pi = _electron_sources(reactants)
    bonds = [(i, j) for i, j, _ in R.bonds()]
    start = tuple(sorted(m.constitution_key() for m in reactants))
    seen = {}

    def add(P, edits):
        prods = [sub for sub, _ in P.split()]
        key = tuple(sorted(p.constitution_key() for p in prods))
        if key == start or key in seen:
            return
        for p in prods:
            for a in p.atoms:
                a.charge = 0
                a.radicals = 0
            p.multiplicity = None
            _set_spin(p)
        seen[key] = (prods, edits) if all(has_lewis(p) for p in prods) else None

    for nb in range(max_break + 1):
        for broken in itertools.combinations(bonds, nb):
            M = R.copy()
            for i, j in broken:
                M.remove_bond(i, j)
            source = rad | pi | {a for e in broken for a in e}
            cand = [i for i in range(M.n) if i in source and _free(M, i) > 0]
            pairs = [p for p in itertools.combinations(cand, 2)
                     if not M.has_bond(*p) and p not in broken]
            for nf in range(max_form + 1):
                if nb + nf == 0:
                    continue
                for formed in itertools.combinations(pairs, nf):
                    P = M.copy()
                    for i, j in formed:
                        P.add_bond(i, j)
                    add(P, nb + nf)

    for c in _carbene_centres(reactants):
        if _free(R, c) < 2:
            continue
        for a, b in bonds:
            if c in (a, b) or R.has_bond(c, a) or R.has_bond(c, b):
                continue
            P = R.copy()                       # insertion into a-b
            P.remove_bond(a, b)
            P.add_bond(c, a)
            P.add_bond(c, b)
            add(P, 3)
            if a in pi and b in pi and _free(R, a) > 0 and _free(R, b) > 0:
                P = R.copy()                   # addition across the pi bond a=b
                P.add_bond(c, a)
                P.add_bond(c, b)
                add(P, 2)
    return [v for v in seen.values() if v is not None]


_CORPUS = []


def _corpus():
    if not _CORPUS:
        _CORPUS.append(load_corpus_table())
    return _CORPUS[0]


def _charge_separated(mol: Molecule) -> bool:
    return any(lewis_set(mol)[0].charges)


def predict(reactants, max_break: int = 1, max_form: int = 1, rules: dict | None = None,
            min_plausibility: float = MIN_PLAUSIBILITY, corpus: dict | None = None) -> list[Channel]:
    """Elementary channels open to ``reactants`` (SMILES or Molecules), fastest first.

    The rate of a channel is the corpus median when that exact reaction is in
    the corpus (any number of mechanisms), otherwise the barrier rules.
    """
    mols = [_set_spin(parse_smiles(r) if isinstance(r, str) else r) for r in reactants]
    rules = rules or load_rules()
    corpus = corpus if corpus is not None else _corpus()
    tm = _thermo()
    thr = [species_thermo(m) for m in mols]
    h_r, s_r = sum(t[0] for t in thr), sum(t[1] for t in thr)
    mult_r = [multiplicity(m) for m in mols]
    out = []
    for prods, edits in enumerate_products(mols, max_break, max_form):
        worst = min(plausibility(p)[0] for p in prods)
        if worst < min_plausibility:
            continue
        # a charge-separated structure (C=[O+][O-]) is kept only when some
        # mechanism contains it: CO, NO2, N2O and O3 stay, carbonyl oxides go
        if tm is not None and tm.by_key and any(
                _charge_separated(p) and p.constitution_key() not in tm.by_key for p in prods):
            continue
        tp = [species_thermo(p) for p in prods]
        dh = sum(t[0] for t in tp) - h_r
        ds = sum(t[1] for t in tp) - s_r
        src = "/".join(sorted({t[2] for t in tp + thr}))
        ch = Channel(prods, " + ".join(canonical_smiles(p) for p in prods), dh, ds, src)
        no_thermo = not math.isfinite(dh)
        ch.spin_allowed = bool(coupled_multiplicities(mult_r) &
                               coupled_multiplicities([multiplicity(p) for p in prods]))
        notes = []
        if worst < 0:
            notes += [n for p in prods for n in plausibility(p)[1]]
        if not ch.spin_allowed:
            notes.append("spin-forbidden")
        # solve and look up the rule in the exothermic direction, as fitted
        ch.uphill = dh > 0
        exo_r, exo_p = (prods, mols) if ch.uphill else (mols, prods)
        dh_exo = -abs(dh)
        sol = solve_reaction(exo_r, exo_p, max_total=edits + 1)
        ch.reaction_class = sol.reaction_class
        why = "not solved"
        if no_thermo:
            # without dH the rule (Ea = E0 + alpha dH) and its direction are unknown
            why = ("no thermochemistry: a carbene or nitrene centre that the library "
                   "does not contain (group additivity has no values for it)")
        elif sol.distance is not None:
            ch.ring = ts_ring_size(sol.R, sol.r_owner, canonical_formed(sol))
            ch.degeneracy = degeneracy(sol)
            c1, c2 = centre_signatures(sol)
            if rules is not None:
                ea, lk, key = predict_exo(rules, sol.reaction_class, ch.ring, c1, c2,
                                          len(exo_r), dh_exo, ch.degeneracy)
                if ea is not None and ch.uphill:
                    # reverse of the exothermic step: k = k_exo / Kc_exo, Ea = Ea_exo + dU
                    dnu = len(exo_p) - len(exo_r)
                    log_kc = ((-ds / 1000.0) / R_KCAL - dh_exo / (R_KCAL * T_REF)) / LN10 \
                        + dnu * math.log10(C0_REF)
                    lk -= log_kc
                    ea -= dh_exo - dnu * R_KCAL * T_REF
                if ea is None:
                    why = key
                else:
                    ch.ea, ch.log_k, ch.rule, ch.rule_log_k, ch.source = ea, lk, key, lk, "rule"
        exact = corpus_rate(corpus, mols, prods) if corpus else None
        if exact is not None:
            lk, ea, n, spread = exact
            ch.log_k, ch.ea = lk, ea
            ch.rule = f"corpus ({n} models)"
            ch.source = f"corpus {n}"
            if ch.rule_log_k is not None:
                notes.append(f"rules give {ch.rule_log_k:.2f}")
        elif ch.log_k is None:
            notes.insert(0, why)
        ch.notes = notes
        out.append(ch)
    allowed = [c for c in out if c.spin_allowed and c.log_k is not None]
    if allowed:
        top = max(c.log_k for c in allowed)
        total = sum(10 ** (c.log_k - top) for c in allowed)
        for c in allowed:
            c.branching = 10 ** (c.log_k - top) / total
    return sorted(out, key=lambda c: (not c.spin_allowed, -(c.log_k if c.log_k is not None else -99),
                                      c.dh298 if math.isfinite(c.dh298) else 999.0))


def channel_table(chs: list[Channel], top: int | None = None) -> str:
    rows = [f"{'log10 k':>8} {'branch':>7} {'Ea':>6} {'dH298':>7}  {'class':<36} {'ring':>4} {'deg':>3}  "
            f"{'source':<11} products"]
    for c in chs[:top]:
        lk = "-" if c.log_k is None else f"{c.log_k:8.2f}"
        ea = "-" if c.ea is None else f"{c.ea:6.1f}"
        br = f"{c.branching:7.1%}" if c.branching >= 0.0005 else f"{'<0.1%':>7}"
        note = f"   [{'; '.join(c.notes)}]" if c.notes else ""
        dh = f"{c.dh298:7.1f}" if math.isfinite(c.dh298) else f"{'-':>7}"
        rows.append(f"{lk:>8} {br} {ea:>6} {dh}  {c.reaction_class[:36]:<36} "
                    f"{c.ring or '-':>4} {c.degeneracy:>3}  {c.source or '-':<11} {c.smiles}{note}")
    return "\n".join(rows)
