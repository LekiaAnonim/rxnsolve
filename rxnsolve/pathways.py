"""What makes and destroys a target species, which bonds decide it, and what moves it.

For a mechanism, a fuel and one or more target species (NO, N2O, CO, ...),
this runs a perfectly stirred reactor and reports four things.

1. Scan. The target's mole fraction, the fuel left and the temperature over
   equivalence ratio and pressure, next to the HP equilibrium value. A target
   far above equilibrium is made by kinetics and can be steered.
2. Budget. The reactions that make and destroy each target, as fractions of
   its total production and destruction.
3. Fate and bonds. Where the atoms of the fuel end up (fuel N in N2, NO, N2O,
   NH3), and which reactions form and break each type of bond between atoms
   (N-O, N-N). An atom's fate is decided where it forms its bond to a partner:
   NH + OH -> HNO + H forms an N-O bond (the route to NO), NH + NO -> N2O + H
   forms an N-N bond (the route to N2 or N2O). The bonds broken and formed come
   from the minimum-chemical-distance atom map of each reaction (mcd.py); the
   rates come from Cantera. A bond here is a connection between two atoms; a
   change of bond order alone is not counted.
4. Sensitivity. Each target's change when one rate constant is doubled, and
   when one species' enthalpy of formation is raised by 1 kcal/mol. The
   second shows how much the model's thermochemistry, rather than its rates,
   decides the target.

With a lean stage (``lean``) the first reactor is rich. Oxidizer is added to
its outlet until the whole mixture has the lean equivalence ratio, and the
mixture burns out in a second adiabatic stirred reactor. This is the
rich-then-lean staging used for fuels that carry nitrogen. The report then
gives the budgets, fates and bond fluxes of each stage, and the sensitivities
of the lean stage's outlet.

Structures come from a NAME SMILES file, else from the name table (names.py:
NO, N2O, NH2, HNO, ...). A species without a structure leaves its reactions
out of the bond accounting only.

Needs Cantera. The rest of rxnsolve does not.
"""

from __future__ import annotations

import os
import tempfile
from collections import Counter, defaultdict

from .mcd import solve_reaction
from .molecule import Molecule

KCAL_IN_K = 4184.0 / 8.314462618      # 1 kcal/mol divided by R, in K
BURNING_MARGIN = 300.0                # K above the inlet: a steady state below this has blown out
DEFAULT_OXIDIZER = "O2:1, N2:3.76"
MIN_SHARE = 0.001                     # reactions below 0.1% of a budget or bond flux are not listed


def _ct():
    try:
        import cantera as ct
    except ImportError as e:  # pragma: no cover - depends on the environment
        raise RuntimeError("pathways needs Cantera (pip install cantera)") from e
    return ct


def load_mechanism(path: str, thermo: str | None = None):
    """A Cantera Solution from YAML, or from CHEMKIN converted with ck2yaml."""
    ct = _ct()
    if path.lower().endswith((".yaml", ".yml")):
        return ct.Solution(path)
    from cantera import ck2yaml
    out = os.path.join(tempfile.mkdtemp(prefix="rxnsolve_"), "mechanism.yaml")
    try:
        ck2yaml.Parser.convert_mech(path, thermo_file=thermo, out_name=out, quiet=True, permissive=True)
    except BaseException as e:  # noqa: BLE001 - ck2yaml raises SystemExit/InputError with a long log
        hint = "" if thermo else " (if its thermo is in a separate file, pass --thermo)"
        raise RuntimeError(f"could not convert {os.path.basename(path)} with ck2yaml{hint}: "
                           f"{str(e).strip().splitlines()[-1] if str(e).strip() else type(e).__name__}") from None
    return ct.Solution(out)


def parse_composition(text: str) -> dict[str, float]:
    """'NH3' or 'NH3:0.7, H2:0.3' -> {name: amount}."""
    out = {}
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        name, _, amount = part.partition(":")
        out[name.strip()] = float(amount) if amount.strip() else 1.0
    return out


# ====================================================================
# Structures and bond edits
# ====================================================================

def species_structures(gas, smiles_file: str | None = None) -> tuple[dict, dict, list]:
    """(name -> Molecule, name -> 'file' or 'name table', names without a structure).

    A structure whose formula differs from the mechanism's composition is not used.
    """
    from .chemkin import read_known_smiles
    from .names import alias_structure
    from .smiles import parse_smiles
    given = read_known_smiles(smiles_file) if smiles_file else {}
    out, source, missing = {}, {}, []
    for sp in gas.species():
        comp = Counter({el: round(n) for el, n in sp.composition.items() if n})
        mol, src = None, ""
        if sp.name in given:
            try:
                mol, src = parse_smiles(given[sp.name]), "file"
            except Exception:  # noqa: BLE001 - a bad line is reported as missing
                mol = None
        if mol is None:
            mol, src = alias_structure(sp.name), "name table"
        if mol is not None and Counter(mol.formula()) != comp:
            mol = None
        if mol is None:
            missing.append(sp.name)
        else:
            out[sp.name], source[sp.name] = mol, src
    return out, source, missing


def bond_type(a: str, b: str) -> str:
    return "-".join(sorted((a, b)))


def bond_edits(reactants: list[Molecule], products: list[Molecule]) -> dict[str, int] | None:
    """Net bonds formed per bond type ('N-O': +1 formed, -1 broken), or None if unsolved."""
    sol = solve_reaction(reactants, products)
    return _edits_of(sol) if sol.distance is not None else None


def _edits_of(sol) -> dict[str, int]:
    el = [a.element for a in sol.R.atoms]
    out = defaultdict(int)
    for a, b in sol.formed:
        out[bond_type(el[a], el[b])] += 1
    for a, b in sol.broken:
        out[bond_type(el[a], el[b])] -= 1
    return {k: v for k, v in out.items() if v}


def solve_reactions(gas, structures: dict, elements: list[str] | None = None) -> list[dict | None]:
    """Each reaction's bond edits and atom map, or None when a structure is missing or it is unsolved.

    An entry has "r" and "p" (species name of each molecule, one per stoichiometric
    copy), "edits" (bond_edits) and "map" ((reactant molecule, atom) -> (product
    molecule, atom), local atom indices). With ``elements``, a reaction whose
    reactants carry none of them is not solved (None)."""
    out = []
    for i in range(gas.n_reactions):
        rx = gas.reaction(i)
        if elements and not any(gas.n_atoms(n, e) for n in rx.reactants if n != "M" for e in elements):
            out.append(None)
            continue
        sides, names = [], []
        for side in (rx.reactants, rx.products):
            mols, nm = [], []
            for name, n in side.items():
                if name == "M":
                    continue
                if name not in structures or abs(n - round(n)) > 1e-9:
                    mols = None
                    break
                mols += [structures[name]] * int(round(n))
                nm += [name] * int(round(n))
            sides.append(mols)
            names.append(nm)
        if sides[0] is None or sides[1] is None:
            out.append(None)
            continue
        try:
            sol = solve_reaction(sides[0], sides[1])
            if sol.distance is None:
                out.append(None)
                continue
            r_off, p_off = sol._r_offsets, sol._p_offsets
            amap = {(sol.r_owner[a], a - r_off[sol.r_owner[a]]): (sol.p_owner[b], b - p_off[sol.p_owner[b]])
                    for a, b in sol.atom_map.items()}
            out.append({"r": names[0], "p": names[1], "edits": _edits_of(sol), "map": amap})
        except Exception:  # noqa: BLE001 - one odd reaction must not stop the analysis
            out.append(None)
    return out


def reaction_edits(gas, structures: dict, solved: list | None = None) -> list[dict | None]:
    """Bond edits of every reaction in the mechanism (None when a structure is missing)."""
    solved = solve_reactions(gas, structures) if solved is None else solved
    return [x["edits"] if x else None for x in solved]


def tracked_elements(gas, targets: list[str], fuel: dict) -> list[str]:
    """Heavy elements of the targets that the fuel carries (N for NH3 -> NO)."""
    in_targets = {el for t in targets for el, n in gas.species(t).composition.items() if n and el != "H"}
    in_fuel = {el for f in fuel for el, n in gas.species(f).composition.items() if n}
    both = sorted(in_targets & in_fuel)
    if both:
        return both
    rest = sorted(in_targets - {"O"})
    return rest or sorted(in_targets) or ["H"]


def default_bonds(structures: dict, targets: list[str], tracked: list[str]) -> list[str]:
    """Bond types inside the targets between heavy atoms, plus E-E for each tracked element.

    For NO and N2O from NH3 that is N-O and N-N: the bond that makes the target and
    the bond that sends the nitrogen to N2 instead.
    """
    out = set()
    for t in targets:
        mol = structures.get(t)
        if mol is None:
            continue
        el = [a.element for a in mol.atoms]
        heavy = {bond_type(el[i], el[j]) for i, j, _ in mol.bonds() if "H" not in (el[i], el[j])}
        out |= heavy or {bond_type(el[i], el[j]) for i, j, _ in mol.bonds()}
    out |= {bond_type(e, e) for e in tracked if e != "H"}
    return sorted(out)



# ====================================================================
# Reactors
# ====================================================================

def _reactor(cls, gas, **kw):
    try:
        return cls(gas, clone=False, **kw)     # Cantera >= 3.2: share the Solution
    except TypeError:
        return cls(gas, **kw)


def _set_inlet(gas, fuel: str, oxidizer: str, phi: float, p_atm: float, t_in: float):
    ct = _ct()
    gas.set_equivalence_ratio(phi, fuel, oxidizer)
    gas.TP = t_in, p_atm * ct.one_atm


def _psr(gas, tau: float, start: tuple | None = None) -> dict:
    """Steady adiabatic perfectly stirred reactor fed with the gas's current state.

    Without ``start`` it starts from the HP equilibrium of the feed (the burning
    branch) and records that equilibrium. A steady state that stays within
    BURNING_MARGIN (or half the equilibrium temperature rise, if smaller) of the
    feed temperature has blown out."""
    ct = _ct()
    t_feed, p = gas.T, gas.P
    inlet = _reactor(ct.Reservoir, gas)
    t_eq = x_eq = None
    if start is None:
        gas.equilibrate("HP")
        t_eq, x_eq = gas.T, gas.X.copy()
    else:
        gas.TPX = start[0], p, start[1]
    r = _reactor(ct.IdealGasReactor, gas, energy="on", volume=1e-3)
    exhaust = _reactor(ct.Reservoir, gas)
    mfc = ct.MassFlowController(inlet, r, mdot=lambda t: r.mass / tau)
    ct.PressureController(r, exhaust, primary=mfc, K=1e-5)
    ct.ReactorNet([r]).advance_to_steady_state()
    gas.TPY = r.T, p, r.Y
    margin = BURNING_MARGIN if t_eq is None else min(BURNING_MARGIN, 0.5 * (t_eq - t_feed))
    return {"T": r.T, "X": gas.X.copy(), "mw_out": gas.mean_molecular_weight,
            "q": gas.net_rates_of_progress.copy(), "burning": r.T > t_feed + margin,
            "T_eq": t_eq, "X_eq": x_eq}


def stirred_reactor(gas, fuel: str, oxidizer: str, phi: float, p_atm: float, t_in: float, tau: float,
                    start: tuple | None = None) -> dict:
    """One adiabatic perfectly stirred reactor fed with fuel and oxidizer at ``phi``."""
    _set_inlet(gas, fuel, oxidizer, phi, p_atm, t_in)
    x_in, mw_in = gas.X.copy(), gas.mean_molecular_weight
    out = _psr(gas, tau, start)
    out.update({"phi": phi, "p": p_atm, "tau": tau, "x_in": x_in, "mw_in": mw_in})
    return out


def secondary_air(gas, fuel: str, oxidizer: str, phi_rich: float, phi_lean: float) -> float:
    """kg of oxidizer to add per kg of rich-stage feed so that the whole mixture has ``phi_lean``.

    The fuel's mass is the same in both mixtures, so the total mass per kg of
    rich feed is the ratio of the two fuel mass fractions."""
    if not phi_lean < phi_rich:
        raise ValueError(f"the lean phi ({phi_lean:g}) must be below the rich phi ({phi_rich:g})")
    idx = [gas.species_index(f) for f in parse_composition(fuel)]
    gas.set_equivalence_ratio(phi_rich, fuel, oxidizer)
    y_rich = float(gas.Y[idx].sum())
    gas.set_equivalence_ratio(phi_lean, fuel, oxidizer)
    y_lean = float(gas.Y[idx].sum())
    return y_rich / y_lean - 1.0


def staged_reactor(gas, fuel: str, oxidizer: str, phi_rich: float, phi_lean: float, p_atm: float,
                   t_in: float, tau_rich: float, tau_lean: float, t_air: float | None = None,
                   start: tuple | None = None) -> dict:
    """A rich stirred reactor, then oxidizer added to ``phi_lean``, then a lean stirred reactor.

    The oxidizer (at ``t_air``, default the inlet temperature) mixes with the
    rich stage's outlet adiabatically. The result describes the lean stage, with
    the rich stage under "rich" and the mixed stream under "mixed". Its "x_in"
    and "mw_in" are those of the whole mixture (fuel and all the oxidizer), so
    element_fate gives the fate of the fuel's atoms after both stages."""
    ct = _ct()
    p = p_atm * ct.one_atm
    m_air = secondary_air(gas, fuel, oxidizer, phi_rich, phi_lean)
    rich = stirred_reactor(gas, fuel, oxidizer, phi_rich, p_atm, t_in, tau_rich,
                           start=start[0] if start else None)
    gas.TPX = (t_in if t_air is None else t_air), p, oxidizer
    h_air, y_air = gas.enthalpy_mass, gas.Y.copy()
    gas.TPX = rich["T"], p, rich["X"]
    w = 1.0 / (1.0 + m_air)
    gas.HPY = w * gas.enthalpy_mass + (1.0 - w) * h_air, p, w * gas.Y + (1.0 - w) * y_air
    mixed = {"T": gas.T, "X": gas.X.copy()}
    lean = _psr(gas, tau_lean, start=start[1] if start else None)
    _set_inlet(gas, fuel, oxidizer, phi_lean, p_atm, t_in)
    lean.update({"phi": phi_rich, "p": p_atm, "tau": tau_rich, "phi_lean": phi_lean, "tau_lean": tau_lean,
                 "x_in": gas.X.copy(), "mw_in": gas.mean_molecular_weight, "air_per_kg": m_air,
                 "mixed": mixed, "rich": rich})
    return lean


# ====================================================================
# Analyses of one steady state
# ====================================================================

def budget(gas, q, species: str, top: int = 8) -> dict:
    """Reactions that make and destroy ``species``, as fractions of each total."""
    k = gas.species_index(species)
    nu = gas.product_stoich_coeffs[k, :] - gas.reactant_stoich_coeffs[k, :]
    contrib = [(float(nu[i] * q[i]), gas.reaction(i).equation) for i in range(gas.n_reactions) if nu[i]]
    made = sorted((c for c in contrib if c[0] > 0), reverse=True)
    lost = sorted(c for c in contrib if c[0] < 0)
    tm, tl = sum(c[0] for c in made), -sum(c[0] for c in lost)
    return {"made_total": tm, "destroyed_total": tl,
            "made": [(v / tm, eq) for v, eq in made[:top] if v / tm >= MIN_SHARE] if tm else [],
            "destroyed": [(-v / tl, eq) for v, eq in lost[:top] if -v / tl >= MIN_SHARE] if tl else []}


def element_fate(gas, case: dict, element: str, fuel: dict, min_share: float = 5e-4) -> dict | None:
    """Share of the fuel's atoms of ``element`` in each outlet species (None if the fuel has none).

    Moles out per mole in follow from mass conservation (mean molecular weights).
    Atoms that entered with the oxidizer (N2 of air) are subtracted.
    """
    names = gas.species_names
    n_el = [gas.n_atoms(s, element) for s in names]
    fuel_idx = {gas.species_index(f) for f in fuel}
    fuel_atoms = sum(case["x_in"][k] * n_el[k] for k in fuel_idx)
    if fuel_atoms <= 0:
        return None
    ratio = case["mw_in"] / case["mw_out"]
    out = {}
    for k, s in enumerate(names):
        if not n_el[k]:
            continue
        inflow = 0.0 if k in fuel_idx else case["x_in"][k]
        share = (case["X"][k] * ratio - inflow) * n_el[k] / fuel_atoms
        if abs(share) >= min_share:
            out[s] = share
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def bond_flux(gas, q, edits: list, bond: str, top: int = 6) -> dict:
    """Reactions that form and break ``bond``, as fractions of each total (kmol/m3/s)."""
    per = [(float(q[i]) * e[bond], gas.reaction(i).equation) for i, e in enumerate(edits)
           if e and e.get(bond)]
    formed = sorted((x for x in per if x[0] > 0), reverse=True)
    broken = sorted(x for x in per if x[0] < 0)
    tf, tb = sum(x[0] for x in formed), -sum(x[0] for x in broken)
    return {"formed_total": tf, "broken_total": tb,
            "formed": [(v / tf, eq) for v, eq in formed[:top] if v / tf >= MIN_SHARE] if tf else [],
            "broken": [(-v / tb, eq) for v, eq in broken[:top] if -v / tb >= MIN_SHARE] if tb else []}


# ====================================================================
# Atom histories: where each fuel atom forms its first bond, and where it ends
# ====================================================================
#
# Each atom of the tracked element that enters with the fuel is followed through
# the reactor(s) as an absorbing Markov chain. Its state is (species, atom
# position, history). In a steady stirred reactor a molecule of species s leaves
# with frequency 1/tau and is consumed by reaction i (in its net direction) with
# frequency |q_i| / [s] per stoichiometric copy; the reaction's atom map says
# where the atom goes. The history records the element of the first heavy atom
# (not H) the atom bonds to, the reaction where that happened ("the decision"),
# and whether the atom has ever been bonded to oxygen. Absorbing states are the
# outflow of the last reactor; the outflow of a rich stage enters the lean stage.
#
# This separates two things that element flux and species budgets mix: how much
# fuel nitrogen is ever oxidized (gets an N-O bond), and how much of that
# oxidized nitrogen is reduced again to N2 instead of leaving as NO.

FIRST_NONE, FIRST_FUEL = "", "fuel"


def _heavy_neighbors(mol, atom: int) -> set:
    return {mol.atoms[j].element for j in mol.adj[atom] if mol.atoms[j].element != "H"}


def _update_history(first: str, ox: bool, mol, atom: int) -> tuple[str, bool]:
    if mol is None or atom < 0:
        return first, ox
    heavy = _heavy_neighbors(mol, atom)
    if not first and heavy:
        first = "O" if "O" in heavy else sorted(heavy)[0]
    return first, ox or "O" in heavy


class _AtomChain:
    """Transition structure of one steady stirred reactor for atoms of ``element``."""

    def __init__(self, gas, case: dict, tau: float, solved: list, structures: dict, element: str,
                 merge: bool = True):
        ct = _ct()
        self.gas, self.structures, self.element, self.solved = gas, structures, element, solved
        conc = case["X"] * case["p"] * ct.one_atm / (ct.gas_constant * case["T"])
        self.conc = {s: float(c) for s, c in zip(gas.species_names, conc)}
        self.out_f = 1.0 / tau
        self.n_el = {s: gas.n_atoms(s, element) for s in gas.species_names}
        self.consumers = defaultdict(list)          # species -> [(reaction, consumed names, produced names, d)]
        q = case["q"]
        # Reactions with the same species on both sides (declared duplicates, a fit split
        # into terms with negative A, the same step with different third bodies, or a
        # reverse written as its own reaction) are one step: their net rates are added
        # and the first of them stands for the group. Otherwise a negative-A term runs
        # backwards and moves atoms through a step whose net rate goes the other way.
        groups = {}
        for i in range(gas.n_reactions):
            if not q[i]:
                continue
            rx = gas.reaction(i)
            r = [n for n, v in rx.reactants.items() if n != "M" for _ in range(max(1, int(round(v))))]
            p = [n for n, v in rx.products.items() if n != "M" for _ in range(max(1, int(round(v))))]
            key, rev = (tuple(sorted(r)), tuple(sorted(p))), (tuple(sorted(p)), tuple(sorted(r)))
            if not merge:
                key = rev = i
            if key in groups:
                groups[key][3] += float(q[i])
            elif rev in groups and merge:
                groups[rev][3] -= float(q[i])
            else:
                groups[key] = [i, r, p, float(q[i])]
        self.rate = [0.0] * gas.n_reactions
        for i, r, p, net in groups.values():
            if not net:
                continue
            cons, prod, d = (r, p, 1) if net > 0 else (p, r, -1)
            self.rate[i] = abs(net)
            if not any(self.n_el.get(n, 0) for n in cons):
                continue
            for s in set(cons):
                if self.n_el.get(s, 0):
                    self.consumers[s].append((i, cons, prod, d))
        self._inv = {}

    def _map(self, i: int, d: int) -> dict | None:
        sol = self.solved[i] if self.solved else None
        if sol is None:
            return None
        if d > 0:
            return sol["map"]
        if i not in self._inv:
            self._inv[i] = {v: k for k, v in sol["map"].items()}
        return self._inv[i]

    def _first_atom(self, name: str) -> int:
        mol = self.structures.get(name)
        if mol is None:
            return -1
        return next((k for k, a in enumerate(mol.atoms) if a.element == self.element), -1)

    def transitions(self, state: tuple):
        """[(probability, next state or None for outflow, reaction, decision element, fallback)]."""
        s, a, first, ox = state
        c = self.conc.get(s, 0.0)
        if c <= 1e-300 or s not in self.consumers:
            return [(1.0, None, None, "", False)]
        moves, total = [], self.out_f
        for i, cons, prod, d in self.consumers[s]:
            f = self.rate[i] / c
            amap = self._map(i, d)
            for k, name in enumerate(cons):
                if name != s:
                    continue
                total += f
                if amap is not None and a >= 0 and (k, a) in amap:
                    pk, pa = amap[(k, a)]
                    dests, fallback = [(1.0, prod[pk], pa)], False
                else:
                    w = [(j, self.n_el.get(n, 0)) for j, n in enumerate(prod) if self.n_el.get(n, 0)]
                    tot = sum(x for _, x in w) or 1
                    dests, fallback = [(x / tot, prod[j], self._first_atom(prod[j])) for j, x in w], True
                for frac, pname, pa in dests:
                    nf, nox = _update_history(first, ox, self.structures.get(pname), pa)
                    decision = nf if (not first and nf) else ""
                    moves.append((f * frac, (pname, pa, nf, nox), i, decision, fallback))
        out = [(self.out_f / total, None, None, "", False)]
        out += [(m / total, st, i, dec, fb) for m, st, i, dec, fb in moves]
        return out


def _build(chain: _AtomChain, starts: list) -> dict:
    """States reachable from ``starts``, with the transition matrix and the outflow vector."""
    import numpy as np
    index, order, queue = {}, [], list(starts)
    for st in queue:
        if st not in index:
            index[st] = len(order)
            order.append(st)
    edges, out_p, decisions, fallback, crossings = [], {}, [], [], []
    k = 0
    while k < len(order):
        st = order[k]
        for prob, nxt, i, dec, fb in chain.transitions(st):
            if nxt is None:
                out_p[k] = out_p.get(k, 0.0) + prob
                continue
            if nxt not in index:
                index[nxt] = len(order)
                order.append(nxt)
            j = index[nxt]
            edges.append((k, j, prob, i))
            if nxt[3] and not st[3]:
                crossings.append((k, j, prob, i))
            if dec:
                decisions.append((k, j, prob, i, dec))
            if fb:
                fallback.append((k, prob))
        k += 1
    n = len(order)
    P = np.zeros((n, n))
    for a, b, prob, _ in edges:
        P[a, b] += prob
    out = np.zeros(n)
    for a, prob in out_p.items():
        out[a] = prob
    return {"index": index, "order": order, "P": P, "out": out, "decisions": decisions, "fallback": fallback,
            "edges": edges, "crossings": crossings}


def _start_states(structures: dict, element: str, atoms: dict) -> list:
    """[(state, weight)] for ``atoms`` {species: atoms of element} entering a reactor."""
    out = []
    for f, n in atoms.items():
        if n <= 0:
            continue
        mol = structures.get(f)
        if mol is None:
            pos = [(-1, FIRST_NONE)]
        else:
            pos = [(k, FIRST_FUEL if _heavy_neighbors(mol, k) else FIRST_NONE)
                   for k, a in enumerate(mol.atoms) if a.element == element]
        out += [((f, k, first, False), n / len(pos)) for k, first in pos]
    return out


def atom_histories(gas, stages: list, solved: list, structures: dict, element: str, fuel: dict,
                   top: int = 8, graph: bool = False, min_flux: float = 1e-4,
                   added: dict | None = None, merge_duplicates: bool = True) -> dict | None:
    """Fate and decisions of the fuel's atoms of ``element`` through ``stages``.

    ``stages`` is [(case, tau), ...] in flow order: one stirred reactor, or the rich
    stage then the lean stage. None if the fuel carries no such atom.

    With ``graph``, the result also holds the chain collapsed to nodes (species, ever
    bonded to O): the expected visits of each node per fuel atom, the expected number
    of steps per fuel atom along each edge (summed over the stages, with the reactions
    that make the step), and the share of fuel atoms that leave from each node. Edges
    and reactions below ``min_flux`` steps per fuel atom are left out.

    ``oxidations`` splits the atoms ever bonded to O by the reaction that gave them
    their first bond to O; the shares add up to ``oxidized``. ``pair_bonds`` splits
    the atoms that leave bonded to another atom of ``element`` (N-N for nitrogen) by
    the reaction that made the bond they leave with; ``oxidized_then_paired`` is the
    share of atoms ever bonded to O that leave so, and ``paired_since_inlet`` the share
    that entered with such a bond (N2 of the air) and kept it. Both are exact partitions.

    ``added`` {stage index: {species: atoms}} lets atoms of ``element`` also enter a
    later stage, as the N2 of the secondary air does, counted per atom that enters
    stage 0 with ``fuel``. All shares are then per atom that enters.

    Reactions with the same species on both sides are one step whose net rate is
    the sum of theirs. ``merge_duplicates=False`` follows each of them on its own,
    which is wrong when a rate is fitted with a negative-A term; it is there to
    show the effect."""
    import numpy as np
    first_case = stages[0][0]
    x_in = {f: first_case["x_in"][gas.species_index(f)] * gas.n_atoms(f, element) for f in fuel}
    start0 = _start_states(structures, element, x_in)
    if not start0:
        return None
    norm0 = sum(x for _, x in start0)
    inflow = [defaultdict(float) for _ in stages]
    for st, x in start0:
        inflow[0][st] += x / norm0
    for si, atoms in (added or {}).items():
        for st, x in _start_states(structures, element, atoms):
            inflow[si][st] += x
    total_in = sum(sum(d.values()) for d in inflow)
    for d in inflow:
        for st in d:
            d[st] /= total_in

    chains, built = [], []
    entry = list(inflow[0])
    for si, (case, tau) in enumerate(stages):
        ch = _AtomChain(gas, case, tau, solved, structures, element, merge=merge_duplicates)
        b = _build(ch, entry + [st for st in inflow[si] if st not in entry])
        chains.append(ch)
        built.append(b)
        entry = [b["order"][k] for k in range(len(b["order"])) if b["out"][k] > 0]

    # outcome categories: (species, first bond element, ever bonded to O) leaving the last stage
    last = built[-1]
    cats = sorted({(st[0], st[2], st[3]) for k, st in enumerate(last["order"]) if last["out"][k] > 0})
    ci = {c: m for m, c in enumerate(cats)}
    G = [None] * len(built)
    nxt_G = None
    for si in range(len(built) - 1, -1, -1):
        b = built[si]
        n = len(b["order"])
        R = np.zeros((n, len(cats)))
        for k, st in enumerate(b["order"]):
            if b["out"][k] <= 0:
                continue
            if nxt_G is None:
                R[k, ci[(st[0], st[2], st[3])]] = b["out"][k]
            else:
                R[k] = b["out"][k] * nxt_G[built[si + 1]["index"][st]]
        G[si] = np.linalg.solve(np.eye(n) - b["P"], R)
        nxt_G = G[si]

    # H: outcome of an atom that keeps its bond to another atom of the element until it
    # leaves the last stage (zero for a state without that bond)
    def paired(st):
        mol = structures.get(st[0])
        return mol is not None and st[1] >= 0 and element in _heavy_neighbors(mol, st[1])
    H, NN = [None] * len(built), [None] * len(built)
    nxt_H = None
    for si in range(len(built) - 1, -1, -1):
        b = built[si]
        n = len(b["order"])
        nn = np.array([paired(st) for st in b["order"]])
        R = np.zeros((n, len(cats)))
        for k, st in enumerate(b["order"]):
            if not nn[k] or b["out"][k] <= 0:
                continue
            if nxt_H is None:
                R[k, ci[(st[0], st[2], st[3])]] = b["out"][k]
            else:
                R[k] = b["out"][k] * nxt_H[built[si + 1]["index"][st]]
        H[si], NN[si] = np.zeros((n, len(cats))), nn
        if nn.any():
            idx = np.flatnonzero(nn)
            H[si][idx] = np.linalg.solve(np.eye(len(idx)) - b["P"][np.ix_(idx, idx)], R[idx])
        nxt_H = H[si]

    final = np.zeros(len(cats))
    s0 = np.zeros(len(built[0]["order"]))
    decisions = defaultdict(lambda: np.zeros(len(cats)))
    oxidations = defaultdict(lambda: np.zeros(len(cats)))
    pairs = defaultdict(lambda: np.zeros(len(cats)))
    paired_inlet = 0.0
    fallback_share = 0.0
    visits = defaultdict(float)
    steps = defaultdict(lambda: defaultdict(float))
    exits = defaultdict(float)
    for si, b in enumerate(built):
        s_in = np.zeros(len(b["order"]))
        for st, x in inflow[si].items():
            s_in[b["index"][st]] += x
        final = final + s_in @ G[si]
        paired_inlet += float(s_in @ H[si].sum(axis=1))
        s0 = s0 + s_in
        v = np.linalg.solve((np.eye(len(b["order"])) - b["P"]).T, s0)
        for k, j, prob, i in b["crossings"]:
            oxidations[(si, i)] += v[k] * prob * G[si][j]
        for k, j, prob, i in b["edges"]:
            if NN[si][j] and not NN[si][k]:
                pairs[(si, i, b["order"][k][3])] += v[k] * prob * H[si][j]
        if graph:
            for k, st in enumerate(b["order"]):
                visits[(st[0], st[3])] += float(v[k])
            for k, j, prob, i in b["edges"]:
                a, z = b["order"][k], b["order"][j]
                if (a[0], a[3]) != (z[0], z[3]):
                    steps[((a[0], a[3]), (z[0], z[3]))][i] += float(v[k] * prob)
            if si + 1 == len(built):
                for k, st in enumerate(b["order"]):
                    if b["out"][k] > 0:
                        exits[(st[0], st[3])] += float(v[k] * b["out"][k])
        for k, j, prob, i, dec in b["decisions"]:
            decisions[(si, i, dec)] += v[k] * prob * G[si][j]
        fallback_share += sum(v[k] * prob for k, prob in b["fallback"])
        if si + 1 < len(built):
            nb = built[si + 1]
            s_next = np.zeros(len(nb["order"]))
            for k, st in enumerate(b["order"]):
                if b["out"][k] > 0:
                    s_next[nb["index"][st]] += v[k] * b["out"][k]
            s0 = s_next

    def share(pred):
        return float(sum(final[m] for m, c in enumerate(cats) if pred(c)))

    fate = defaultdict(float)
    for m, c in enumerate(cats):
        fate[c[0]] += float(final[m])
    oxidized = share(lambda c: c[2])
    no_names = [s for s in gas.species_names if s.upper() in ("NO", "NO2")] if element == "N" else []
    to_no = share(lambda c: c[0] in no_names)
    n2 = [s for s in gas.species_names if s.upper() == "N2"]
    to_n2 = share(lambda c: c[0] in n2)
    reburned = share(lambda c: c[0] in n2 and c[2])
    stage_names = ["rich", "lean"] if len(stages) == 2 else ["reactor"]
    decided_in = defaultdict(float)
    for (si, i, dec), vec in decisions.items():
        decided_in[f"{stage_names[si]}, to {dec}"] += float(vec.sum())
    dec_list = []
    for (si, i, dec), vec in sorted(decisions.items(), key=lambda kv: -kv[1].sum())[:top]:
        tot = float(vec.sum())
        dec_list.append({"stage": stage_names[si], "reaction": gas.reaction(i).equation, "partner": dec,
                         "share": tot,
                         "to_NO": float(sum(vec[m] for m, c in enumerate(cats) if c[0] in no_names)) / tot if tot else 0.0,
                         "to_N2": float(sum(vec[m] for m, c in enumerate(cats) if c[0] in n2)) / tot if tot else 0.0})
    def outcome(vec, names):
        tot = float(vec.sum())
        return float(sum(vec[m] for m, c in enumerate(cats) if c[0] in names)) / tot if tot else 0.0
    n2o = [s for s in gas.species_names if s.upper() == "N2O"]
    ox_list = [{"stage": stage_names[si], "reaction": gas.reaction(i).equation, "share": float(vec.sum()),
                "to_NO": outcome(vec, no_names), "to_N2": outcome(vec, n2)}
               for (si, i), vec in sorted(oxidations.items(), key=lambda kv: -kv[1].sum())[:top]]
    pair_list = []
    for flag in (True, False):
        rows = [(key, vec) for key, vec in pairs.items() if key[2] == flag]
        for (si, i, _), vec in sorted(rows, key=lambda kv: -kv[1].sum())[:top]:
            pair_list.append({"stage": stage_names[si], "reaction": gas.reaction(i).equation, "oxidized": flag,
                              "share": float(vec.sum()), "to_N2": outcome(vec, n2), "to_N2O": outcome(vec, n2o)})
    by_first = defaultdict(float)
    for m, c in enumerate(cats):
        label = {"": "never bonded to a heavy atom", FIRST_FUEL: "bonded in the fuel"}.get(
            c[1], f"first bonded to {c[1]}" + (", later to O" if c[1] != "O" and c[2] else ""))
        by_first[label] += float(final[m])
    return {"element": element, "stages": stage_names,
            "fate": dict(sorted(fate.items(), key=lambda kv: -kv[1])),
            "history": dict(sorted(by_first.items(), key=lambda kv: -kv[1])),
            "oxidized": oxidized, "to_NO": to_no, "to_N2": to_n2,
            "survival": to_no / oxidized if oxidized else float("nan"),
            "reburned_share_of_N2": reburned / to_n2 if to_n2 else float("nan"),
            "decisions": dec_list, "decided_in": dict(sorted(decided_in.items(), key=lambda kv: -kv[1])),
            "oxidations": ox_list, "pair_bonds": pair_list,
            "oxidized_then_paired": float(sum(vec.sum() for key, vec in pairs.items() if key[2])),
            "paired_since_inlet": paired_inlet,
            "untracked_steps": fallback_share,
            "n_states": sum(len(b["order"]) for b in built),
            **({"graph": _graph_dict(gas, visits, steps, exits, min_flux)} if graph else {})}


def _graph_dict(gas, visits, steps, exits, min_flux: float) -> dict:
    def node(key):
        return {"species": key[0], "oxidized": bool(key[1])}
    edges = []
    for (a, z), by_rx in steps.items():
        total = sum(by_rx.values())
        if total < min_flux:
            continue
        rxs = [{"reaction": gas.reaction(i).equation, "steps": f}
               for i, f in sorted(by_rx.items(), key=lambda kv: -kv[1]) if f >= min_flux]
        edges.append({"from": node(a), "to": node(z), "steps": total, "reactions": rxs})
    edges.sort(key=lambda e: -e["steps"])
    return {"nodes": [dict(node(k), visits=x) for k, x in sorted(visits.items(), key=lambda kv: -kv[1])
                      if x >= min_flux],
            "edges": edges,
            "exits": [dict(node(k), share=x) for k, x in sorted(exits.items(), key=lambda kv: -kv[1])
                      if x >= min_flux]}


def sensitivity(gas, rerun, case: dict, targets: list[str], temperatures,
                reactions: list[int] | None = None, species: list[str] | None = None,
                factor: float = 2.0, dh_kcal: float = 1.0) -> dict:
    """Ratio of each target to its base value when one rate is multiplied by ``factor``,
    and when one species' H298 is raised by ``dh_kcal`` (NASA7 thermo only).

    ``rerun()`` solves the reactor(s) again from the base state; ``temperatures(result)``
    lists the temperature of each stage. Each entry carries the change of every
    stage's temperature. Raising the H298 of a major species (H2O, O2, the fuel)
    changes the heat release; the target then moves through the temperature, not
    through one step's equilibrium."""
    ct = _ct()
    tk = [gas.species_index(t) for t in targets]
    base = [case["X"][k] for k in tk]
    t0 = temperatures(case)

    def run():
        res = rerun()
        return ([res["X"][k] / b if b > 0 else float("nan") for k, b in zip(tk, base)],
                [float(a - b) for a, b in zip(temperatures(res), t0)])

    rates = []
    for i in (range(gas.n_reactions) if reactions is None else reactions):
        gas.set_multiplier(factor, i)
        try:
            ratios, dT = run()
            rates.append((ratios, gas.reaction(i).equation, dT))
        except Exception:  # noqa: BLE001 - a reactor that fails to converge is skipped
            pass
        finally:
            gas.set_multiplier(1.0, i)
    thermo = []
    for name in (gas.species_names if species is None else species):
        k = gas.species_index(name)
        sp = gas.species(k)
        th = sp.thermo
        if not isinstance(th, ct.NasaPoly2):
            continue
        c = th.coeffs.copy()
        c[6] += dh_kcal * KCAL_IN_K          # a6 of the high range
        c[13] += dh_kcal * KCAL_IN_K         # a6 of the low range
        sp.thermo = ct.NasaPoly2(th.min_temp, th.max_temp, th.reference_pressure, c)
        gas.modify_species(k, sp)
        try:
            ratios, dT = run()
            thermo.append((ratios, name, dT))
        except Exception:  # noqa: BLE001
            pass
        finally:
            sp.thermo = th
            gas.modify_species(k, sp)
    return {"factor": factor, "dh_kcal": dh_kcal, "targets": targets, "rates": rates, "thermo": thermo}


def _ranked_reactions(gas, qs: list, edits, targets, bonds) -> list[int]:
    """Reactions ordered by their share in the targets' budgets and in the bond fluxes (all stages)."""
    score = [0.0] * gas.n_reactions
    for q in qs:
        for t in targets:
            k = gas.species_index(t)
            nu = gas.product_stoich_coeffs[k, :] - gas.reactant_stoich_coeffs[k, :]
            tot = sum(abs(nu[i] * q[i]) for i in range(gas.n_reactions)) or 1.0
            for i in range(gas.n_reactions):
                score[i] += abs(nu[i] * q[i]) / tot
        for b in bonds:
            tot = sum(abs(q[i] * e.get(b, 0)) for i, e in enumerate(edits) if e) or 1.0
            for i, e in enumerate(edits):
                if e and e.get(b):
                    score[i] += abs(q[i] * e[b]) / tot
    return sorted(range(gas.n_reactions), key=lambda i: -score[i])


def _sens_sets(gas, qs, edits, targets, bonds, max_reactions, max_species=80):
    """Reactions and species to perturb: all of them in a small mechanism, else the most active."""
    ranked = _ranked_reactions(gas, qs, edits, targets, bonds)
    reactions = None if gas.n_reactions <= max_reactions else ranked[:max_reactions]
    if gas.n_species <= max_species:
        return reactions, None
    species = list(targets)
    for i in ranked:
        rx = gas.reaction(i)
        for name in list(rx.reactants) + list(rx.products):
            if name != "M" and name not in species:
                species.append(name)
        if len(species) >= max_species:
            break
    return reactions, species[:max_species]


# ====================================================================
# Whole analysis
# ====================================================================

DEFAULT_PHIS = (0.6, 0.8, 1.0, 1.2, 1.4)
RICH_PHIS = (1.0, 1.1, 1.2, 1.3, 1.4)       # rich-stage default when there is a lean stage


def _as_list(x) -> list:
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _key_dict(key: tuple) -> dict:
    out = {"phi": key[0], "p": key[1], "tau": key[2]}
    if len(key) == 5:
        out.update({"phi_lean": key[3], "tau_lean": key[4]})
    return out


def _key_of(row: dict) -> tuple:
    key = (row["phi"], row["p"], row["tau"])
    return key + ((row["phi_lean"], row["tau_lean"]) if "phi_lean" in row else ())


def analyze(mechanism: str, targets: list[str], fuel: str, oxidizer: str = DEFAULT_OXIDIZER,
            phis=None, pressures=(1.0,), t_in: float = 600.0, tau=0.01,
            at: list[tuple] | None = None, bonds: list[str] | None = None,
            smiles_file: str | None = None, thermo_file: str | None = None,
            sens_at: tuple | None = None, do_sens: bool = True, max_sens: int = 400,
            top: int = 6, gas=None, verbose: bool = False,
            lean=None, lean_tau=0.01, t_air: float | None = None) -> dict:
    """Scan phi x pressure x residence time, then break down the ``at`` cases.

    ``tau`` is one residence time or a list (s). With ``lean`` (one overall
    equivalence ratio or a list) each case is staged: ``phis`` and ``tau`` are
    then the rich stage's, and oxidizer is added to the rich outlet until the
    whole mixture has the lean phi, which burns out for ``lean_tau``.

    A case is (phi, p[, tau]) or, when staged, (phi, p[, tau[, phi_lean[, tau_lean]]]);
    a missing value is the first one scanned.
    """
    taus = _as_list(tau)
    leans = _as_list(lean) if lean is not None else []
    lean_taus = _as_list(lean_tau)
    staged = bool(leans)
    phis = list(phis) if phis is not None else list(RICH_PHIS if staged else DEFAULT_PHIS)
    gas = gas if gas is not None else load_mechanism(mechanism, thermo_file)
    for s in targets:
        gas.species_index(s)                 # raises on an unknown name
    fuel_d = parse_composition(fuel)
    structures, source, missing = species_structures(gas, smiles_file)
    solved = solve_reactions(gas, structures)
    edits = reaction_edits(gas, structures, solved)
    tracked = tracked_elements(gas, targets, fuel_d)
    bonds = bonds or default_bonds(structures, targets, tracked)
    tk = [gas.species_index(t) for t in targets]
    fk = [gas.species_index(f) for f in fuel_d]
    pad = [pressures[0], taus[0]] + ([leans[0], lean_taus[0]] if staged else [])

    def full(case) -> tuple:
        case = tuple(float(x) for x in case)
        if len(case) > len(pad) + 1:
            raise RuntimeError(f"case {':'.join(f'{x:g}' for x in case)} has too many values"
                               + ("" if staged else " (PHI_LEAN and TAU_LEAN need --lean)"))
        return case + tuple(pad[len(case) - 1:])

    def run(key, start=None):
        if staged:
            phi, p, t1, phi2, t2 = key
            return staged_reactor(gas, fuel, oxidizer, phi, phi2, p, t_in, t1, t2, t_air, start)
        phi, p, t1 = key
        return stirred_reactor(gas, fuel, oxidizer, phi, p, t_in, t1, start=start)

    def state(c) -> dict:
        return {"T": c["T"], "burning": c["burning"],
                "ppm": {t: c["X"][k] * 1e6 for t, k in zip(targets, tk)},
                "fuel_ppm": {f: c["X"][k] * 1e6 for f, k in zip(fuel_d, fk)}}

    keys = ([(phi, p, t1, phi2, t2) for p in pressures for t1 in taus for t2 in lean_taus
             for phi2 in leans for phi in phis] if staged else
            [(phi, p, t1) for p in pressures for t1 in taus for phi in phis])
    scan, cases = [], {}
    for key in keys:
        row = _key_dict(key)
        try:
            c = run(key)
        except Exception as e:  # noqa: BLE001
            scan.append({**row, "error": str(e)})
            continue
        cases[key] = c
        row.update(state(c))
        row.update({"T_eq": c["T_eq"], "eq_ppm": {t: c["X_eq"][k] * 1e6 for t, k in zip(targets, tk)}})
        if staged:
            row["rich"] = state(c["rich"])
        scan.append(row)
        if verbose:
            print(f"  {row}: T {c['T']:.0f} K", flush=True)

    def get(case):
        key = full(case)
        if key not in cases:
            cases[key] = run(key)
        return key, cases[key]

    burning = [s for s in scan if s.get("burning") and (not staged or s["rich"]["burning"])]
    if at is None and burning:
        rest = _key_of(burning[0])[1:]
        first = [s for s in burning if _key_of(s)[1:] == rest]
        by_target = lambda s: s["ppm"][targets[0]]   # noqa: E731
        picks = (min(first, key=by_target), max(first, key=by_target)) if staged else \
            (max(first, key=by_target), max(first, key=lambda s: s["phi"]))
        at = sorted({_key_of(s) for s in picks})

    def stage_detail(c) -> dict:
        return {**state(c),
                "budgets": {t: budget(gas, c["q"], t, top) for t in targets},
                "fate": {e: element_fate(gas, c, e, fuel_d) for e in tracked},
                "bonds": {b: bond_flux(gas, c["q"], edits, b, top) for b in bonds}}

    details = []
    for case in at or []:
        key, c = get(case)
        d = {**_key_dict(key), **stage_detail(c)}
        stages = [(c["rich"], c["rich"]["tau"]), (c, c["tau_lean"])] if staged else [(c, c["tau"])]
        d["atoms"] = {e: atom_histories(gas, stages, solved, structures, e, fuel_d) for e in tracked}
        if staged:
            d["rich"] = stage_detail(c["rich"])
            d["mixed"] = {"T": c["mixed"]["T"],
                          "ppm": {t: c["mixed"]["X"][k] * 1e6 for t, k in zip(targets, tk)},
                          "fuel_ppm": {f: c["mixed"]["X"][k] * 1e6 for f, k in zip(fuel_d, fk)}}
            d["air_per_kg"] = c["air_per_kg"]
        details.append(d)

    sens = None
    if do_sens and (sens_at or at):
        key, c = get(sens_at or at[0])
        if staged:
            qs = [c["rich"]["q"], c["q"]]
            start = ((c["rich"]["T"], c["rich"]["X"]), (c["T"], c["X"]))
            temps = lambda r: [r["rich"]["T"], r["T"]]   # noqa: E731
        else:
            qs, start, temps = [c["q"]], (c["T"], c["X"]), (lambda r: [r["T"]])
        reactions, species = _sens_sets(gas, qs, edits, targets, bonds, max_sens)
        sens = sensitivity(gas, lambda: run(key, start), c, targets, temps,
                           reactions=reactions, species=species)
        sens.update(_key_dict(key))
        sens["n_reactions_tested"] = len(sens["rates"])

    return {"mechanism": mechanism, "targets": targets, "fuel": fuel, "oxidizer": oxidizer,
            "t_in": t_in, "taus": taus, "staged": staged, "leans": leans, "lean_taus": lean_taus,
            "t_air": t_in if t_air is None else t_air, "tracked": tracked, "bonds": bonds,
            "n_species": gas.n_species, "n_reactions": gas.n_reactions,
            "missing_structures": missing,
            "reactions_without_bonds": sum(1 for e in edits if e is None),
            "scan": scan, "details": details, "sensitivity": sens}


# ====================================================================
# Text report
# ====================================================================

def _ms(values) -> str:
    return ", ".join(f"{x*1e3:g}" for x in values)


def _state_text(st: dict, targets: list[str]) -> str:
    return f"T {st['T']:.0f} K, " + ", ".join(f"{x} {st['ppm'][x]:.1f} ppm" for x in targets) \
        + "".join(f", {f} {v:.0f} ppm" for f, v in st["fuel_ppm"].items())


def _stage_lines(st: dict, top: int, fate_label: str) -> list[str]:
    L = []
    for x, b in st["budgets"].items():
        L.append(f"  {x} made by")
        L += [f"    {100*f:5.1f}%  {eq}" for f, eq in b["made"][:top]]
        L.append(f"  {x} destroyed by")
        L += [f"    {100*f:5.1f}%  {eq}" for f, eq in b["destroyed"][:top]]
    for e, fate in st["fate"].items():
        if fate:
            L.append(f"  fuel {e} {fate_label}  " + ",  ".join(f"{s} {100*v:.1f}%" for s, v in list(fate.items())[:8]))
    for bt, bf in st["bonds"].items():
        L.append(f"  {bt} bonds formed {bf['formed_total']:.3g}, broken {bf['broken_total']:.3g} kmol/m3/s")
        L += [f"    formed {100*f:5.1f}%  {eq}" for f, eq in bf["formed"][:top]]
        L += [f"    broken {100*f:5.1f}%  {eq}" for f, eq in bf["broken"][:3]]
    return L


def _atom_lines(atoms: dict, top: int) -> list[str]:
    L = []
    for e, a in atoms.items():
        if not a:
            continue
        where = "both stages" if len(a["stages"]) == 2 else "the reactor"
        L.append(f"  FUEL {e} ATOMS through {where}: {100*a['oxidized']:.1f}% are bonded to O at some point; "
                 f"{100*a['to_NO']:.2f}% leave as NO or NO2 ({100*a['survival']:.1f}% of the oxidized), "
                 f"{100*a['to_N2']:.1f}% as N2 ({100*a['reburned_share_of_N2']:.1f}% of that N2 had been bonded to O)")
        L.append("    " + ",  ".join(f"{k} {100*v:.1f}%" for k, v in a["history"].items() if v >= 5e-4))
        if len(a["stages"]) == 2:
            L.append("    first bond made in the " + ",  ".join(f"{k} {100*v:.1f}%" for k, v in a["decided_in"].items()
                                                         if v >= 5e-4))
        L.append(f"    where a {e} atom first bonds to an atom other than H (share of fuel {e}; where those atoms end)")
        L += [f"      {d['stage']:7s} {100*d['share']:5.1f}%  to {d['partner']}  {d['reaction']:34s} "
              f"then NO {100*d['to_NO']:.1f}%, N2 {100*d['to_N2']:.1f}%" for d in a["decisions"][:top]]
        if a["untracked_steps"] > 1e-3:
            L.append(f"    {a['untracked_steps']:.3f} steps per atom went through reactions without an atom map "
                     f"(assigned by atom count, history unchanged)")
    return L


def _scan_lines(res: dict) -> list[str]:
    t, staged = res["targets"], res["staged"]
    fuels = list(parse_composition(res["fuel"]))
    many_tau, many_lean_tau = len(res["taus"]) > 1, staged and len(res["lean_taus"]) > 1
    if staged:
        L = ["1. Scan (ppm; rich = leaving the rich stage, out = leaving the lean stage; "
             "eq = HP equilibrium of the whole mixture)"]
        head = f"{'P atm':>6} " + (f"{'tau1 ms':>7} " if many_tau else "") \
            + (f"{'tau2 ms':>7} " if many_lean_tau else "") + f"{'phi1':>5} {'phi2':>5} {'T1 K':>6} {'T2 K':>6} " \
            + " ".join(f"{s + ' rich':>10} {s + ' out':>10}" for s in t) + " " \
            + " ".join(f"{f + ' rich':>10} {f + ' out':>10}" for f in fuels) \
            + " | " + " ".join(f"{'eq ' + s:>10}" for s in t)
    else:
        L = ["1. Scan (ppm; eq = HP equilibrium at the same inlet)"]
        head = f"{'P atm':>6} " + (f"{'tau ms':>7} " if many_tau else "") + f"{'phi':>5} {'T K':>6} " \
            + " ".join(f"{s + ' ppm':>10}" for s in t) \
            + " " + " ".join(f"{f + ' left':>10}" for f in fuels) + " | " + " ".join(f"{'eq ' + s:>10}" for s in t)
    L.append(head)
    for s in res["scan"]:
        lead = f"{s['p']:6g} " + (f"{s['tau']*1e3:7g} " if many_tau else "") \
            + (f"{s['tau_lean']*1e3:7g} " if many_lean_tau else "") + f"{s['phi']:5.2f} " \
            + (f"{s['phi_lean']:5.2f} " if staged else "")
        if "error" in s:
            L.append(f"{lead} failed: {s['error'][:70]}")
            continue
        eq = " | " + " ".join(f"{s['eq_ppm'][x]:10.1f}" for x in t)
        if staged:
            r = s["rich"]
            row = lead + f"{r['T']:6.0f} {s['T']:6.0f} " \
                + " ".join(f"{r['ppm'][x]:10.1f} {s['ppm'][x]:10.1f}" for x in t) + " " \
                + " ".join(f"{r['fuel_ppm'][f]:10.0f} {s['fuel_ppm'][f]:10.0f}" for f in fuels) + eq
            note = "" if r["burning"] else "   (rich stage blew out)"
            note += "" if s["burning"] else "   (lean stage blew out)"
        else:
            row = lead + f"{s['T']:6.0f} " + " ".join(f"{s['ppm'][x]:10.1f}" for x in t) \
                + " " + " ".join(f"{s['fuel_ppm'][f]:10.0f}" for f in fuels) + eq
            note = "" if s["burning"] else "   (blew out)"
        L.append(row + note)
    return L


def report(res: dict, top: int = 6) -> str:
    t = res["targets"]
    L = [f"{os.path.basename(res['mechanism'])}: {res['n_species']} species, {res['n_reactions']} reactions"]
    if res["staged"]:
        L += [f"rich stage then lean stage, each an adiabatic perfectly stirred reactor: fuel {res['fuel']}, "
              f"oxidizer {res['oxidizer']}, inlet {res['t_in']:.0f} K, rich residence time {_ms(res['taus'])} ms",
              f"oxidizer at {res['t_air']:.0f} K added to the rich outlet up to an overall phi of "
              f"{', '.join(f'{x:g}' for x in res['leans'])}, lean residence time {_ms(res['lean_taus'])} ms"]
    else:
        L.append(f"perfectly stirred reactor, adiabatic: fuel {res['fuel']}, oxidizer {res['oxidizer']}, "
                 f"inlet {res['t_in']:.0f} K, residence time {_ms(res['taus'])} ms")
    if res["missing_structures"]:
        L.append(f"no structure for {len(res['missing_structures'])} species "
                 f"({', '.join(res['missing_structures'][:8])}{' ...' if len(res['missing_structures']) > 8 else ''}); "
                 f"{res['reactions_without_bonds']} reactions are left out of the bond accounting (--smiles adds them)")
    L += [""] + _scan_lines(res)
    for d in res["details"]:
        if res["staged"]:
            L += ["", f"2-3. rich phi {d['phi']:g}, {d['p']:g} atm, {d['tau']*1e3:g} ms, "
                      f"then oxidizer to phi {d['phi_lean']:g}, {d['tau_lean']*1e3:g} ms",
                  f"  RICH STAGE  {_state_text(d['rich'], t)}"]
            L += _stage_lines(d["rich"], top, "ends in")
            L += [f"  OXIDIZER ADDED  {d['air_per_kg']:.2f} kg per kg of rich-stage gas, "
                  f"mixed {_state_text(d['mixed'], t)}",
                  f"  LEAN STAGE  {_state_text(d, t)}"]
            L += _stage_lines(d, top, "ends in (after both stages)")
            L += _atom_lines(d.get("atoms", {}), top)
        else:
            L += ["", f"2-3. phi {d['phi']}, {d['p']:g} atm, {d['tau']*1e3:g} ms: T {d['T']:.0f} K, "
                  + ", ".join(f"{x} {d['ppm'][x]:.1f} ppm" for x in t)]
            L += _stage_lines(d, top, "ends in")
            L += _atom_lines(d.get("atoms", {}), top)
    s = res["sensitivity"]
    if s:
        where = (f"rich phi {s['phi']:g}, {s['p']:g} atm, {s['tau']*1e3:g} ms, then phi {s['phi_lean']:g}, "
                 f"{s['tau_lean']*1e3:g} ms" if res["staged"] else
                 f"phi {s['phi']}, {s['p']:g} atm, {s['tau']*1e3:g} ms")
        tlabel = "T rich/lean" if res["staged"] else "T"
        L += ["", f"4. Sensitivity of the outlet at {where} ({s['n_reactions_tested']} reactions tested)"]

        def dt(v):
            return "/".join(f"{x:+.0f}" for x in v) + " K"
        for j, x in enumerate(s["targets"]):
            ranked = sorted(s["rates"], key=lambda r: -abs(r[0][j] - 1))[:top]
            L.append(f"  {x} when one rate is multiplied by {s['factor']:g}")
            L += [f"    x{r[0][j]:.2f}  " + "  ".join(f"({y} x{r[0][m]:.2f})" for m, y in enumerate(s["targets"]) if m != j)
                  + f"  {tlabel} {dt(r[2])}  {r[1]}" for r in ranked]
        L.append(f"  when one species' H298 is raised by {s['dh_kcal']:g} kcal/mol "
                 f"(a large T change means the heat release moved the target)")
        ranked = sorted(s["thermo"], key=lambda r: -max(abs(v - 1) for v in r[0]))[:top]
        L += [f"    {r[1]:8s} " + "  ".join(f"{y} x{r[0][m]:.3f}" for m, y in enumerate(s["targets"]))
              + f"  {tlabel} {dt(r[2])}" for r in ranked]
    return "\n".join(L)
