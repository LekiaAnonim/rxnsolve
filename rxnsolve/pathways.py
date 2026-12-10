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
    if sol.distance is None:
        return None
    el = [a.element for a in sol.R.atoms]
    out = defaultdict(int)
    for a, b in sol.formed:
        out[bond_type(el[a], el[b])] += 1
    for a, b in sol.broken:
        out[bond_type(el[a], el[b])] -= 1
    return {k: v for k, v in out.items() if v}


def reaction_edits(gas, structures: dict) -> list[dict | None]:
    """Bond edits of every reaction in the mechanism (None when a structure is missing)."""
    out = []
    for i in range(gas.n_reactions):
        rx = gas.reaction(i)
        sides = []
        for side in (rx.reactants, rx.products):
            mols = []
            for name, n in side.items():
                if name == "M":
                    continue
                if name not in structures or abs(n - round(n)) > 1e-9:
                    mols = None
                    break
                mols += [structures[name]] * int(round(n))
            sides.append(mols)
        if sides[0] is None or sides[1] is None:
            out.append(None)
            continue
        try:
            out.append(bond_edits(sides[0], sides[1]))
        except Exception:  # noqa: BLE001 - one odd reaction must not stop the analysis
            out.append(None)
    return out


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
    edits = reaction_edits(gas, structures)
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
        else:
            L += ["", f"2-3. phi {d['phi']}, {d['p']:g} atm, {d['tau']*1e3:g} ms: T {d['T']:.0f} K, "
                  + ", ".join(f"{x} {d['ppm'][x]:.1f} ppm" for x in t)]
            L += _stage_lines(d, top, "ends in")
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
