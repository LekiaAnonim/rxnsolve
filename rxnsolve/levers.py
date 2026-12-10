"""Ways to raise or lower the output of target species in a stirred reactor, ranked.

For any Cantera mechanism, a fuel and one or more targets (``NO:down``, ``CO:down``,
``H2:up``), this changes one thing at a time, solves the reactor again from the base
state, and ranks the changes by how far they move the first target in the asked
direction. Each change also shows what it does to the other targets and to the
temperature. Three kinds of change are tried.

1. Operating changes: equivalence ratio, pressure, inlet temperature and residence
   time; with a lean stage also the lean equivalence ratio, the lean residence time
   and the temperature of the added oxidizer.
2. Additions to the feed: a small mole fraction of a species (a co-fuel, a diluent,
   an additive such as H2O or H2O2) mixed into the inlet.
3. Chemistry, in the manner of metabolic engineering: for the reactions that carry
   most of the targets' production and destruction, one rate doubled (the local
   sensitivity), then for the most sensitive ones the rate multiplied by 10 (what a
   catalyst for that step would do) and the reaction removed (a knockout). Then
   intermediate species removed one at a time, with all their reactions switched off,
   which shows the routes the target depends on.

For the best changes, the report says why. The contribution of reaction i in a stage
is W tau nu_i q_i / rho per kg of outlet gas (W the outlet molar mass), so the feed and
the contributions of every stage add up to the outlet mole fraction of the target. The
change of the outlet is split into what the feed carries in, dilution (mixing alone,
such as more added oxidizer diluting the rich-stage gas) and the change in the
chemistry of each stage. The chemistry change is grouped by the species the target is
exchanged with (NO <-> N2 + O, NO <-> HNO, ...), so a fast cycle shows only its net
effect, and the routes that changed most are given in ppm of the outlet.

A recipe then applies the best change that does not make another target more than 10%
worse, ranks the changes again from there, and repeats for a few steps.

Needs Cantera.
"""

from __future__ import annotations

import math

from . import pathways as PW

DILUENTS = ("N2", "H2O", "CO2", "AR", "HE")
DEFAULT_ADDITIVES = ("H2", "H2O", "CO", "CO2", "CH4", "C2H6", "C2H4", "C2H2", "CH3OH", "C2H5OH", "CH2O",
                     "NH3", "NO", "NO2", "N2O", "H2O2", "O3", "HCN", "N2", "AR", "HE")
WORSE = math.log(1.10)        # another target more than 10% worse is a trade-off
MIN_GAIN = math.log(1.02)     # the recipe stops when no change gains 2%


def parse_targets(items: list[str]) -> list[tuple[str, int]]:
    """['NO:down', 'H2:up', 'CO'] -> [('NO', -1), ('H2', +1), ('CO', -1)]."""
    out = []
    for it in items:
        name, _, d = it.partition(":")
        d = d.strip().lower() or "down"
        if d not in ("up", "down"):
            raise ValueError(f"target {it!r}: the direction must be up or down")
        out.append((name.strip(), 1 if d == "up" else -1))
    return out


# ====================================================================
# Reactor
# ====================================================================

def _inlet(gas, spec):
    gas.set_equivalence_ratio(spec["phi"], spec["fuel"], spec["oxidizer"])
    x = gas.X.copy()
    add = spec.get("additives") or {}
    if add:
        x *= 1.0 - sum(add.values())
        for name, frac in add.items():
            x[gas.species_index(name)] += frac
    return x


def _density(case, p_pa):
    ct = PW._ct()
    return p_pa * case["mw_out"] / (ct.gas_constant * case["T"])


def _stage(gas, tau, start):
    """One stirred reactor fed with the gas's current state; "burning" uses the same rule for a
    warm start as for a cold one: above the feed by half the equilibrium rise, at most 300 K."""
    t_feed, p, y = gas.T, gas.P, gas.Y.copy()
    gas.equilibrate("HP")
    t_eq = gas.T
    gas.TPY = t_feed, p, y
    out = PW._psr(gas, tau, start)
    out["burning"] = out["T"] > t_feed + min(PW.BURNING_MARGIN, 0.5 * (t_eq - t_feed))
    return out


def run(gas, spec: dict, start=None) -> dict:
    """Solve the reactor of ``spec``; with a lean stage, the rich stage then the lean stage.

    The result has "X" and "T" of the outlet, "burning", "temps" (one per stage),
    "stages": [(case, tau, rho, kg of that stage's gas per kg of outlet)] and
    "feed": [(mass fractions of a feed stream, kg of that stream per kg of outlet)]."""
    ct = PW._ct()
    p = spec["p"] * ct.one_atm
    lean = spec.get("lean")
    m_air = PW.secondary_air(gas, spec["fuel"], spec["oxidizer"], spec["phi"], lean) if lean else 0.0
    x = _inlet(gas, spec)
    gas.TPX = spec["t_in"], p, x
    y_in = gas.Y.copy()
    first = _stage(gas, spec["tau"], start[0] if start else None)
    if not lean:
        first["stages"] = [(first, spec["tau"], _density(first, p), 1.0)]
        first["feed"] = [(y_in, 1.0)]
        first["temps"] = [first["T"]]
        return first
    t_air = spec.get("t_air") or spec["t_in"]
    gas.TPX = t_air, p, spec["oxidizer"]
    h_air, y_air = gas.enthalpy_mass, gas.Y.copy()
    gas.TPX = first["T"], p, first["X"]
    w = 1.0 / (1.0 + m_air)
    gas.HPY = w * gas.enthalpy_mass + (1.0 - w) * h_air, p, w * gas.Y + (1.0 - w) * y_air
    second = _stage(gas, spec["lean_tau"], start[1] if start else None)
    second["burning"] = second["burning"] and first["burning"]
    second["stages"] = [(first, spec["tau"], _density(first, p), w),
                        (second, spec["lean_tau"], _density(second, p), 1.0)]
    second["feed"] = [(y_in, w), (y_air, 1.0 - w)]
    second["temps"] = [first["T"], second["T"]]
    return second


def _start_of(res):
    st = [(c["T"], c["X"]) for c, *_ in res["stages"]]
    return st if len(st) > 1 else st[0]


def _solve(gas, spec, base):
    """Warm start from the base state; a cold start if that fails."""
    try:
        return run(gas, spec, _start_of(base) if len(base["stages"]) > 1 else (_start_of(base),))
    except Exception:  # noqa: BLE001 - try once more from equilibrium
        return run(gas, spec)


# ====================================================================
# Changes
# ====================================================================

def operating_changes(spec: dict, phi_step=0.05, p_factor=1.5, t_step=50.0, tau_factor=1.5,
                      air_t_step=100.0) -> list[tuple[str, dict]]:
    """[(label, new spec)] for one operating setting changed at a time, both ways."""
    out = []

    def add(label, **kw):
        out.append((label, {**spec, **kw}))
    lean = spec.get("lean")
    rich = "rich " if lean else ""
    for phi in (spec["phi"] - phi_step, spec["phi"] + phi_step):
        if phi > 0 and (not lean or phi > lean):
            add(f"{rich}phi {spec['phi']:g} -> {phi:g}", phi=round(phi, 6))
    for p in (spec["p"] / p_factor, spec["p"] * p_factor):
        add(f"pressure {spec['p']:g} -> {p:.3g} atm", p=p)
    for t in (spec["t_in"] - t_step, spec["t_in"] + t_step):
        if t >= 250:
            add(f"inlet temperature {spec['t_in']:g} -> {t:g} K", t_in=t)
    for tau in (spec["tau"] / tau_factor, spec["tau"] * tau_factor):
        add(f"{rich}residence time {spec['tau'] * 1e3:.3g} -> {tau * 1e3:.3g} ms", tau=tau)
    if lean:
        for ph in (lean - phi_step, lean + phi_step):
            if 0 < ph < spec["phi"]:
                add(f"lean phi {lean:g} -> {ph:g}", lean=round(ph, 6))
        for tau in (spec["lean_tau"] / tau_factor, spec["lean_tau"] * tau_factor):
            add(f"lean residence time {spec['lean_tau'] * 1e3:.3g} -> {tau * 1e3:.3g} ms", lean_tau=tau)
        t_air = spec.get("t_air") or spec["t_in"]
        for t in (t_air - air_t_step, t_air + air_t_step):
            if t >= 250:
                add(f"added oxidizer temperature {t_air:g} -> {t:g} K", t_air=t)
    return out


def additive_changes(gas, spec: dict, candidates=None, amount=0.01, dilute=0.05) -> list[tuple[str, dict]]:
    """[(label, new spec)] for a small mole fraction of one species mixed into the inlet."""
    by_upper = {s.upper(): s for s in gas.species_names}
    names = []
    for c in (candidates or DEFAULT_ADDITIVES):
        s = by_upper.get(c.upper())
        if s and s not in names:
            names.append(s)
    out = []
    for s in names:
        frac = dilute if s.upper() in DILUENTS else amount
        add = dict(spec.get("additives") or {})
        add[s] = add.get(s, 0.0) + frac
        out.append((f"add {100 * frac:g}% {s} to the inlet", {**spec, "additives": add}))
    return out


def active_reactions(gas, base: dict, targets: list[str], n: int) -> list[int]:
    """The ``n`` reactions with the largest share of the targets' production and destruction."""
    score = [0.0] * gas.n_reactions
    for case, *_ in base["stages"]:
        q = case["q"]
        for t in targets:
            k = gas.species_index(t)
            nu = gas.product_stoich_coeffs[k, :] - gas.reactant_stoich_coeffs[k, :]
            tot = sum(abs(nu[i] * q[i]) for i in range(gas.n_reactions)) or 1.0
            for i in range(gas.n_reactions):
                score[i] += abs(nu[i] * q[i]) / tot
    ranked = sorted(range(gas.n_reactions), key=lambda i: -score[i])
    return [i for i in ranked[:n] if score[i] > 0]


# ====================================================================
# Effects and reasons
# ====================================================================

def intermediates(gas, base: dict, spec: dict, reactions: list[int], n: int, keep: list[str],
                  max_share: float = 0.2) -> list[str]:
    """Species of the most active reactions that are not targets, inlet species or major products.

    Species in more than ``max_share`` of the mechanism's reactions (H, O, OH in most
    mechanisms) are the flame's own radical pool; removing them is not a usable change."""
    from .pathways import parse_composition
    inlet = {s.upper() for s in list(parse_composition(spec["fuel"])) + list(parse_composition(spec["oxidizer"]))}
    inlet |= {s.upper() for s in (spec.get("additives") or {})}
    skip = {s.upper() for s in keep} | inlet | set(DILUENTS)
    major = {gas.species_names[k].upper() for k, x in enumerate(base["X"]) if x > 0.01}
    out = []
    for i in reactions:
        rx = gas.reaction(i)
        for name in list(rx.reactants) + list(rx.products):
            if name != "M" and name.upper() not in skip | major and name not in out \
                    and len(_reactions_of(gas, name)) <= max_share * gas.n_reactions:
                out.append(name)
    return out[:n]


def _reactions_of(gas, name: str) -> list[int]:
    return [i for i in range(gas.n_reactions)
            if name in gas.reaction(i).reactants or name in gas.reaction(i).products]


def _effect(gas, base, res, targets):
    tk = [gas.species_index(t) for t, _ in targets]
    ratio = [(res["X"][k] / base["X"][k]) if base["X"][k] > 0 else float("nan") for k in tk]
    gain = [d * math.log(r) if r > 0 else float("nan") for r, (_, d) in zip(ratio, targets)]
    return {"ratio": ratio, "gain": gain, "dT": [a - b for a, b in zip(res["temps"], base["temps"])],
            "burning": bool(res["burning"]),
            "ppm": [res["X"][k] * 1e6 for k in tk]}


def contributions(gas, res, target: str) -> list[tuple[int, int, float]]:
    """[(stage, reaction, ppm of the outlet)] that each reaction adds to the target in each stage."""
    k = gas.species_index(target)
    nu = gas.product_stoich_coeffs[k, :] - gas.reactant_stoich_coeffs[k, :]
    w_out = res["mw_out"]
    out = []
    for si, (case, tau, rho, wt) in enumerate(res["stages"]):
        q = case["q"]
        for i in range(gas.n_reactions):
            if nu[i] and q[i]:
                out.append((si, i, 1e6 * w_out * tau * nu[i] * q[i] / rho * wt))
    return out


def feed_ppm(gas, res, target: str) -> float:
    """ppm of the outlet that the feed streams carry in as ``target``; this plus the sum of
    ``contributions`` is the outlet mole fraction of ``target`` in ppm."""
    k = gas.species_index(target)
    return 1e6 * res["mw_out"] * sum(wt * y[k] for y, wt in res["feed"]) / gas.molecular_weights[k]


def _route(gas, i: int, target: str) -> str:
    """'NO <-> NO2': the species on the other side of reaction i that share the target's heavy atoms."""
    comp = gas.species(target).composition
    heavy = {e for e, n in comp.items() if n and e != "H"} or {"H"}
    rx = gas.reaction(i)
    side = rx.products if target in rx.reactants else rx.reactants
    other = sorted({s for s in side if s != "M" and s != target
                    and any(gas.species(s).composition.get(e, 0) for e in heavy)})
    return f"{target} <-> {' + '.join(other) if other else 'other'}"


def reasons(gas, base, res, target: str, top: int = 3) -> list[dict]:
    """Routes whose net contribution to ``target`` changed most between ``base`` and ``res``,
    with the net change made in each stage (``net_ppm``).

    A reaction's contribution is 1e6 W wt m: W the outlet molar mass, wt the kg of stage gas
    per kg of outlet and m the mol of target the reaction makes per kg of stage gas. Its change
    splits exactly into W' wt' (m' - m), the change in the chemistry, and (W' wt' - W wt) m, the
    change from mixing alone. More added oxidizer, for example, dilutes the rich stage's gas in
    the outlet but does not change the rich stage. The routes and the stage totals hold the first
    part; ``net_ppm["dilution"]`` holds the second, summed over all reactions. ``net_ppm["feed"]``
    is the change in what the feed streams carry in, given when either case feeds the target.
    The parts of ``net_ppm`` add up to the change of the outlet ppm.

    The reactions are grouped by stage and by the species the target is exchanged with
    (NO <-> NO2, NO <-> N, ...), so a fast cycle such as NO + O -> NO2, H + NO2 -> NO + OH
    shows only its net effect."""
    a = {(s, i): v for s, i, v in contributions(gas, base, target)}
    b = {(s, i): v for s, i, v in contributions(gas, res, target)}
    names = ["rich", "lean"] if len(base["stages"]) == 2 else ["reactor"]
    scale = [res["mw_out"] * sb[3] / (base["mw_out"] * sa[3]) for sa, sb in zip(base["stages"], res["stages"])]
    groups = {}
    for key in set(a) | set(b):
        s_, i = key
        g = groups.setdefault((s_, _route(gas, i, target)), {"base": 0.0, "change": 0.0, "rx": []})
        d = b.get(key, 0.0) - scale[s_] * a.get(key, 0.0)
        g["base"] += a.get(key, 0.0)
        g["change"] += d
        g["rx"].append((d, gas.reaction(i).equation))
    ranked = sorted(groups.items(), key=lambda kv: -abs(kv[1]["change"]))[:top]
    net = {"dilution": sum((scale[s_] - 1.0) * v for (s_, _), v in a.items())}
    net.update({names[k]: sum(g["change"] for (s_, _), g in groups.items() if s_ == k) for k in range(len(names))})
    fa, fb = feed_ppm(gas, base, target), feed_ppm(gas, res, target)
    if max(fa, fb) > 1e-9:
        net = {"feed": fb - fa, **net}
    return {"net_ppm": net,
            "routes": [{"stage": names[s_], "route": route, "base_ppm": g["base"], "change_ppm": g["change"],
                        "reactions": [eq for d, eq in sorted(g["rx"], key=lambda x: -abs(x[0]))[:2]]}
                       for (s_, route), g in ranked]}


# ====================================================================
# The analysis
# ====================================================================

def levers(mechanism: str, targets: list[str], fuel: str, oxidizer: str = PW.DEFAULT_OXIDIZER,
           phi: float = 1.0, p: float = 1.0, t_in: float = 600.0, tau: float = 0.01,
           lean: float | None = None, lean_tau: float = 0.01, t_air: float | None = None,
           additives=None, amount: float = 0.01, dilute: float = 0.05, max_rates: int = 40,
           steps: int = 3, top: int = 5, thermo_file: str | None = None, gas=None) -> dict:
    """Rank the ways to move the targets; see the module docstring."""
    tg = parse_targets(targets)
    gas = gas if gas is not None else PW.load_mechanism(mechanism, thermo_file)
    for t, _ in tg:
        gas.species_index(t)                    # raises on an unknown name
    spec = {"fuel": fuel, "oxidizer": oxidizer, "phi": phi, "p": p, "t_in": t_in, "tau": tau,
            "lean": lean, "lean_tau": lean_tau, "t_air": t_air, "additives": {}}
    base = run(gas, spec)
    if not base["burning"]:
        raise RuntimeError("the base case does not burn; choose a richer, hotter or longer case")
    names = [t for t, _ in tg]

    def evaluate(changes, ref, ref_spec):
        rows = []
        for label, new in changes:
            try:
                res = _solve(gas, new, ref)
            except Exception as e:  # noqa: BLE001 - a case that fails is reported, not fatal
                rows.append({"change": label, "error": str(e)[:120]})
                continue
            rows.append({"change": label, "spec": new, **_effect(gas, ref, res, tg), "_res": res})
        ok = [r for r in rows if "error" not in r and r["burning"]]
        ok.sort(key=lambda r: -r["gain"][0])
        bad = [r for r in rows if r not in ok]
        return ok, bad

    op_ok, op_bad = evaluate(operating_changes(spec), base, spec)
    ad_ok, ad_bad = evaluate(additive_changes(gas, spec, additives, amount, dilute), base, spec)

    rate_rows = []
    for i in active_reactions(gas, base, names, max_rates):
        gas.set_multiplier(2.0, i)
        try:
            res = _solve(gas, spec, base)
            rate_rows.append({"reaction": gas.reaction(i).equation, "index": i, **_effect(gas, base, res, tg)})
        except Exception:  # noqa: BLE001
            pass
        finally:
            gas.set_multiplier(1.0, i)
    for r in rate_rows:
        r["log_sens"] = [math.log(x) / math.log(2.0) if x > 0 else float("nan") for x in r["ratio"]]
    rate_rows = [r for r in rate_rows if r["burning"]]
    rate_rows.sort(key=lambda r: -abs(r["log_sens"][0]))

    # promote x10 and remove the most sensitive reactions; remove intermediate species
    def with_multipliers(label, mult):
        try:
            for i, m in mult.items():
                gas.set_multiplier(m, i)
            res = _solve(gas, spec, base)
            return {"change": label, **_effect(gas, base, res, tg), "_res": res}
        except Exception as e:  # noqa: BLE001
            return {"change": label, "error": str(e)[:120]}
        finally:
            for i in mult:
                gas.set_multiplier(1.0, i)
    chem = []
    for r in rate_rows[:top]:
        i = r["index"]
        for label, m in ((f"promote x10: {r['reaction']}", 10.0), (f"remove: {r['reaction']}", 0.0)):
            chem.append(with_multipliers(label, {i: m}))
    for name in intermediates(gas, base, spec, active_reactions(gas, base, names, max_rates), top, names):
        rx = _reactions_of(gas, name)
        chem.append(with_multipliers(f"remove species {name} ({len(rx)} reactions off)", {i: 0.0 for i in rx}))
    chem_ok = sorted([r for r in chem if "error" not in r and r["burning"]], key=lambda r: -r["gain"][0])
    chem_bad = [r for r in chem if r not in chem_ok]
    for r in chem_ok[:3]:
        r["why"] = reasons(gas, base, r["_res"], names[0])

    best = sorted(op_ok + ad_ok, key=lambda r: -r["gain"][0])[:top]
    for r in best:
        r["why"] = reasons(gas, base, r["_res"], names[0])

    # recipe: apply the best change that keeps every other target within 10%, then rank again
    recipe, cur, cur_spec = [], base, spec
    for _ in range(steps):
        changes = operating_changes(cur_spec) + additive_changes(gas, cur_spec, additives, amount, dilute)
        ok, _ = evaluate(changes, cur, cur_spec)
        ok = [r for r in ok if r["gain"][0] >= MIN_GAIN and all(g >= -WORSE for g in r["gain"][1:])]
        if not ok:
            break
        r = ok[0]
        total = r["spec"].get("additives") or {}
        label = r["change"] + (f" (now {', '.join(f'{100 * v:g}% {k}' for k, v in total.items())})"
                               if r["change"].startswith("add ") else "")
        recipe.append({"change": label, "ppm": r["ppm"], "temps": r["_res"]["temps"],
                       "why": reasons(gas, cur, r["_res"], names[0])})
        cur, cur_spec = r["_res"], r["spec"]

    def clean(rows):
        return [{k: v for k, v in r.items() if k not in ("_res", "spec")} for r in rows]
    return {"mechanism": mechanism, "fuel": fuel, "oxidizer": oxidizer, "targets": names,
            "directions": ["up" if d > 0 else "down" for _, d in tg],
            "base": {"spec": {k: v for k, v in spec.items() if k != "additives"},
                     "ppm": [base["X"][gas.species_index(t)] * 1e6 for t in names], "temps": base["temps"]},
            "n_species": gas.n_species, "n_reactions": gas.n_reactions,
            "operating": clean(op_ok), "operating_failed": clean(op_bad),
            "additives": clean(ad_ok), "additives_failed": clean(ad_bad),
            "rates": rate_rows, "chemistry": clean(chem_ok), "chemistry_failed": clean(chem_bad),
            "best": clean(best), "recipe": recipe}


# ====================================================================
# Text report
# ====================================================================

def _pct(r):
    return "   n/a" if not r == r else f"{100 * (r - 1):+6.0f}%"


def _more(rows, top):
    return [f"  ({len(rows) - top} more in the JSON output, or raise --top)"] if len(rows) > top else []


def _row(label, eff, names, dirs, width=44):
    worse = [n for n, g, d in zip(names[1:], eff["gain"][1:], dirs[1:]) if g < -WORSE]
    better_all = all(g > 0 for g in eff["gain"])
    note = "all targets better" if better_all else (f"{', '.join(worse)} worse" if worse else "")
    dT = "/".join(f"{x:+.0f}" for x in eff["dT"]) + " K"
    return f"  {label:{width}s} " + " ".join(f"{_pct(r):>9s}" for r in eff["ratio"]) + f"  {dT:>12s}  {note}"


def report(res: dict, top: int = 10) -> str:
    names, dirs = res["targets"], res["directions"]
    b = res["base"]
    s = b["spec"]
    where = (f"rich phi {s['phi']:g} ({s['tau'] * 1e3:g} ms), oxidizer added to phi {s['lean']:g} "
             f"({s['lean_tau'] * 1e3:g} ms)" if s.get("lean") else f"phi {s['phi']:g}, {s['tau'] * 1e3:g} ms")
    T = "/".join(f"{x:.0f}" for x in b["temps"])
    L = [f"{res['mechanism']}: {res['n_species']} species, {res['n_reactions']} reactions",
         f"fuel {res['fuel']}, oxidizer {res['oxidizer']}, {where}, {s['p']:g} atm, inlet {s['t_in']:g} K",
         f"base: T {T} K, " + ", ".join(f"{n} {v:.4g} ppm" for n, v in zip(names, b["ppm"])),
         "goal: " + ", ".join(f"{n} {d}" for n, d in zip(names, dirs)) + f" (ranked by {names[0]})", ""]
    head = f"  {'change':44s} " + " ".join(f"{n:>9s}" for n in names) + f"  {'T change':>12s}"
    L += ["1. Operating changes, one at a time", head]
    L += [_row(r["change"], r, names, dirs) for r in res["operating"][:top]] + _more(res["operating"], top)
    L += [f"  {r['change']}: {'blew out' if 'error' not in r else 'failed'}" for r in res["operating_failed"]]
    L += ["", "2. Additions to the inlet", head]
    L += [_row(r["change"], r, names, dirs) for r in res["additives"][:top]] + _more(res["additives"], top)
    L += [f"  {r['change']}: {'blew out' if 'error' not in r else 'failed'}" for r in res["additives_failed"]]
    L += ["", f"3. Chemistry: one rate doubled (d ln {names[0]} / d ln k; "
              f"a {'negative' if dirs[0] == 'down' else 'positive'} value means speeding the step helps)",
          f"  {'reaction':44s} " + " ".join(f"{n:>9s}" for n in names) + f"  {'T change':>12s}"]
    for r in res["rates"][:top]:
        dT = "/".join(f"{x:+.0f}" for x in r["dT"]) + " K"
        L.append(f"  {r['reaction']:44s} " + " ".join(f"{x:+9.2f}" for x in r["log_sens"]) + f"  {dT:>12s}")
    L += _more(res["rates"], top)
    L += ["", f"4. Chemistry changes, ranked by {names[0]} (promote = rate x10, remove = rate 0)", head]
    L += [_row(r["change"][:44], r, names, dirs) for r in res["chemistry"][:2 * top]] + _more(res["chemistry"], 2 * top)
    L += [f"  {r['change'][:44]}: {'blew out' if 'error' not in r else 'failed'}" for r in res["chemistry_failed"]]
    L += ["", f"5. Why the best changes move {names[0]} (ppm of the outlet; dilution is the change from mixing "
              f"alone, the stage totals and routes are the change in the chemistry)"]
    for r in res["best"] + res["chemistry"][:3]:
        net = ", ".join(f"{k} {v:+.3g}" for k, v in r["why"]["net_ppm"].items())
        L.append(f"  {r['change']} ({_pct(r['ratio'][0]).strip()} {names[0]}; net change, ppm of the outlet: {net})")
        L += [f"    {w['change_ppm']:+9.3g} ppm  {w['stage']:7s} {w['route']:24s} (was {w['base_ppm']:+.3g})  "
              f"mainly {'; '.join(w['reactions'])}" for w in r["why"]["routes"]]
    L += ["", "6. Recipe from operating changes and additions (best change that keeps the other targets "
              "within 10%, applied in turn)"]
    if not res["recipe"]:
        L.append("  no change gains 2% without a trade-off")
    prev = b["ppm"]
    for k, st in enumerate(res["recipe"], 1):
        L.append(f"  {k}. {st['change']}: " + ", ".join(f"{n} {a:.4g} -> {c:.4g} ppm" for n, a, c in
                                                        zip(names, prev, st["ppm"]))
                 + ", T " + "/".join(f"{x:.0f}" for x in st["temps"]) + " K")
        w = st["why"]["routes"][0] if st["why"]["routes"] else None
        if w:
            L.append(f"     mainly {w['route']} in the {w['stage']} ({w['change_ppm']:+.3g} ppm), "
                     f"through {w['reactions'][0]}")
        prev = st["ppm"]
    return "\n".join(L)
