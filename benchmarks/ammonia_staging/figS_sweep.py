"""Supplementary figures of the sweep: the decomposition at more pressures and at changed reactor settings.

Usage: python figS_sweep.py pressure     (Fig. S3: 1 to 40 atm)
       python figS_sweep.py robustness   (Fig. S4: one reactor setting changed at a time, 1 and 20 atm)

Reads data/sweep_scan.json and data/sweep_atoms.json (sweep_batch.py). Writes figures/figS_pressure or
figures/figS_robustness (.pdf, .png and _caption.tex). Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator  # noqa: E402
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

import sweep_batch as SB  # noqa: E402
from figure_colours import CORE, OUTLIERS  # noqa: E402

HERE = pathlib.Path(__file__).parent
SCAN = json.load(open(HERE / "data" / "sweep_scan.json"))
ATOMS = json.load(open(HERE / "data" / "sweep_atoms.json"))
SETTINGS = {s["name"]: s for s in SB.settings()}
WHICH = sys.argv[1]


def rows(name, core=True):
    return [x for x in ATOMS if x["setting"] == name and (x["folder"] not in OUTLIERS) == core]


def summary(name):
    xs = rows(name)
    assert len(xs) == 29 and all("error" not in x and x["burning"] for x in xs), name
    f, s, y = ([x[k] for x in xs] for k in ("oxidized", "survival", "to_NO"))
    lf, ls, ly = ([math.log(v) for v in v_] for v_ in (f, s, y))
    vy = statistics.pvariance(ly)
    return {"phi": xs[0]["phi"], "f": f, "s": s, "NO": [x["NO_ppm"] for x in xs],
            "sd_ratio": statistics.pstdev(ls) / statistics.pstdev(lf),
            "share_s": statistics.pvariance(ls) / vy, "share_f": statistics.pvariance(lf) / vy,
            "air_max": max(1 - x["to_NO"] / x["NOx_share_mass_balance"] for x in xs)}


def band(ax, x, ys, log=False):
    lo = [min(v) for v in ys]
    hi = [max(v) for v in ys]
    med = [statistics.median(v) for v in ys]
    ax.fill_between(x, lo, hi, color=COLOURS["grey_points"], alpha=0.30, lw=0, zorder=1)
    ax.plot(x, med, color=CORE["colour"], lw=OUTLINE_PT, marker=CORE["marker"], ms=9, zorder=3)
    return lo, hi, med


def label(ax, x, y, text, colour, ha="left", va="top", transform=None):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6,
            transform=transform or ax.transAxes)


def no_burn():
    return sorted({(x["folder"], x["setting"], c["phi"]) for x in SCAN for c in x["cases"]
                   if "error" in c or not (c["burn1"] and c["burn2"])})


use_prosper_style()
if WHICH == "pressure":
    names = [n for n in SETTINGS if n.startswith("base")]
    P = [SETTINGS[n]["p"] for n in names]
    S = {n: summary(n) for n in names}
    fig, axes = plt.subplots(2, 2, figsize=(180 * MM, 160 * MM), sharex=True)
    spec = [(axes[0][0], "NO", "Outlet NO (ppm)", (100, 5000), True, 1),
            (axes[0][1], "f", "$f_\\mathrm{ox}$ (%)", (15, 55), False, 100),
            (axes[1][0], "s", "$s$ (%)", (0.1, 10), True, 100)]
    out_vals = {}
    for ax, key, ylab, ylim, log, scale in spec:
        lo, hi, med = band(ax, P, [[scale * v for v in S[n][key]] for n in names])
        vals = lo + hi
        for folder, st in OUTLIERS.items():
            y = []
            for n in names:
                x = next(r for r in rows(n, core=False) if r["folder"] == folder)
                y.append(scale * {"NO": x["NO_ppm"], "f": x["oxidized"], "s": x["survival"]}[key])
            ax.plot(P, y, color=st["colour"], ls=st["ls"], lw=OUTLINE_PT, marker=st["marker"], ms=8, zorder=4)
            vals += y
            out_vals[(folder, key)] = y
        assert all(ylim[0] <= v <= ylim[1] for v in vals), (key, min(vals), max(vals))
        ax.set_ylim(*ylim)
        ax.set_ylabel(ylab)
        if log:
            ax.set_yscale("log")
            tv = {"NO": [100, 300, 1000, 3000], "s": [0.1, 0.3, 1, 3, 10]}[key]
            ax.yaxis.set_major_locator(FixedLocator(tv))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.set_yticklabels([f"{t:,g}" for t in tv])
        else:
            ax.yaxis.set_major_locator(FixedLocator([20, 30, 40, 50]))
    ax = axes[1][1]
    sd = [S[n]["sd_ratio"] for n in names]
    ax.plot(P, sd, color=CORE["colour"], lw=OUTLINE_PT, marker=CORE["marker"], ms=9, zorder=3)
    ax.set_ylim(0, 12)
    ax.yaxis.set_major_locator(FixedLocator([0, 4, 8, 12]))
    ax.set_ylabel("SD of ln $s$ / SD of ln $f_\\mathrm{ox}$")
    for a in axes.flat:
        a.set_xscale("log")
        a.set_xlim(0.85, 47)
        a.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 40]))
        a.xaxis.set_minor_locator(NullLocator())
        a.xaxis.set_minor_formatter(NullFormatter())
        a.set_xticklabels(["1", "2", "5", "10", "20", "40"])
    for a in axes[1]:
        a.set_xlabel("Pressure (atm)")
    label(axes[0][1], 0.04, 0.58, "29 mechanisms,\nmedian and range", CORE["colour"])
    label(axes[0][1], 0.97, 0.03, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"],
          ha="right", va="bottom")
    label(axes[1][0], 0.97, 0.96, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"], ha="right")
    label(axes[1][0], 0.04, 0.04, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"], va="bottom")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.08, hspace=0.04)
    name = "figS_pressure"
    ren_air = {n: 1 - next(x for x in rows(n, core=False) if x["folder"] == "277_Ren_2026")["to_NO"]
               / next(x for x in rows(n, core=False) if x["folder"] == "277_Ren_2026")["NOx_share_mass_balance"]
               for n in names}
    phis = {n: S[n]["phi"] for n in names}
    groups = []
    for v in sorted(set(phis.values()), reverse=True):
        ps = ", ".join("%g" % SETTINGS[n]["p"] for n in names if phis[n] == v)
        groups.append(f"{v:.2f} at {ps}~atm")
    phi_text = " and ".join(groups)
    body = rf"""The staged reactor of Fig.~\ref{{fig:staging_optimum}} at {', '.join(f'{p:g}' for p in P[:-1])} and
{P[-1]:g}~atm, with the fuel nitrogen followed by the chain at the rich $\phi$ where most core mechanisms give the
least NO ({phi_text}). The band is the range and the black line the median of the 29 core mechanisms. The core
mechanisms oxidize {100 * min(min(S[n]['f']) for n in names):.0f} to {100 * max(max(S[n]['f']) for n in names):.0f}\%
of the fuel nitrogen at every pressure, while the surviving share falls from {100 * statistics.median(S[names[0]]['s']):.2f}\%
at {P[0]:g}~atm to {100 * statistics.median(S[names[-1]]['s']):.2f}\% at {P[-1]:g}~atm (medians). The standard deviation
of $\ln s$ across the core mechanisms is {min(sd):.1f} to {max(sd):.1f} times that of $\ln f_\mathrm{{ox}}$, and $s$
carries {100 * min(S[n]['share_s'] for n in names):.0f} to {100 * max(S[n]['share_s'] for n in names):.0f}\% of the
variance of $\ln y$ at every pressure. The nitrogen of the air adds at most {100 * max(S[n]['air_max'] for n in names):.2f}\%
of the NO and NO$_2$ in the core mechanisms. In Ren~2026 it adds {', '.join(f'{100 * ren_air[n]:.0f}' for n in names[1:-1])}
and {100 * ren_air[names[-1]]:.0f}\% from {P[1]:g} to {P[-1]:g}~atm."""
    caption_label = "fig:S_pressure"
else:
    order = [None, ("tau_rich", 0.02), ("tau_rich", 0.10), ("tau_lean", 0.005), ("tau_lean", 0.02), ("T_in", 300.0),
             ("T_in", 800.0), ("phi_lean", 0.4), ("phi_lean", 0.7)]
    text = {None: "Base case", ("tau_rich", 0.02): "Rich stage 20 ms", ("tau_rich", 0.10): "Rich stage 100 ms",
            ("tau_lean", 0.005): "Lean stage 5 ms", ("tau_lean", 0.02): "Lean stage 20 ms",
            ("T_in", 300.0): "Inlet 300 K", ("T_in", 800.0): "Inlet 800 K",
            ("phi_lean", 0.4): "Overall $\\phi$ 0.4", ("phi_lean", 0.7): "Overall $\\phi$ 0.7"}

    def setting(change, p):
        return f"base {p:g} atm" if change is None else f"{change[0]} {change[1]:g}, {p:g} atm"
    S = {(c, p): summary(setting(c, p)) for c in order for p in (1.0, 20.0)}
    fig = plt.figure(figsize=(180 * MM, 155 * MM), layout="none")
    x0, w, gap, bottom, height = 0.305, 0.16, 0.05, 0.185, 0.695
    axes = [fig.add_axes([x0 + k * (w + gap), bottom, w, height]) for k in range(3)]
    n = len(order)
    ypos = {c: n - 1 - i for i, c in enumerate(order)}
    OFF = {1.0: 0.18, 20.0: -0.18}
    STYLE = {1.0: dict(mfc=CORE["colour"], ls="-"), 20.0: dict(mfc="white", ls=(0, (3, 1.5)))}
    for p in (1.0, 20.0):
        for c in order:
            y = ypos[c] + OFF[p]
            d = S[(c, p)]
            for ax, vals, scale in ((axes[0], d["f"], 100), (axes[1], d["s"], 100)):
                v = [scale * u for u in vals]
                ax.plot([min(v), max(v)], [y, y], color=CORE["colour"], lw=CURVE_PT, ls=STYLE[p]["ls"], zorder=2,
                        solid_capstyle="butt")
                ax.plot([statistics.median(v)], [y], marker="o", ms=10, mec=CORE["colour"], mew=2.2,
                        mfc=STYLE[p]["mfc"], ls="none", zorder=3)
            axes[2].plot([100 * d["share_s"]], [y], marker="o", ms=10, mec=CORE["colour"], mew=2.2,
                         mfc=STYLE[p]["mfc"], ls="none", zorder=3)
    limits = [(26, 54), (0.07, 6), (-20, 220)]
    for ax, lim, key in zip(axes, limits, ("f", "s", None)):
        if key:
            vals = [100 * u for d in S.values() for u in d[key]]
        else:
            vals = [100 * d["share_s"] for d in S.values()]
        assert all(lim[0] <= v <= lim[1] for v in vals), (key, min(vals), max(vals))
        ax.set_xlim(*lim)
        ax.set_ylim(-0.6, n - 0.4)
        ax.yaxis.set_major_locator(FixedLocator(list(range(n))))
        ax.tick_params(axis="y", which="both", length=0)
        ax.set_yticklabels([])
    axes[0].xaxis.set_major_locator(FixedLocator([30, 40, 50]))
    axes[1].set_xscale("log")
    axes[1].xaxis.set_major_locator(FixedLocator([0.1, 1]))
    axes[1].xaxis.set_minor_formatter(NullFormatter())
    axes[1].set_xticklabels(["0.1", "1"])
    axes[2].xaxis.set_major_locator(FixedLocator([0, 100, 200]))
    axes[2].axvline(100, color=CORE["colour"], lw=CURVE_PT, ls=(0, (1, 1.5)), zorder=1)
    axes[0].set_xlabel("$f_\\mathrm{ox}$ (%)")
    axes[1].set_xlabel("$s$ (%)")
    axes[2].set_xlabel("Var share\nof ln $s$ (%)")
    for c in order:
        fig.text(x0 - 0.012, bottom + height * (ypos[c] + 0.6) / n, text[c], fontsize=ANNOT_PT, fontweight="bold",
                 ha="right", va="center")
        phi = f"{S[(c, 1.0)]['phi']:.2f}\n{S[(c, 20.0)]['phi']:.2f}"
        fig.text(x0 + 3 * w + 2 * gap + 0.012, bottom + height * (ypos[c] + 0.6) / n, phi, fontsize=ANNOT_PT,
                 ha="left", va="center", linespacing=1.0)
    fig.text(x0 + 3 * w + 2 * gap + 0.012, bottom + height + 0.012, "best\n$\\phi$", fontsize=ANNOT_PT,
             fontweight="bold", ha="left", va="bottom", linespacing=1.0)
    key_y = bottom + height + 0.045
    for kx, fill, word in ((0.03, "black", "1 atm, solid"), (0.33, "white", "20 atm, dashed")):
        fig.add_artist(Line2D([kx], [key_y], marker="o", ms=10, mec="black", mew=2.2, mfc=fill,
                              transform=fig.transFigure))
        fig.text(kx + 0.022, key_y, word, fontsize=ANNOT_PT, fontweight="bold", ha="left", va="center")
    name = "figS_robustness"
    nb = no_burn()
    assert all(s == "T_in 300, 20 atm" for _, s, _ in nb), nb
    labels = {"152_Martinsen_2027": "Martinsen~2027", "165_Wang_2026": "Wang~2026c"}
    nb_text = []
    for f in sorted({f for f, _, _ in nb}):
        ph = sorted(phi for g, _, phi in nb if g == f)
        nb_text.append(f"{labels[f]} at rich $\\phi$ " + (f"{ph[0]:g}" if len(ph) == 1 else f"{ph[0]:g} to {ph[-1]:g}"))
    share = [100 * d["share_s"] for d in S.values()]
    sharef = [100 * d["share_f"] for d in S.values()]
    air = max((d["air_max"], c, p) for (c, p), d in S.items())
    air_text = text[air[1]][0].lower() + text[air[1]][1:]
    body = rf"""The decomposition of Eq.~\eqref{{eq:split}} when one setting of the staged reactor is changed from the base
case (rich stage 50~ms, lean stage 10~ms, inlet 600~K, overall $\phi$ 0.5), at 1~atm (filled markers, solid lines) and
20~atm (open markers, dashed lines). For each setting the rich $\phi$ is the one where most core mechanisms give the
least NO in a scan of $\phi$ 1.0 to 1.4 (right column, 1~atm above 20~atm). Each line spans the 29 core mechanisms and
its marker is their median. The right panel is the share of the variance of $\ln y$ across the core mechanisms that
$\ln s$ carries (Eq.~\eqref{{eq:variance}}); the dotted line marks 100\%. It is {min(share):.0f} to {max(share):.0f}\% in every
case, and the share of $\ln f_\mathrm{{ox}}$ is {min(sharef):.0f} to {max(sharef):.0f}\%. The nitrogen of the air adds at
most {100 * air[0]:.1f}\% of the NO and NO$_2$ of a core mechanism ({air_text}, {air[2]:g}~atm).
With an inlet of 300~K at 20~atm, {len(nb)} cases of the scan do not burn in the rich stage
({' and '.join(nb_text)});
the best $\phi$ of that setting is 1.05, where all mechanisms burn."""
    caption_label = "fig:S_robustness"

for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / name)
caption = rf"""% Written by figS_sweep.py from data/sweep_scan.json and data/sweep_atoms.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{{{name}.pdf}}
\caption{{{body}}}
\label{{{caption_label}}}
\end{{figure}}
"""
(HERE / "figures" / f"{name}_caption.tex").write_text(caption)
print(caption)
