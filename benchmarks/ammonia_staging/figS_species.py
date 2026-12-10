"""Supplementary figures of the staged scan: species other than outlet NO against the rich phi.

Usage: python figS_species.py outlet   (Fig. S1: outlet N2O, NH3 and NO2)
       python figS_species.py rich     (Fig. S2: NO and NH3 leaving the rich stage)

Reads data/staged_scan.json (staged_batch.py). Writes figures/figS_outlet_species or
figures/figS_rich_stage (.pdf, .png and _caption.tex). Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter  # noqa: E402
from prosper_style import ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import CORE, OUTLIERS  # noqa: E402

HERE = pathlib.Path(__file__).parent
R = json.load(open(HERE / "data" / "staged_scan.json"))
PRESSURES = (1.0, 20.0)
WHICH = sys.argv[1]
TEX = {"NO": "NO", "N2O": "N$_2$O", "NH3": "NH$_3$", "NO2": "NO$_2$"}
if WHICH == "outlet":
    ROWS = [("out_ppm", "N2O", (1e-3, 100)), ("out_ppm", "NH3", (1e-2, 1000)), ("out_ppm", "NO2", (0.3, 100))]
    NAME, SIZE = "figS_outlet_species", (180 * MM, 222 * MM)
else:
    ROWS = [("rich_ppm", "NO", (10, 3e4)), ("rich_ppm", "NH3", (10, 1e5))]
    NAME, SIZE = "figS_rich_stage", (180 * MM, 160 * MM)


def curve(r, p, where, sp):
    cs = sorted((c for c in r["cases"] if c["p"] == p), key=lambda c: c["phi"])
    assert all("error" not in c and c["burn1"] and c["burn2"] for c in cs), r["folder"]
    if sp not in cs[0][where]:
        return None
    return [c["phi"] for c in cs], [c[where][sp] for c in cs]


def ticks(lo, hi):
    vals, v = [], 1e-3
    while v <= hi * 1.0001:
        if v >= lo * 0.9999:
            vals.append(v)
        v *= 10
    return vals


def fmt(v):
    return f"{v:,.0f}" if v >= 1 else f"{v:g}"


use_prosper_style()
fig, axes = plt.subplots(len(ROWS), 2, figsize=SIZE, sharex=True, sharey="row")
facts = {}
for i, (where, sp, ylim) in enumerate(ROWS):
    for j, p in enumerate(PRESSURES):
        ax = axes[i][j]
        core = [c for c in (curve(r, p, where, sp) for r in R if r["folder"] not in OUTLIERS) if c]
        phis = core[0][0]
        lo = [min(c[1][k] for c in core) for k in range(len(phis))]
        hi = [max(c[1][k] for c in core) for k in range(len(phis))]
        med = [statistics.median(c[1][k] for c in core) for k in range(len(phis))]
        ax.fill_between(phis, lo, hi, color=COLOURS["grey_points"], alpha=0.30, lw=0, zorder=1)
        ax.plot(phis, med, color=CORE["colour"], lw=OUTLINE_PT, zorder=3)
        f = facts.setdefault(f"{sp} {p:g}", {"n": len(core), "phi": phis, "lo": lo, "hi": hi, "med": med})
        vals = lo + hi
        for folder, st in OUTLIERS.items():
            c = curve(next(r for r in R if r["folder"] == folder), p, where, sp)
            ax.plot(*c, color=st["colour"], ls=st["ls"], lw=OUTLINE_PT, zorder=2)
            f[folder] = c[1]
            vals += c[1]
        assert all(ylim[0] <= v <= ylim[1] for v in vals), (sp, p, min(vals), max(vals))
        ax.set_yscale("log")
        ax.set_ylim(*ylim)
        tv = ticks(*ylim)
        ax.yaxis.set_major_locator(FixedLocator(tv))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_yticklabels([fmt(v) for v in tv])
        ax.set_xlim(0.98, 1.42)
        ax.xaxis.set_major_locator(FixedLocator([1.0, 1.1, 1.2, 1.3, 1.4]))
        if i == 0:
            ax.text(0.5, 1.04, f"{p:g} atm", transform=ax.transAxes, fontsize=ANNOT_PT + 2, fontweight="bold",
                    va="bottom", ha="center", color="black")
        if i == len(ROWS) - 1:
            ax.set_xlabel("Rich-stage $\\phi$")
    prefix = "Outlet" if where == "out_ppm" else "Rich-stage"
    axes[i][0].set_ylabel(f"{prefix} {TEX[sp]}\n(ppm)")


def label(ax, x, y, text, colour, ha="left", va="top"):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6,
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))


n_core = facts[f"{ROWS[0][1]} 1"]["n"]
if WHICH == "outlet":
    label(axes[0][1], 1.405, 0.015, f"{n_core} mechanisms,\nmedian and range", CORE["colour"], ha="right",
          va="bottom")
    label(axes[0][0], 1.405, 0.0013, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"],
          ha="right", va="bottom")
    label(axes[1][0], 1.03, 800, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"])
    label(axes[2][1], 1.405, 0.36, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"],
          ha="right", va="bottom")
    label(axes[2][1], 1.005, 90, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"])
else:
    label(axes[0][1], 1.405, 25000, f"{n_core} mechanisms,\nmedian and range", CORE["colour"], ha="right")
    label(axes[0][0], 1.405, 25000, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"], ha="right")
    label(axes[0][0], 1.405, 11, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"],
          ha="right", va="bottom")
    label(axes[1][0], 1.005, 80000, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"])
fig.get_layout_engine().set(w_pad=0.02, h_pad=0.04, wspace=0.08, hspace=0.06)
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / NAME)

MODE = {1.0: 1.15, 20.0: 1.10}   # the best rich phi of most core mechanisms (Fig. 1)


def at_mode(sp, p, what):
    f = facts[f"{sp} {p:g}"]
    return f[what][f["phi"].index(MODE[p])]


def rng(sp, p, digits):
    return f"{at_mode(sp, p, 'lo'):,.{digits}f} to {at_mode(sp, p, 'hi'):,.{digits}f}"


if WHICH == "outlet":
    no2_missing = [r["folder"] for r in R if r["folder"] not in OUTLIERS and "NO2" not in r["cases"][0]["out_ppm"]]
    assert no2_missing == ["152_Martinsen_2027"], no2_missing
    ren_n2o = max(max(facts[f"N2O {p:g}"]["277_Ren_2026"]) for p in PRESSURES)
    ren_nh3 = facts["NH3 1"]["277_Ren_2026"][facts["NH3 1"]["phi"].index(MODE[1.0])]
    body = rf"""Outlet N$_2$O, NH$_3$ and NO$_2$ of the staged reactor of Fig.~\ref{{fig:staging_optimum}} against the rich
$\phi$, for the {len(R)} mechanisms. The band is the range and the black line the median of the core
mechanisms ({n_core} for N$_2$O and NH$_3$, {facts['NO2 1']['n']} for NO$_2$, because Martinsen~2027 has no
NO$_2$). At the rich $\phi$ of least NO ({MODE[1.0]:g} at 1~atm and {MODE[20.0]:g} at 20~atm) the core mechanisms give
{rng('N2O', 1.0, 1)}~ppm N$_2$O at 1~atm and {rng('N2O', 20.0, 1)}~ppm at 20~atm, {rng('NH3', 1.0, 2)}~ppm NH$_3$
at 1~atm and {rng('NH3', 20.0, 2)}~ppm at 20~atm, and {rng('NO2', 1.0, 1)}~ppm NO$_2$ at 1~atm and
{rng('NO2', 20.0, 1)}~ppm at 20~atm. Ren~2026 gives at most {ren_n2o:.2f}~ppm N$_2$O and
{ren_nh3:.0f}~ppm NH$_3$ at $\phi$ {MODE[1.0]:g} and 1~atm."""
    label_tex = "fig:S_outlet_species"
else:
    def fall(sp, p):
        f = facts[f"{sp} {p:g}"]
        return f["med"][0], f["med"][-1]
    no1, nh1 = fall("NO", 1.0), fall("NH3", 1.0)
    no20, nh20 = fall("NO", 20.0), fall("NH3", 20.0)
    body = rf"""NO and NH$_3$ that leave the rich stage of the staged reactor of Fig.~\ref{{fig:staging_optimum}}, before
the air is added, against the rich $\phi$, for the {len(R)} mechanisms. The band is the range and the black line
the median of the {n_core} core mechanisms. From $\phi$ 1.0 to 1.4 the median NO falls from {no1[0]:,.0f} to
{no1[1]:,.0f}~ppm at 1~atm and from {no20[0]:,.0f} to {no20[1]:,.0f}~ppm at 20~atm, and the median NH$_3$
rises from {nh1[0]:,.0f} to {nh1[1]:,.0f}~ppm and from {nh20[0]:,.0f} to {nh20[1]:,.0f}~ppm. The lean stage
oxidizes the NH$_3$ that leaves the rich stage, partly to NO, so the outlet NO of
Fig.~\ref{{fig:staging_optimum}} is least between the two limits. At the rich $\phi$ of least NO the core
mechanisms give {rng('NO', 1.0, 0)}~ppm NO and {rng('NH3', 1.0, 0)}~ppm NH$_3$ at 1~atm, and
{rng('NO', 20.0, 0)}~ppm NO and {rng('NH3', 20.0, 0)}~ppm NH$_3$ at 20~atm."""
    label_tex = "fig:S_rich_stage"

caption = rf"""% Written by figS_species.py from data/staged_scan.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{{{NAME}.pdf}}
\caption{{{body}}}
\label{{{label_tex}}}
\end{{figure}}
"""
(HERE / "figures" / f"{NAME}_caption.tex").write_text(caption)
print(caption)
