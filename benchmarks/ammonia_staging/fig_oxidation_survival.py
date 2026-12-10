"""Fuel nitrogen that is ever bonded to oxygen, against the share of it that leaves as NO, for 32
ammonia mechanisms in the staged stirred-reactor pair (atom histories from rxnsolve pathways).

NO yield = (fraction of fuel N ever bonded to O) x (fraction of that oxidized N leaving as NO), so
lines of equal NO yield are straight on log-log axes. Reads data/atoms.json (atoms_batch.py). Writes
figures/fig_oxidation_survival.pdf and .png and figures/fig_oxidation_survival_caption.tex.
Run with /opt/anaconda3/envs/pyteck310/bin/python.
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
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator  # noqa: E402
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import CORE, OUTLIERS  # noqa: E402

HERE = pathlib.Path(__file__).parent
R = json.load(open(HERE / "data" / "atoms.json"))
PRESSURES = (1.0, 20.0)
XLIM, YLIM = (15, 60), (0.1, 10)
YIELDS = (0.1, 0.3, 1.0, 3.0)        # NO yield, % of fuel N


def point(r, p):
    c = next(c for c in r["cases"] if c["p"] == p)
    a = c["atoms"]
    return 100 * a["oxidized"], 100 * a["survival"], 100 * a["to_NO"], c


def variance_split(pts):
    lf = [math.log(x) for x, _, _ in pts]
    ls = [math.log(y) for _, y, _ in pts]
    ly = [math.log(z) for _, _, z in pts]
    mf, ms = statistics.mean(lf), statistics.mean(ls)
    cov = sum((a - mf) * (b - ms) for a, b in zip(lf, ls)) / len(lf)
    return statistics.pvariance(ly), statistics.pvariance(lf), statistics.pvariance(ls), 2 * cov


use_prosper_style()
fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 112 * MM), sharey=True)
facts = {}
for ax, p in zip(axes, PRESSURES):
    xs = [XLIM[0], XLIM[1]]
    for Y in YIELDS:
        ax.plot(xs, [100 * Y / x for x in xs], color=COLOURS["grey_points"], lw=CURVE_PT, ls=(0, (1, 2)),
                zorder=1, solid_capstyle="round", dash_capstyle="round")
    core = [r for r in R if r["folder"] not in OUTLIERS]
    pts = [point(r, p)[:3] for r in core]
    for x, y, _ in pts:
        assert XLIM[0] <= x <= XLIM[1] and YLIM[0] <= y <= YLIM[1], (x, y)
    ax.plot([x for x, _, _ in pts], [y for _, y, _ in pts], CORE["marker"], ms=11, mfc=CORE["colour"],
            mec="white", mew=1.0, ls="none", zorder=3)
    facts[p] = {"n_core": len(core),
                "ox_range": (min(x for x, _, _ in pts), max(x for x, _, _ in pts)),
                "surv_range": (min(y for _, y, _ in pts), max(y for _, y, _ in pts)),
                "yield_range": (min(z for _, _, z in pts), max(z for _, _, z in pts)),
                "split_core": variance_split(pts),
                "split_all": variance_split([point(r, p)[:3] for r in R]),
                "reburn_median": statistics.median(100 * point(r, p)[3]["atoms"]["reburned_share_of_N2"] for r in core),
                "rich_share_median": statistics.median(
                    100 * point(r, p)[3]["atoms_rich_only"]["oxidized"] / point(r, p)[3]["atoms"]["oxidized"]
                    for r in core)}
    for folder, st in OUTLIERS.items():
        r = next(r for r in R if r["folder"] == folder)
        x, y, z, _ = point(r, p)
        assert XLIM[0] <= x <= XLIM[1] and YLIM[0] <= y <= YLIM[1], (folder, x, y)
        ax.plot([x], [y], st["marker"], ms=15, mfc=st["colour"], mec="black", mew=1.5, zorder=4)
        facts[p][folder] = (x, y, z)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.xaxis.set_major_locator(FixedLocator([20, 30, 40, 50]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels(["20", "30", "40", "50"])
    ax.yaxis.set_major_locator(FixedLocator([0.1, 0.3, 1, 3, 10]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"])
    ax.set_xlabel("Fuel N bonded to O (%)")
    ax.text(0.5, 1.03, f"{p:g} atm", transform=ax.transAxes, fontsize=ANNOT_PT + 2, fontweight="bold",
            va="bottom", ha="center", color="black")

axes[0].set_ylabel("Oxidized N leaving as NO (%)")


def label(ax, x, y, text, colour, ha="left", va="center"):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6)


x, y, _ = facts[1.0]["070_Kovacs_2026"]
label(axes[0], x * 1.06, y * 1.45, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"])
x, y, _ = facts[1.0]["193_Li_2026"]
label(axes[0], x / 1.06, y * 1.25, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"], ha="right")
x, y, _ = facts[1.0]["277_Ren_2026"]
label(axes[0], x / 1.06, y, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"], ha="right")
label(axes[0], 30, 0.62, f"{facts[1.0]['n_core']} mechanisms", CORE["colour"], ha="center")
for Y, x, above in zip(YIELDS, (17, 17, 17, 38), (True, True, True, False)):   # where the 20 atm panel is empty
    axes[1].text(x, 100 * Y / x * (1.07 if above else 1 / 1.07), f"{Y:g}%", color="black", fontsize=ANNOT_PT,
                 fontweight="bold", ha="left", va="bottom" if above else "top", zorder=5)
axes[1].text(0.04, 0.04, "NO yield,\n% of fuel N", transform=axes[1].transAxes, color="black",
             fontsize=ANNOT_PT, fontweight="bold", ha="left", va="bottom")
fig.get_layout_engine().set(w_pad=0.02, wspace=0.10)
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / "fig_oxidation_survival")

f1, f20 = facts[1.0], facts[20.0]


def pct(v):
    return f"{v:.0f}" if v >= 10 else f"{v:.1f}"


caption = rf"""% Written by fig_oxidation_survival.py from data/atoms.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth]{{fig_oxidation_survival.pdf}}
\caption{{Where the NO of the staged reactor comes from, for {len(R)} ammonia mechanisms (rich $\phi$
1.15 at 1~atm and 1.10 at 20~atm, 50~ms; then air to $\phi$ 0.5 and 10~ms). Each fuel nitrogen atom
is followed through the atom map of every reaction. The horizontal axis is the share of fuel nitrogen
that is bonded to oxygen at some point; the vertical axis is the share of that oxidized nitrogen
which leaves as NO or NO$_2$ instead of being reduced to N$_2$. Their product is the NO yield (dotted
lines). The {f1['n_core']} black points oxidize {pct(f1['ox_range'][0])} to {pct(f1['ox_range'][1])}\% of
the fuel nitrogen at 1~atm ({pct(f20['ox_range'][0])} to {pct(f20['ox_range'][1])}\% at 20~atm), and
{f1['surv_range'][0]:.1f} to {f1['surv_range'][1]:.1f}\% of it survives at 1~atm ({f20['surv_range'][0]:.2f} to
{f20['surv_range'][1]:.2f}\% at 20~atm). The standard deviation of the logarithm of the surviving share is
{math.sqrt(f1['split_core'][2] / f1['split_core'][1]):.1f} times that of the oxidized share at 1~atm and
{math.sqrt(f20['split_core'][2] / f20['split_core'][1]):.1f} times at 20~atm, so the mechanisms differ in how much
NO they destroy, not in how much they make. In the median mechanism
{f1['reburn_median']:.0f}\% of the nitrogen leaving as N$_2$ at 1~atm had been bonded to oxygen, and
{f1['rich_share_median']:.0f}\% of the oxidation happens in the rich stage.}}
\label{{fig:oxidation_survival}}
\end{{figure}}
"""
(HERE / "figures" / "fig_oxidation_survival_caption.tex").write_text(caption)
print(json.dumps({str(k): {kk: vv for kk, vv in v.items()} for k, v in facts.items()}, indent=1, default=str))
