"""Outlet NO of a rich-then-lean stirred-reactor pair against the rich equivalence ratio, for 32
ammonia mechanisms, at 1 and 20 atm.

Reads data/staged_scan.json (staged_batch.py). Writes figures/fig_staging_optimum.pdf and .png and
figures/fig_staging_optimum_caption.tex. Run with /opt/anaconda3/envs/pyteck310/bin/python.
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
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import CORE, OUTLIERS  # noqa: E402

HERE = pathlib.Path(__file__).parent
R = json.load(open(HERE / "data" / "staged_scan.json"))
PRESSURES = (1.0, 20.0)
YLIM = (100, 10000)


def curve(r, p):
    cs = sorted((c for c in r["cases"] if c["p"] == p), key=lambda c: c["phi"])
    assert all("error" not in c and c["burn1"] and c["burn2"] for c in cs), r["folder"]
    return [c["phi"] for c in cs], [c["out_ppm"]["NO"] for c in cs]


use_prosper_style()
fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 112 * MM), sharey=True)
facts = {}
for ax, p in zip(axes, PRESSURES):
    core = [r for r in R if r["folder"] not in OUTLIERS]
    curves = [curve(r, p) for r in core]
    phis = curves[0][0]
    assert all(c[0] == phis for c in curves)
    lo = [min(c[1][k] for c in curves) for k in range(len(phis))]
    hi = [max(c[1][k] for c in curves) for k in range(len(phis))]
    med = [statistics.median(c[1][k] for c in curves) for k in range(len(phis))]
    best = [c[0][min(range(len(phis)), key=lambda k: c[1][k])] for c in curves]
    mode = max(set(best), key=best.count)
    facts[p] = {"n_core": len(core), "mode": mode, "n_mode": best.count(mode),
                "best_range": (min(best), max(best)),
                "med_at_mode": med[phis.index(mode)],
                "lo_at_mode": lo[phis.index(mode)], "hi_at_mode": hi[phis.index(mode)]}
    ax.fill_between(phis, lo, hi, color=COLOURS["grey_points"], alpha=0.30, lw=0, zorder=1)
    ax.plot(phis, med, color=CORE["colour"], lw=OUTLINE_PT, zorder=3)
    k = phis.index(mode)
    ax.plot([mode], [med[k]], "o", ms=13, mfc=CORE["colour"], mec=CORE["colour"], zorder=4)
    for folder, st in OUTLIERS.items():
        r = next(r for r in R if r["folder"] == folder)
        x, y = curve(r, p)
        ax.plot(x, y, color=st["colour"], ls=st["ls"], lw=OUTLINE_PT, zorder=2)
        facts[p][folder] = dict(zip(x, y))
    for v in (*lo, *hi) + tuple(y for f in OUTLIERS for y in facts[p][f].values()):
        assert YLIM[0] <= v <= YLIM[1], v
    ax.set_xlim(0.98, 1.42)
    ax.set_yscale("log")
    ax.set_ylim(*YLIM)
    ax.yaxis.set_major_locator(FixedLocator([100, 300, 1000, 3000, 10000]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_yticklabels(["100", "300", "1,000", "3,000", "10,000"])
    ax.xaxis.set_major_locator(FixedLocator([1.0, 1.1, 1.2, 1.3, 1.4]))
    ax.set_xlabel("Rich-stage $\\phi$")
    ax.text(0.5, 1.03, f"{p:g} atm", transform=ax.transAxes, fontsize=ANNOT_PT + 2, fontweight="bold",
            va="bottom", ha="center", color="black")

axes[0].set_ylabel("Outlet NO (ppm)")


def label(ax, x, y, text, colour, ha="left", va="top"):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6)


label(axes[1], 1.405, 9000, f"{facts[1.0]['n_core']} mechanisms,\nmedian and range", CORE["colour"], ha="right")
label(axes[0], 1.07, 9300, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"])
label(axes[0], 1.005, 650, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"])
label(axes[0], 1.405, 118, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"],
      ha="right", va="bottom")
fig.get_layout_engine().set(w_pad=0.02, wspace=0.10)
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / "fig_staging_optimum")

f1, f20 = facts[1.0], facts[20.0]
caption = rf"""% Written by fig_staging_optimum.py from data/staged_scan.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth]{{fig_staging_optimum.pdf}}
\caption{{Outlet NO of a rich adiabatic stirred reactor (50~ms) followed by air addition to an overall
$\phi$ of 0.5 and a lean stirred reactor (10~ms), ammonia and air at 600~K, for {len(R)} published
ammonia mechanisms. The band is the range and the black line the median of {f1['n_core']} mechanisms; the dot
marks the rich $\phi$ where most of them give the least NO ({f1['mode']:g} for {f1['n_mode']} of
{f1['n_core']} at 1~atm, {f20['mode']:g} for {f20['n_mode']} of {f20['n_core']} at 20~atm). At that
$\phi$ their NO spans {f1['lo_at_mode']:,.0f} to {f1['hi_at_mode']:,.0f}~ppm at 1~atm and
{f20['lo_at_mode']:,.0f} to {f20['hi_at_mode']:,.0f}~ppm at 20~atm. Three mechanisms are drawn
separately. Kovács~2026 lacks NH + OH $\rightarrow$ HNO + H, N + OH $\rightarrow$ NO + H and
NH + NO $\rightarrow$ N$_2$O + H. Li~2026 is the only one with NH + H$_2$O $\rightarrow$ HNO + H$_2$.
Ren~2026 gives NH + O$_2$ $\rightarrow$ NO + OH an activation energy of $-65$~kcal/mol.}}
\label{{fig:staging_optimum}}
\end{{figure}}
"""
(HERE / "figures" / "fig_staging_optimum_caption.tex").write_text(caption)
print(json.dumps({str(k): {kk: vv for kk, vv in v.items() if not kk.startswith(("0", "1", "2"))}
                  for k, v in facts.items()}, indent=1))
