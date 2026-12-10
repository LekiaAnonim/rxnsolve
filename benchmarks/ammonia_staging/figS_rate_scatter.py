"""Supplementary figures: the rank correlations of the Spearman table (tab:spearman) with p < 0.05, drawn as scatter plots.

Usage: python figS_rate_scatter.py survival   (Fig. S12: surviving share s)
       python figS_rate_scatter.py oxidized   (Fig. S13: oxidized share f_ox)

Each panel is one step at one pressure: the share of the 29 core mechanisms against the rate constant of
the step at 2000 K and 1 atm, divided by the median of the core mechanisms. Mechanisms without the step
are left out, as in the Spearman table. Reads data/atoms.json and data/key_rates.json. Writes
figures/figS_scatter_<target> (.pdf, .png and _caption.tex). Run with /opt/anaconda3/envs/pyteck310/bin/python.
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
from prosper_style import ANNOT_PT, MM, check_figure, save, use_prosper_style  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from figure_colours import CORE, OUTLIERS  # noqa: E402
from manuscript_numbers import STEP_TEX  # noqa: E402

HERE = pathlib.Path(__file__).parent
ATOMS = json.load(open(HERE / "data" / "atoms.json"))
RATES = json.load(open(HERE / "data" / "key_rates.json"))
TARGET = sys.argv[1]
PRESSURES = (1.0, 20.0)
YNAME = {"survival": "$s$ (%)", "oxidized": "$f_\\mathrm{ox}$ (%)"}[TARGET]
XTICKS = [0.1, 0.2, 0.5, 1, 2, 5]


def correlations():
    """Every (step, pressure) of the Spearman table for this target, with the points, as manuscript_numbers.py does."""
    out = []
    for p in PRESSURES:
        rows = {r["folder"]: next(c for c in r["cases"] if c["p"] == p)["atoms"] for r in ATOMS
                if r["folder"] not in OUTLIERS}
        for step in next(iter(RATES.values())):
            fs = [f for f in rows if RATES.get(f, {}).get(step, 0.0) > 0]
            if len(fs) < 20:
                continue
            med = statistics.median(RATES[f][step] for f in fs)
            x = [RATES[f][step] / med for f in fs]
            y = [100 * rows[f][TARGET] for f in fs]
            rho, pv = spearmanr([RATES[f][step] for f in fs], y)   # raw k, as the Spearman table
            near = sum(1 for v in x if 1 / 1.1 <= v <= 1.1)       # within 10% of the core median
            out.append({"step": step, "p_atm": p, "rho": float(rho), "p": float(pv), "n": len(fs), "near": near,
                        "x": x, "y": y})
    return out


def pval(v):
    return f"{v:.4f}" if v >= 1e-3 else f"{v:.1e}".replace("e-0", "\\times10^{-") + "}"


ALL = correlations()
SHOW = sorted((d for d in ALL if d["p"] < 0.05), key=lambda d: d["p"])
assert len(SHOW) <= 6, len(SHOW)

use_prosper_style()
fig, axes = plt.subplots(3, 2, figsize=(180 * MM, 196 * MM))
for ax, d in zip(axes.flat, SHOW):
    ax.plot(d["x"], d["y"], ls="none", marker=CORE["marker"], ms=9, mfc=CORE["colour"], mec="white", mew=1.0,
            zorder=3)
    lo, hi = min(d["x"]), max(d["x"])
    x0 = max(t for t in XTICKS + [0.05] if t <= lo / 1.15)
    x1 = min(t for t in XTICKS + [10] if t >= hi * 1.15)
    ax.set_xscale("log")
    ax.set_xlim(x0, x1)
    ax.xaxis.set_major_locator(FixedLocator([t for t in XTICKS if x0 <= t <= x1]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xticklabels([f"{t:g}" for t in XTICKS if x0 <= t <= x1])
    ylo, yhi = min(d["y"]), max(d["y"])
    pad = 0.12 * (yhi - ylo)
    ax.set_ylim(ylo - pad, yhi + 5.0 * pad)
    assert all(x0 <= v <= x1 for v in d["x"])
    ax.set_title(STEP_TEX[d["step"]], fontsize=ANNOT_PT,
                 fontweight="bold", pad=6)
    rho = f"{d['rho']:+.2f}".replace("-", "\u2212")
    ax.text(0.04, 0.95, f"{d['p_atm']:g} atm, $\\rho$ = {rho}", transform=ax.transAxes, fontsize=ANNOT_PT,
            fontweight="bold", ha="left", va="top", color="black")
    ax.set_ylabel(YNAME)
for ax in axes.flat[len(SHOW):]:
    ax.axis("off")
for ax in axes[-1]:
    if ax.axison:
        ax.set_xlabel("$k$ / core median")
if len(SHOW) < 6:
    axes.flat[len(SHOW) - 2].set_xlabel("$k$ / core median")
fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.08, hspace=0.06)
for problem in check_figure(fig):
    print(problem)
name = f"figS_scatter_{TARGET}"
save(fig, HERE / "figures" / name)

what = {"survival": "surviving share $s$", "oxidized": "oxidized share $f_\\mathrm{ox}$"}[TARGET]
items = "; ".join(f"{STEP_TEX[d['step']]} at {d['p_atm']:g}~atm ($p = {pval(d['p'])}$, $n = {d['n']}$)" for d in SHOW)
n_tested = len(ALL)
clustered = [d for d in SHOW if d["near"] >= 2 * d["n"] / 3]
cluster_text = " ".join(
    f"For {STEP_TEX[d['step']]} at {d['p_atm']:g}~atm, {d['near']} of the {d['n']} mechanisms lie within 10\\% of the "
    f"median, so its $\\rho$ rests mainly on the order of nearly equal rate constants." for d in clustered)
caption = rf"""% Written by figS_rate_scatter.py from data/atoms.json and data/key_rates.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{{{name}.pdf}}
\caption{{The {what} of the core mechanisms against the rate constant of one step at 2000~K and 1~atm,
divided by the median of the core mechanisms, for the {len(SHOW)} of the {n_tested} pairs of Table~\ref{{tab:spearman}}
for this share with $p < 0.05$. Each point is one mechanism, and $\rho$ is the Spearman rank correlation. The
panels are {items}. A mechanism without the step is left out of its panel. The three outliers are left
out, as in Table~\ref{{tab:spearman}}. {cluster_text} Table~\ref{{tab:S_spearman}} gives $p$ for every pair, with and without
a correction for the number of pairs tested.}}
\label{{fig:S_scatter_{TARGET}}}
\end{{figure}}
"""
(HERE / "figures" / f"{name}_caption.tex").write_text(caption)
print(caption)
print(json.dumps([{k: v for k, v in d.items() if k not in ("x", "y")} for d in SHOW], indent=1))
