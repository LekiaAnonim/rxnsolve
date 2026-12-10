"""Which radical oxidizes the fuel nitrogen, and which reduces the oxidized nitrogen again, in each of the
32 ammonia mechanisms of the staged stirred-reactor pair (atom histories from rxnsolve pathways).

Left: the share of fuel N that is ever bonded to O, split by the radical (NH, N, NH2) of the step that
gives each atom its first bond to O. Right: the oxidized N atoms that leave bonded to another N atom
(in N2 or N2O), per oxidized N atom that leaves as NO or NO2, split by the radical of the step that made
the N-N bond the atom leaves with. Both splits are exact partitions of the chain (oxidations and
pair_bonds of atom_histories). Rows are sorted by the NO yield of the fuel nitrogen.

Usage: python fig_formation_destruction.py [P]   (P in atm, 1 or 20; default 1)
Reads data/atoms.json (atoms_batch.py). Writes figures/fig_formation_destruction[_20atm].pdf and .png and
the _caption.tex. Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator  # noqa: E402
from prosper_style import ANNOT_PT, LABEL_PT, MM, TICK_PT, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import OUTLIERS, RADICAL  # noqa: E402
from naming import RADICALS, mechanism_labels, oxidizing_radical, pairing_radical  # noqa: E402

HERE = pathlib.Path(__file__).parent
P = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
SUFFIX = "" if P == 1.0 else f"_{P:g}atm"
R = json.load(open(HERE / "data" / "atoms.json"))
LABELS = mechanism_labels([r["folder"] for r in R])
KEYS = RADICALS + ("other",)
XMAX_LEFT = 55
XMAX_RIGHT = 80 if P == 1.0 else 260
EDGE = 1.2


def split(r):
    c = next(c for c in r["cases"] if c["p"] == P)
    a = c["atoms"]
    ox = dict.fromkeys(KEYS, 0.0)
    for d in a["oxidations"]:
        ox[oxidizing_radical(d["reaction"])] += d["share"]
    ox["other"] += a["oxidized"] - sum(ox.values())
    red = dict.fromkeys(KEYS, 0.0)
    for d in a["pair_bonds"]:
        if d["oxidized"]:
            red[pairing_radical(d["reaction"])] += d["share"]
    red["other"] += a["oxidized_then_paired"] - sum(red.values())
    return {"ox": {k: 100 * v for k, v in ox.items()}, "red": {k: v / a["to_NO"] for k, v in red.items()},
            "y": 100 * a["to_NO"], "fox": 100 * a["oxidized"]}


rows = sorted(((r["folder"], split(r)) for r in R), key=lambda t: t[1]["y"])     # lowest NO at the bottom
n = len(rows)

use_prosper_style()
matplotlib.rcParams["hatch.linewidth"] = 1.0
fig = plt.figure(figsize=(180 * MM, 226 * MM), layout="none")
bottom, top = 0.135, 0.885
ax1 = fig.add_axes([0.272, bottom, 0.222, top - bottom])
ax2 = fig.add_axes([0.548, bottom, 0.332, top - bottom], sharey=ax1)
clipped = []
for ax, part, xmax in ((ax1, "ox", XMAX_LEFT), (ax2, "red", XMAX_RIGHT)):
    for yi, (folder, d) in enumerate(rows):
        x0 = 0.0
        for k in KEYS:
            w = d[part][k]
            if w <= 0:
                continue
            st = RADICAL[k]
            ax.add_patch(Rectangle((x0, yi - 0.36), w, 0.72, facecolor=st["colour"], edgecolor="black", lw=EDGE,
                                   hatch=st["hatch"], zorder=2))
            x0 += w
        if x0 > xmax:
            clipped.append((folder, part, x0))
            ax.text(xmax * 0.985, yi, f"{x0:,.0f}", ha="right", va="center", fontsize=ANNOT_PT, fontweight="bold",
                    color="black", zorder=5, bbox={"boxstyle": "square,pad=0.1", "fc": "white", "ec": "none"})
    ax.set_xlim(0, xmax)
    ax.tick_params(axis="y", which="both", left=False, right=False)
    ax.set_ylim(-0.7, n - 0.3)
assert all(f == "277_Ren_2026" and part == "red" for f, part, _ in clipped), clipped

ax1.xaxis.set_major_locator(FixedLocator([0, 20, 40]))
step = 20 if P == 1.0 else 100
ax2.xaxis.set_major_locator(FixedLocator(list(range(0, XMAX_RIGHT + 1, step))))
ax1.set_yticks(range(n))
ax1.set_yticklabels([LABELS[f] for f, _ in rows], fontsize=ANNOT_PT)
for t, (f, _) in zip(ax1.get_yticklabels(), rows):
    if f in OUTLIERS:
        t.set_color(OUTLIERS[f]["colour"])
        t.set_fontweight("bold")
plt.setp(ax2.get_yticklabels(), visible=False)
ax1.set_xlabel("Fuel N\noxidized (%)", fontsize=LABEL_PT)
ax2.set_xlabel("Oxidized N reduced per\nN that leaves as NO", fontsize=LABEL_PT)
ax1.text(0.5, 1.012, "Oxidized by", transform=ax1.transAxes, ha="center", va="bottom", fontsize=ANNOT_PT + 2,
         fontweight="bold", color="black")
ax2.text(0.5, 1.012, "Reduced again by", transform=ax2.transAxes, ha="center", va="bottom",
         fontsize=ANNOT_PT + 2, fontweight="bold", color="black")
# NO yield of each row, right of the right panel
for yi, (f, d) in enumerate(rows):
    ax2.text(1.03, yi, f"{d['y']:.2f}", transform=ax2.get_yaxis_transform(), ha="left", va="center",
             fontsize=ANNOT_PT, color=OUTLIERS[f]["colour"] if f in OUTLIERS else "black",
             fontweight="bold" if f in OUTLIERS else "normal")
ax2.text(1.03, 1.012, "NO\n(%)", transform=ax2.transAxes, ha="left", va="bottom", fontsize=ANNOT_PT,
         fontweight="bold", color="black")
# key of the radicals, one row above both panels
kx, ky = 0.272, 0.955
for k in KEYS:
    st = RADICAL[k]
    fig.patches.append(Rectangle((kx, ky - 0.006), 0.03, 0.017, transform=fig.transFigure, facecolor=st["colour"],
                                 edgecolor="black", lw=EDGE, hatch=st["hatch"], figure=fig))
    t = fig.text(kx + 0.04, ky + 0.0025, st["label"], ha="left", va="center", fontsize=ANNOT_PT + 1,
                 fontweight="bold", color="black")
    fig.canvas.draw()
    bb = t.get_window_extent().transformed(fig.transFigure.inverted())
    kx = bb.x1 + 0.045
fig.text(0.272 - 0.012, ky + 0.0025, "Radical", ha="right", va="center", fontsize=ANNOT_PT + 1, fontweight="bold",
         color="black")
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / f"fig_formation_destruction{SUFFIX}")

# caption, with every number from the data
core = [d for f, d in rows if f not in OUTLIERS]
fr = {k: [100 * d["ox"][k] / d["fox"] for d in core] for k in KEYS}
rr = {k: [d["red"][k] for d in core] for k in KEYS}
tot = [sum(d["red"].values()) for d in core]
mt, vt = statistics.mean(tot), statistics.pvariance(tot)
share = {k: sum((v - statistics.mean(rr[k])) * (t - mt) for v, t in zip(rr[k], tot)) / len(tot) / vt for k in KEYS}
fox = [d["fox"] for d in core]
P_TEXT = "1~atm, rich $\\phi$ 1.15" if P == 1.0 else "20~atm, rich $\\phi$ 1.10"
ren = next(d for f, d in rows if f == "277_Ren_2026")
clip_text = (f" The bar of Ren 2026 is cut at {XMAX_RIGHT}; its length is {sum(ren['red'].values()):,.0f}."
             if clipped else "")
label = "fig:formation_destruction" + ("" if P == 1.0 else "_20atm")


def rng(v, fmt="{:.0f}"):
    return f"{fmt.format(min(v))} to {fmt.format(max(v))}"


caption = rf"""% Written by fig_formation_destruction.py from data/atoms.json. Do not edit the numbers by hand.
\begin{{figure}}[p]
\centering
\includegraphics[width=\textwidth,height=0.66\textheight,keepaspectratio]{{fig_formation_destruction{SUFFIX}.pdf}}
\caption{{How each of the {n} mechanisms oxidizes the fuel nitrogen and reduces it again in the staged
reactor ({P_TEXT}, 50~ms; then air to $\phi$ 0.5 and 10~ms). The left panel gives the share of fuel
nitrogen that is ever bonded to oxygen, split by the radical that reacts in the step that gives each atom
its first bond to oxygen (Eq.~\eqref{{eq:oxidation}}). The right panel gives the oxidized nitrogen atoms
that leave bonded to another nitrogen atom, per oxidized atom that leaves as NO or NO$_2$, split by the
radical that reacts in the step that made that N--N bond (Eq.~\eqref{{eq:pair}}). Rows are sorted by the NO yield of the fuel
nitrogen, given on the right in \% of the fuel nitrogen; names in colour are the mechanisms of
Section~\ref{{sec:outliers}}. In the {len(core)} core mechanisms NH oxidizes {rng(fr['NH'])}\% of the
oxidized nitrogen, N {rng(fr['N'])}\% and NH$_2$ {rng(fr['NH2'])}\%, and the left bars are
{rng(fox)}\% long. The right bars are {rng(tot)} long. Of the variance of their length across the core
mechanisms, the steps of NH carry {100 * share['NH']:.0f}\%, those of N {100 * share['N']:.0f}\% and those of
NH$_2$ {100 * share['NH2']:.0f}\%.{clip_text}}}
\label{{{label}}}
\end{{figure}}
"""
(HERE / "figures" / f"fig_formation_destruction{SUFFIX}_caption.tex").write_text(caption)
print(json.dumps({"fox": rng(fox, "{:.1f}"), "tot": rng(tot, "{:.1f}"), "share": share,
                  "fr_median": {k: statistics.median(v) for k, v in fr.items()},
                  "rr_median": {k: statistics.median(v) for k, v in rr.items()}, "clipped": clipped}, indent=1))
