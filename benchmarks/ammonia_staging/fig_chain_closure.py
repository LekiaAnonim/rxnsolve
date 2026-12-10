"""The NO of the atom chains against the NO and NO2 of the reactor's nitrogen mass balance, for the 32
ammonia mechanisms at both pressures of the staged stirred-reactor pair.

Black (outliers in their colours): the chain of the fuel N plus the chain of the N2 of the air, with the
terms of each rate expression added into one step. Open marker: the fuel chain alone, where it differs
from the reactor by more than 0.1%. Grey: the fuel chain with each term of a rate expression followed as
its own reaction, where that differs by more than 0.1%.

Reads data/atoms.json (atoms_batch.py). Writes figures/fig_chain_closure.pdf and .png and
figures/fig_chain_closure_caption.tex. Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter  # noqa: E402
from prosper_style import ANNOT_PT, CURVE_PT, MM, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import BEFORE, CORE, OUTLIERS  # noqa: E402,F401
from naming import mechanism_labels  # noqa: E402

HERE = pathlib.Path(__file__).parent
R = json.load(open(HERE / "data" / "atoms.json"))
LABELS = mechanism_labels([r["folder"] for r in R])
XLIM, YLIM = (0.15, 5), (0.5, 1.06)
TOL = 1e-3

pts = []
for r in R:
    for c in r["cases"]:
        mb = c["NOx_share_mass_balance"]
        pts.append({"folder": r["folder"], "p": c["p"], "x": 100 * mb,
                    "both": (c["atoms"]["to_NO"] + c["air"]["to_NO_per_fuel_N"]) / mb,
                    "fuel": c["atoms"]["to_NO"] / mb, "sep": c["to_NO_terms_separate"] / mb})
for d in pts:
    assert XLIM[0] <= d["x"] <= XLIM[1] and YLIM[0] <= min(d["both"], d["fuel"], d["sep"]) <= YLIM[1], d


def style(f):
    return OUTLIERS.get(f, {"colour": CORE["colour"], "marker": CORE["marker"]})


use_prosper_style()
fig, ax = plt.subplots(figsize=(180 * MM, 118 * MM))
ax.plot(XLIM, [1, 1], color="black", lw=CURVE_PT, ls=(0, (1, 2)), dash_capstyle="round", zorder=1)
for d in pts:                                                         # before: terms followed alone
    if abs(d["sep"] / d["fuel"] - 1) > TOL:
        ax.plot([d["x"]], [d["sep"]], style(d["folder"])["marker"], ms=12, mfc=BEFORE, mec="white", mew=1.0,
                zorder=2)
for d in pts:                                                         # fuel chain alone
    if abs(d["fuel"] - 1) > TOL:
        st = style(d["folder"])
        ax.plot([d["x"]], [d["fuel"]], st["marker"], ms=15, mfc="white", mec=st["colour"], mew=2.5, zorder=3)
for d in pts:                                                         # fuel + air chains
    st = style(d["folder"])
    big = d["folder"] in OUTLIERS
    ax.plot([d["x"]], [d["both"]], st["marker"], ms=15 if big else 11, mfc=st["colour"],
            mec="black" if big else "white", mew=1.5 if big else 1.0, zorder=4 if big else 3.5)
ax.set_xscale("log")
ax.set_xlim(*XLIM)
ax.set_ylim(*YLIM)
ax.xaxis.set_major_locator(FixedLocator([0.2, 0.5, 1, 2, 5]))
ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xticklabels(["0.2", "0.5", "1", "2", "5"])
ax.yaxis.set_major_locator(FixedLocator([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]))
ax.set_yticklabels(["0.5", "0.6", "0.7", "0.8", "0.9", "1"])
ax.set_xlabel("NO + NO$_2$ of the reactor (% of fuel N)")
ax.set_ylabel("NO of the chain / of the reactor")


def label(x, y, text, colour, ha="left", va="center"):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6,
            bbox={"boxstyle": "square,pad=0.15", "fc": "white", "ec": "none"})


n_all = len(pts)
label(0.17, 1.035, f"Fuel N and air N chains, rate terms added ({n_all} cases)", "black")
grey = [d for d in pts if abs(d["sep"] / d["fuel"] - 1) > TOL]
label(0.4, 0.70, "Fuel N chain, each rate term followed\nas its own reaction (grey)", "black")
ren20 = next(d for d in pts if d["folder"] == "277_Ren_2026" and d["p"] == 20.0)
label(ren20["x"] * 1.2, ren20["fuel"], "Ren 2026, 20 atm, fuel N chain alone", OUTLIERS["277_Ren_2026"]["colour"])
ax.text(0.27, 0.515, "20 atm", fontsize=ANNOT_PT, fontweight="bold", ha="center", va="bottom", color="black")
ax.text(0.80, 0.515, "1 atm", fontsize=ANNOT_PT, fontweight="bold", ha="center", va="bottom", color="black")
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / "fig_chain_closure")

# caption numbers
err = max(abs(d["both"] - 1) for d in pts)
moved = sorted({d["folder"] for d in grey})
core_moved = [f for f in moved if f not in OUTLIERS]
loss = {p: [1 - d["sep"] / d["fuel"] for d in grey if d["p"] == p and d["folder"] not in OUTLIERS] for p in (1.0, 20.0)}
neg = sorted(r["folder"] for r in R if r["N_reactions_negative_A"])
air_core = max(1 - d["fuel"] for d in pts if d["folder"] not in OUTLIERS)
names = ", ".join(LABELS[f] for f in core_moved)


WORDS = dict(enumerate("zero one two three four five six seven eight nine ten eleven twelve".split()))


def exp10(v):
    m, e = f"{v:.0e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


caption = rf"""% Written by fig_chain_closure.py from data/atoms.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth]{{fig_chain_closure.pdf}}
\caption{{The NO and NO$_2$ that the atom chains give, divided by the NO and NO$_2$ of a nitrogen mass
balance of the reactor, for the {len(R)} mechanisms at 1 and 20~atm (rich $\phi$ 1.15 and 1.10). The
filled markers give the chain of the fuel nitrogen plus the chain of the N$_2$ of the air
(Eq.~\eqref{{eq:closure}}), with the terms of each rate expression added into one step. All {n_all} cases lie on 1 to within
${exp10(err)}$. The fuel chain alone differs from the reactor by at most {100 * air_core:.2f}\% in the core
mechanisms, and by {100 * (1 - ren20['fuel']):.0f}\% in Ren 2026 at 20~atm (open marker). The grey
markers give the fuel chain when each term of a rate expression is followed as its own reaction.
{WORDS[len(neg)].capitalize()} mechanisms fit a nitrogen step with a term of negative $A$. In {WORDS[len(moved)]} of
them ({names} and Ren 2026) the negative term then runs backwards and moves {100 * min(loss[1.0]):.0f} to {100 * max(loss[1.0]):.0f}\% of the fuel
NO of the core mechanisms to the air at 1~atm and {100 * min(loss[20.0]):.0f} to {100 * max(loss[20.0]):.0f}\%
at 20~atm.}}
\label{{fig:chain_closure}}
\end{{figure}}
"""
(HERE / "figures" / "fig_chain_closure_caption.tex").write_text(caption)
print(json.dumps({"err": err, "moved": moved, "loss": loss, "neg": neg, "air_core": air_core,
                  "ren20_fuel": ren20["fuel"]}, indent=1))
