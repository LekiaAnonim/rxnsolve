"""Supplementary figures: rate constants of the key nitrogen steps from 1000 to 2500 K in every mechanism.

Usage: python figS_rates.py no       (Fig. S10: NH + NO and NH2 + NO, both channels and their branching)
       python figS_rates.py other    (Fig. S11: N + NO, N + OH, NH + OH and NH + O2 -> HNO + O)

Reads data/key_rates_T.json (key_rates_T.py). Writes figures/figS_rates_no or figures/figS_rates_other
(.pdf, .png and _caption.tex). Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator  # noqa: E402
from prosper_style import ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import CORE, OUTLIERS  # noqa: E402
from manuscript_numbers import STEP_TEX  # noqa: E402

HERE = pathlib.Path(__file__).parent
D = json.load(open(HERE / "data" / "key_rates_T.json"))
T, M = D["T"], D["mechanisms"]
WHICH = sys.argv[1]
UNIT = 1e12
LOG_TICKS = [1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100]
if WHICH == "no":
    PANELS = [("NH NO -> N2O H", None), ("NH NO -> N2 OH", None), ("NH2 NO -> NNH OH", None),
              ("NH2 NO -> N2 H2O", None), ("NH NO -> N2O H", "NH NO -> N2 OH"),
              ("NH2 NO -> NNH OH", "NH2 NO -> N2 H2O")]
    NAME, SIZE = "figS_rates_no", (180 * MM, 210 * MM)
else:
    PANELS = [("N NO -> N2 O", None), ("N OH -> NO H", None), ("NH OH -> HNO H", None), ("NH O2 -> HNO O", None)]
    NAME, SIZE = "figS_rates_other", (180 * MM, 150 * MM)
LEFT_OUT = {}          # (panel, folder) -> why the curve is not drawn


def core_folders(step):
    return [f for f in M if f not in OUTLIERS and M[f][step][0] > 0]


def branching(f, a, b):
    return [x / (x + y) for x, y in zip(M[f][a], M[f][b])]


use_prosper_style()
rows = len(PANELS) // 2
fig, axes = plt.subplots(rows, 2, figsize=SIZE, sharex=True)
facts = {}
for ax, (a, b) in zip(axes.flat, PANELS):
    key = f"{a} | {b}" if b else a
    if b is None:
        fs = core_folders(a)
        curves = {f: [k / UNIT for k in M[f][a]] for f in fs}
    else:
        fs = [f for f in M if f not in OUTLIERS and M[f][a][0] + M[f][b][0] > 0]
        curves = {f: branching(f, a, b) for f in fs}
    lo = [min(c[i] for c in curves.values()) for i in range(len(T))]
    hi = [max(c[i] for c in curves.values()) for i in range(len(T))]
    med = [statistics.median(c[i] for c in curves.values()) for i in range(len(T))]
    facts[key] = {"n": len(fs), "lo": lo, "hi": hi, "med": med}
    if b is None:
        y0, y1 = min(lo) / 1.35, max(hi) * 2.6       # room above the band for the labels
    else:
        y0, y1 = -0.05, 1.22
    ax.fill_between(T, lo, hi, color=COLOURS["grey_points"], alpha=0.30, lw=0, zorder=1)
    ax.plot(T, med, color=CORE["colour"], lw=OUTLINE_PT, zorder=3)
    for folder, st in OUTLIERS.items():
        if b is None:
            y = [k / UNIT for k in M[folder][a]]
            if max(y) == 0:
                LEFT_OUT[(key, folder)] = "lacks the step"
                continue
            if not all(y0 <= v <= y1 for v in y):
                ratio = [v / m for v, m in zip(y, med)]
                LEFT_OUT[(key, folder)] = (min(ratio), max(ratio))
                continue
        else:
            if M[folder][a][0] + M[folder][b][0] == 0:
                LEFT_OUT[(key, folder)] = "lacks both channels"
                continue
            y = branching(folder, a, b)
        ax.plot(T, y, color=st["colour"], ls=st["ls"], lw=OUTLINE_PT, zorder=4)   # dashed, over the median
        facts[key][folder] = y
    for v in lo + hi:
        assert y0 <= v <= y1, (key, v)
    ax.set_xlim(950, 2550)
    ax.xaxis.set_major_locator(FixedLocator([1000, 1500, 2000, 2500]))
    ax.set_xticklabels(["1,000", "1,500", "2,000", "2,500"])
    if b is None:
        ax.set_yscale("log")
        ax.set_ylim(y0, y1)
        tv = [t for t in LOG_TICKS if y0 <= t <= y1]
        if len(tv) > 5:
            tv = tv[::2]
        ax.yaxis.set_major_locator(FixedLocator(tv))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_yticklabels([f"{t:g}" for t in tv])
        ax.set_title(STEP_TEX[a], fontsize=ANNOT_PT, fontweight="bold", pad=6)
    else:
        ax.set_ylim(y0, y1)
        ax.yaxis.set_major_locator(FixedLocator([0, 0.25, 0.5, 0.75, 1.0]))
        ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_title(STEP_TEX[a].split(r" $\rightarrow$")[0], fontsize=ANNOT_PT, fontweight="bold", pad=6)
        ax.set_ylabel("Share to " + STEP_TEX[a].split(r"$\rightarrow$ ")[1])
for ax, (a, b) in zip(axes[:, 0], PANELS[::2]):
    if b is None:
        ax.set_ylabel("$k$ (10$^{12}$ cm$^3$/mol/s)")
for ax in axes[-1]:
    ax.set_xlabel("Temperature (K)")


def label(ax, x, y, text, colour, ha="left", va="top"):
    ax.text(x, y, text, color=colour, fontsize=ANNOT_PT, fontweight="bold", ha=ha, va=va, zorder=6,
            transform=ax.transAxes, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))


n_core = facts[PANELS[0][0]]["n"]
if WHICH == "no":
    label(axes[0][1], 0.97, 0.96, f"{n_core} mechanisms,\nmedian and range", CORE["colour"], ha="right")
    label(axes[0][0], 0.04, 0.96, OUTLIERS["193_Li_2026"]["label"], OUTLIERS["193_Li_2026"]["colour"])
    label(axes[2][0], 0.97, 0.985, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"], ha="right")
    label(axes[2][0], 0.97, 0.075, OUTLIERS["070_Kovacs_2026"]["label"], OUTLIERS["070_Kovacs_2026"]["colour"],
          ha="right", va="bottom")
else:
    label(axes[0][0], 0.97, 0.96, f"{n_core} mechanisms,\nmedian and range", CORE["colour"], ha="right")
    label(axes[0][1], 0.04, 0.96, OUTLIERS["193_Li_2026"]["label"] + ",", OUTLIERS["193_Li_2026"]["colour"])
    label(axes[0][1], 0.44, 0.96, OUTLIERS["277_Ren_2026"]["label"], OUTLIERS["277_Ren_2026"]["colour"])
    for k, folder in enumerate(("070_Kovacs_2026", "193_Li_2026", "277_Ren_2026")):
        label(axes[1][1], 0.97, 0.03 + 0.11 * (2 - k), OUTLIERS[folder]["label"], OUTLIERS[folder]["colour"],
              ha="right", va="bottom")
fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.08, hspace=0.06)
for problem in check_figure(fig):
    print(problem)
save(fig, HERE / "figures" / NAME)

I2000 = T.index(2000.0)


def spread(step):
    f = facts[step]
    return f["hi"][I2000] / f["lo"][I2000]


def sci(v):
    m, e = f"{v:.0e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def left_out_text():
    """The curves that are not drawn, and why, as one clause for the caption."""
    by_folder = {}
    for (key, folder), why in LEFT_OUT.items():
        by_folder.setdefault((folder, why), []).append(key)
    parts = []
    for (folder, why), keys in by_folder.items():
        steps = " and ".join(STEP_TEX[k.split(" | ")[0]] for k in keys)
        name = OUTLIERS[folder]["label"].replace(" ", "~")
        if isinstance(why, str):
            why = "lacks these steps" if why == "lacks the step" and len(keys) > 1 else why
            parts.append(f"for {steps} in {name}, which {why}")
        else:
            parts.append(f"for {steps} in {name}, which gives {'it' if len(keys) == 1 else 'them'} {sci(why[0])} "
                         f"to {sci(why[1])} times the core median")
    return ", and ".join(parts)


if WHICH == "no":
    b1 = facts["NH NO -> N2O H | NH NO -> N2 OH"]
    b2 = facts["NH2 NO -> NNH OH | NH2 NO -> N2 H2O"]
    i0, i1 = 0, len(T) - 1
    body = rf"""Rate constants of the two channels of NH + NO and of NH$_2$ + NO from {T[0]:,.0f} to {T[-1]:,.0f}~K at
1~atm in the {len(M)} mechanisms, and the share of each reaction that goes to the first channel (bottom row). The
band is the range and the black line the median of the {n_core} core mechanisms. At 2,000~K the fastest core
mechanism is {spread('NH NO -> N2O H'):.1f}, {spread('NH NO -> N2 OH'):.1f}, {spread('NH2 NO -> NNH OH'):.1f} and
{spread('NH2 NO -> N2 H2O'):.1f} times the slowest for the four channels in this order. The share of NH + NO that gives
N$_2$O + H is {b1['lo'][I2000]:.2f} to {b1['hi'][I2000]:.2f} at 2,000~K (median {b1['med'][I2000]:.2f}). The share of
NH$_2$ + NO that gives NNH + OH rises with temperature, from {b2['med'][i0]:.2f} at {T[i0]:,.0f}~K to
{b2['med'][i1]:.2f} at {T[i1]:,.0f}~K (medians), and spans {b2['lo'][I2000]:.2f} to {b2['hi'][I2000]:.2f} at 2,000~K.
Curves are not drawn {left_out_text()}."""
else:
    for step in ("N NO -> N2 O", "N OH -> NO H"):
        assert M["193_Li_2026"][step] == M["277_Ren_2026"][step], step
    assert M["193_Li_2026"]["NH O2 -> HNO O"] == M["070_Kovacs_2026"]["NH O2 -> HNO O"]
    body = rf"""Rate constants of N + NO $\rightarrow$ N$_2$ + O, of the two steps that give most nitrogen atoms their first
bond to oxygen (N + OH $\rightarrow$ NO + H and NH + OH $\rightarrow$ HNO + H), and of NH + O$_2$ $\rightarrow$ HNO + O,
from {T[0]:,.0f} to {T[-1]:,.0f}~K at 1~atm in the {len(M)} mechanisms. The band is the range and the black line the
median of the {n_core} core mechanisms. At 2,000~K the fastest core mechanism is {spread('N NO -> N2 O'):.1f},
{spread('N OH -> NO H'):.1f}, {spread('NH OH -> HNO H'):.1f} and {spread('NH O2 -> HNO O'):.1f} times the slowest for
the four steps in this order. Li~2026 and Ren~2026 use the same rate constants for N + NO and N + OH, and
Kovács~2026 and Li~2026 the same for NH + O$_2$ $\rightarrow$ HNO + O, so these curves lie on top of each other. Curves are not drawn {left_out_text()}."""
caption = rf"""% Written by figS_rates.py from data/key_rates_T.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth,height=0.78\textheight,keepaspectratio]{{{NAME}.pdf}}
\caption{{{body}}}
\label{{fig:S_{NAME[5:]}}}
\end{{figure}}
"""
(HERE / "figures" / f"{NAME}_caption.tex").write_text(caption)
print(caption)
print(LEFT_OUT)
