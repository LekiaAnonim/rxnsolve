"""The Markov chain of fuel nitrogen atoms in the staged reactor, for one mechanism.

Each box is a species, split by whether the nitrogen atom in it has ever been bonded to oxygen.
Each arrow is a step of the chain; its number is the expected number of such steps per 100 fuel
nitrogen atoms, summed over the rich and the lean stage. The boxes on the right are the absorbing
states (the outflow of the lean stage). Reads data/markov_chain.json (chain_graph.py). Writes
figures/fig_markov_chain.pdf and .png and figures/fig_markov_chain_caption.tex.
Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import ArrowStyle, FancyArrowPatch, FancyBboxPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from prosper_style import ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

from figure_colours import NEVER_OXIDIZED, OXIDIZED  # noqa: E402

HERE = pathlib.Path(__file__).parent
D = json.load(open(HERE / "data" / "markov_chain.json"))
A = D["atoms"]
G = A["graph"]
MIN_STEPS = 0.01                      # arrows below 1 step per 100 fuel N atoms are not drawn
NODE_PT, EDGE_PT = 18, 15

TEX = {"NH3": "NH$_3$", "NH2": "NH$_2$", "NH": "NH", "N": "N", "N2H2": "N$_2$H$_2$", "NNH": "NNH",
       "N2O": "N$_2$O", "HNO": "HNO", "NO": "NO", "N2": "N$_2$"}
# (species, ever bonded to O) -> box centre
POS = {("NH3", False): (0.75, 5.0), ("NH2", False): (2.75, 5.0), ("NH", False): (4.75, 5.0),
       ("N", False): (6.6, 3.7), ("N2H2", False): (4.1, 6.4), ("NNH", False): (6.4, 6.4),
       ("N2O", False): (7.75, 4.6),
       ("HNO", True): (3.9, 1.55), ("NO", True): (6.1, 1.55), ("N2O", True): (7.85, 2.4),
       ("NNH", True): (7.85, 0.7)}
EXIT_X0, EXIT_X1 = 9.45, 10.8
EXITS = {("N2", False): (3.15, 6.9), ("N2", True): (1.05, 2.75), ("NO", "exit"): (-0.85, 0.45)}
N2_EXITS = {("N2", False), ("N2", True)}   # the N2 nodes are drawn as their exit boxes
LANE_Y = 2.95                         # boundary between the two lanes
# arc curvature for arrows that would otherwise cross a box; arrows not listed are straight
RAD = {(("NH2", False), ("N2", False)): -0.13, (("NH2", False), ("HNO", True)): 0.22,
       (("NH2", False), ("NNH", False)): -0.85, (("NO", True), ("NO", "exit")): 0.32}
# where an arrow meets an exit box (y on its left side)
EXIT_Y = {(("NNH", False), ("N2", False)): 6.4, (("NH2", False), ("N2", False)): 5.9,
          (("NH", False), ("N2", False)): 5.35, (("N2O", False), ("N2", False)): 4.6,
          (("N", False), ("N2", False)): 3.55,
          (("N2O", True), ("N2", True)): 2.4, (("NO", True), ("N2", True)): 1.55,
          (("NNH", True), ("N2", True)): 1.2, (("NO", True), ("NO", "exit")): -0.35}
# where an arrow's number sits: fraction along the arrow (default 0.5) and an offset
LABEL_T = {(("NH", False), ("N2", False)): 0.64, (("NH", False), ("N2O", False)): 0.57,
           (("NH2", False), ("N2", False)): 0.62, (("NH2", False), ("HNO", True)): 0.42,
           (("NH", False), ("NO", True)): 0.45, (("N2O", False), ("N2", False)): 0.6,
           (("N2O", True), ("N2", True)): 0.6, (("NNH", True), ("N2", True)): 0.55}
LABEL_OFF = {(("NH3", False), ("NH2", False)): (0, -0.48), (("NH2", False), ("NH", False)): (0, -0.48),
             (("NH2", False), ("N2H2", False)): (-0.4, -0.12), (("NH", False), ("N2H2", False)): (0.32, 0.05),
             (("NH", False), ("N", False)): (0.3, 0.12), (("N2O", False), ("N2", False)): (0, 0.32),
             (("N2O", True), ("N2", True)): (0, 0.32), (("NNH", True), ("N2", True)): (0.12, -0.36),
             (("NO", True), ("N2O", True)): (0.0, 0.3), (("NO", True), ("NNH", True)): (-0.3, -0.18),
             (("NO", True), ("N2", True)): (0.35, 0.0)}

def key(n):
    return (n["species"], bool(n["oxidized"]))


def colour(k):
    return OXIDIZED if k[1] in (True, "exit") else NEVER_OXIDIZED


def num(x):
    v = 100 * x
    return f"{v:.0f}" if v >= 9.95 else f"{v:.1f}"


edges = [e for e in G["edges"] if e["steps"] >= MIN_STEPS]
for e in edges:
    a, z = key(e["from"]), key(e["to"])
    assert a in POS and (z in POS or z in N2_EXITS), (a, z)
exit_share = {key(n): n["share"] for n in G["exits"]}
assert set(exit_share) <= {("N2", False), ("N2", True), ("NO", True)}, exit_share
exit_share[("NO", "exit")] = A["to_NO"]           # NO and NO2 leaving
cross = sum(e["steps"] for e in G["edges"] if not e["from"]["oxidized"] and e["to"]["oxidized"])
cross_drawn = sum(e["steps"] for e in edges if not e["from"]["oxidized"] and e["to"]["oxidized"])

use_prosper_style()
fig = plt.figure(figsize=(180 * MM, 128 * MM), layout="none")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(-0.05, 10.85)
ax.set_ylim(-1.0, 7.45)
ax.set_aspect("equal")
ax.axis("off")

# lanes
ax.add_patch(plt.Rectangle((-0.05, -1.0), 9.2, LANE_Y + 1.0, fc=OXIDIZED, alpha=0.10, lw=0, zorder=0))
ax.plot([-0.05, 9.15], [LANE_Y, LANE_Y], color=OXIDIZED, lw=2.2, ls=(0, (6, 3)), zorder=0.5)
ax.text(0.05, LANE_Y + 0.15, "never\nbonded to O", fontsize=ANNOT_PT, fontweight="bold",
        color=NEVER_OXIDIZED, va="bottom", ha="left", linespacing=1.1)
ax.text(0.05, LANE_Y - 0.15, "bonded to O\nat least once", fontsize=ANNOT_PT, fontweight="bold",
        color=OXIDIZED, va="top", ha="left", linespacing=1.1)
ax.text(0.05, 7.05, "fuel N", fontsize=ANNOT_PT, fontweight="bold", va="center", ha="left")

# boxes
boxes = {}
for k, (x, y) in POS.items():
    boxes[k] = ax.text(x, y, TEX[k[0]], fontsize=NODE_PT, fontweight="bold", ha="center", va="center",
                       zorder=5, color=colour(k),
                       bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=colour(k), lw=2.6))
ax.annotate("", xy=(POS[("NH3", False)][0], 5.32), xytext=(POS[("NH3", False)][0], 6.8),
            arrowprops=dict(arrowstyle=ArrowStyle("-|>", head_length=0.5, head_width=0.3), lw=3.0,
                            color=NEVER_OXIDIZED, mutation_scale=22, shrinkA=0, shrinkB=0))
exit_text = {("N2", False): "N$_2$", ("N2", True): "N$_2$", ("NO", "exit"): "NO$_x$"}
for k, (y0, y1) in EXITS.items():
    ax.add_patch(FancyBboxPatch((EXIT_X0, y0), EXIT_X1 - EXIT_X0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.15",
                                fc="white", ec=colour(k), lw=OUTLINE_PT, zorder=4))
    share = exit_share.get(k, 0.0)
    ax.text((EXIT_X0 + EXIT_X1) / 2, (y0 + y1) / 2, f"{exit_text[k]}\n{100 * share:.1f}%" if share >= 0.01
            else f"{exit_text[k]}\n{100 * share:.2f}%", fontsize=NODE_PT, fontweight="bold", ha="center",
            va="center", color=colour(k), zorder=5, linespacing=1.15)
ax.text((EXIT_X0 + EXIT_X1) / 2, 7.4, "leaves as", fontsize=ANNOT_PT, fontweight="bold", ha="center",
        va="top")
fig.canvas.draw()
# Box outlines in data coordinates, so every arrow is cut at its box the same way in the PDF and the PNG.
inv = ax.transData.inverted()
rects = {}
for k, t in boxes.items():
    (bx0, by0), (bx1, by1) = inv.transform(t.get_bbox_patch().get_window_extent())
    rects[k] = (bx0 - 0.04, by0 - 0.04, bx1 + 0.04, by1 + 0.04)


def inside(rect, x, y):
    return rect[0] <= x <= rect[2] and rect[1] <= y <= rect[3]


def arrow(a, p1, rad, steps, col, label_t=0.5, offset=(0.0, 0.0), target=None):
    """A quadratic arc (matplotlib's arc3) from box a to p1, cut where it leaves box a and enters box target."""
    (x0, y0), (x1, y1) = POS[a], p1
    cx, cy = (x0 + x1) / 2 + rad * (y1 - y0), (y0 + y1) / 2 - rad * (x1 - x0)

    def bez(t):
        return ((1 - t) ** 2 * x0 + 2 * t * (1 - t) * cx + t ** 2 * x1,
                (1 - t) ** 2 * y0 + 2 * t * (1 - t) * cy + t ** 2 * y1)
    ts = [i / 1000 for i in range(1001)]
    t0 = next(t for t in ts if not inside(rects[a], *bez(t)))
    t1 = 1.0 if target is None else next(t for t in reversed(ts) if not inside(rects[target], *bez(t)))
    q0, q2 = bez(t0), bez(t1)
    w0, w1, w2 = (1 - t0) * (1 - t1), (1 - t0) * t1 + t0 * (1 - t1), t0 * t1
    q1 = (w0 * x0 + w1 * cx + w2 * x1, w0 * y0 + w1 * cy + w2 * y1)
    lw = 1.6 + 9.0 * steps
    ax.add_patch(FancyArrowPatch(path=Path([q0, q1, q2], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), lw=lw,
                                 color=col, arrowstyle=ArrowStyle("-|>", head_length=0.5, head_width=0.42),
                                 mutation_scale=9 + 1.3 * lw, shrinkA=0, shrinkB=0, zorder=3,
                                 joinstyle="miter", capstyle="butt"))
    lx, ly = bez(label_t)
    ax.text(lx + offset[0], ly + offset[1], num(steps), fontsize=EDGE_PT, ha="center", va="center", color=col,
            fontweight="bold", zorder=6, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none"))


for e in sorted(edges, key=lambda e: e["steps"]):
    a, z = key(e["from"]), key(e["to"])
    is_exit = z in N2_EXITS
    p1 = (EXIT_X0, EXIT_Y[(a, z)]) if is_exit else POS[z]
    arrow(a, p1, RAD.get((a, z), 0.0), e["steps"], colour(z), LABEL_T.get((a, z), 0.5),
          LABEL_OFF.get((a, z), (0.0, 0.0)), None if is_exit else z)

# the NO + NO2 exit: outflow of the NO node
no_exit = exit_share[("NO", True)]
arrow(("NO", True), (EXIT_X0, EXIT_Y[(("NO", True), ("NO", "exit"))]), RAD[(("NO", True), ("NO", "exit"))],
      no_exit, OXIDIZED)

for problem in check_figure(fig):
    print(problem)
(HERE / "figures").mkdir(exist_ok=True)
save(fig, str(HERE / "figures" / "fig_markov_chain"))

# caption, every number from the data file
ox, to_no, surv = A["oxidized"], A["to_NO"], A["survival"]
n2_never, n2_ox = exit_share[("N2", False)], exit_share[("N2", True)]
top = {(key(e["from"]), key(e["to"])): e for e in G["edges"]}
nh_hno = top[(("NH", False), ("HNO", True))]["steps"]
n_no = top[(("N", False), ("NO", True))]["steps"]
no_n2 = top[(("NO", True), ("N2", True))]["steps"]
caption = rf"""% Written by fig_markov_chain.py from data/markov_chain.json. Do not edit the numbers by hand.
\begin{{figure}}
\centering
\includegraphics[width=\textwidth]{{fig_markov_chain.pdf}}
\caption{{The Markov chain of the fuel nitrogen atoms in the staged reactor, for the mechanism of
Stagni et al.\ (rich $\phi$ {D['phi_rich']:.2f} and {1e3 * D['tau_rich']:.0f}~ms, then air to $\phi$
{D['phi_lean']:.1f} and {1e3 * D['tau_lean']:.0f}~ms, {D['p_atm']:.0f}~atm, inlet {D['T_in']:.0f}~K). A
state of the chain is a nitrogen atom at one position in one species, together with its bond history.
Here the states are collected by species and by whether the atom has ever been bonded to oxygen (upper
and lower lane). Each number is the expected number of steps along the arrow per 100 fuel nitrogen atoms,
summed over both stages; arrows below {100 * MIN_STEPS:.0f} are not drawn. The boxes on the right are
the absorbing states, the outflow of the lean stage; the NO$_x$ box counts NO and NO$_2$. Of the fuel
nitrogen, {100 * ox:.1f}\% crosses into the lower lane, mostly from NH to HNO ({100 * nh_hno:.1f}, by
NH + OH $\rightarrow$ HNO + H) and from N to NO ({100 * n_no:.1f}, by N + OH $\rightarrow$ NO + H). Most
of it returns to N$_2$, directly from NO ({100 * no_n2:.1f}, mostly by N + NO $\rightarrow$ N$_2$ + O),
through N$_2$O and through NNH. Only {100 * to_no:.2f}\% leaves as NO or NO$_2$, which is
{100 * surv:.1f}\% of the oxidized nitrogen. {100 * n2_never:.1f}\% of the fuel nitrogen leaves as N$_2$
without ever being bonded to oxygen, and {100 * n2_ox:.1f}\% leaves as N$_2$ after being bonded to
oxygen. The arrows that are not drawn carry {100 * (cross - cross_drawn):.1f}\% of the fuel nitrogen into
the lower lane.}}
\label{{fig:markov_chain}}
\end{{figure}}
"""
(HERE / "figures" / "fig_markov_chain_caption.tex").write_text(caption)
print(f"oxidized {ox:.4f}, drawn crossings {cross_drawn:.4f}, to NO {to_no:.5f}, edges drawn {len(edges)}")
