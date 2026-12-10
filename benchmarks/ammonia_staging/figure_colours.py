"""One colour and line style per mechanism group, shared by every figure of this study."""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import COLOURS  # noqa: E402

CORE = {"colour": COLOURS["black"], "marker": "o"}
OUTLIERS = {
    "070_Kovacs_2026": {"label": "Kovács 2026", "colour": COLOURS["blue"], "ls": (0, (6, 2.5)), "marker": "s"},
    "193_Li_2026": {"label": "Li 2026", "colour": COLOURS["vermilion"], "ls": (0, (8, 2.5, 2, 2.5)), "marker": "D"},
    "277_Ren_2026": {"label": "Ren 2026", "colour": COLOURS["purple"], "ls": (0, (2, 2)), "marker": "^"},
}

# Atom histories: a nitrogen atom that has never been bonded to oxygen, and one that has.
NEVER_OXIDIZED = COLOURS["black"]
OXIDIZED = COLOURS["green"]

# The nitrogen radical that oxidizes a nitrogen atom (with OH, O or O2) or pairs an oxidized one with
# another N (with NO or N2O). Yellow is a fill only, so it gets a hatch and a black outline.
RADICAL = {
    "NH": {"label": "NH", "colour": COLOURS["orange"], "hatch": ""},
    "N": {"label": "N", "colour": COLOURS["sky"], "hatch": "///"},
    "NH2": {"label": "NH$_2$", "colour": "#F0E442", "hatch": "..."},
    "other": {"label": "other", "colour": "#D0D0D0", "hatch": ""},
}
# The model before a correction: rate terms followed as separate reactions.
BEFORE = COLOURS["grey_points"]
