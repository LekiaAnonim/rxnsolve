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
