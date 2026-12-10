"""Names shared by the figure scripts and manuscript_numbers.py.

canon(): a reaction equation as a direction-free set of its two sides, so that the same step written
in either direction, or with different third bodies, gets one key.
oxidizing_radical(), pairing_radical(): the nitrogen radical (NH, N or NH2) that takes part in a step
that gives a nitrogen atom its first bond to oxygen, or that makes the N-N bond an oxidized nitrogen
atom leaves with. Any other step is "other".
mechanism_labels(): "Author year" for each mechanism folder, with a, b, c, ... where two mechanisms
would otherwise get the same label (in order of folder number).
"""
import csv
import pathlib
import re

HERE = pathlib.Path(__file__).parent
RADICALS = ("NH", "N", "NH2")


def side(s):
    s = re.sub(r"\(\+[^)]*\)", "", s.upper())
    out = []
    for t in s.split("+"):
        t = t.strip()
        if not t or t == "M":
            continue
        m = re.match(r"^(\d+)\s*(.*)$", t)
        n, sp = (int(m.group(1)), m.group(2)) if m else (1, t)
        out += [sp] * n
    return tuple(sorted(out))


def canon(eq):
    a, b = re.split(r"<=>|=>|=", eq, maxsplit=1)
    return frozenset([side(a), side(b)])


def _n_o(name):
    """Numbers of N and O atoms in a species name such as N2O, HNNO or T-ONNH."""
    body = max(name.split("-"), key=len)
    count = lambda el: sum(int(d or 1) for d in re.findall(el + r"(\d*)", body))  # noqa: E731
    return count("N"), count("O")


def _free(sp_side):
    """Species of one side that contain N but no O."""
    return [s for s in sp_side if _n_o(s)[0] >= 1 and _n_o(s)[1] == 0]


def oxidizing_radical(eq):
    sides = list(canon(eq))
    if len(sides) != 2:
        return "other"
    fa, fb = _free(sides[0]), _free(sides[1])
    if bool(fa) == bool(fb):
        return "other"
    f = fa or fb
    return f[0] if len(f) == 1 and f[0] in RADICALS else "other"


def pairing_radical(eq):
    sides = list(canon(eq))
    if len(sides) != 2:
        return "other"
    pa, pb = (any(_n_o(s)[0] >= 2 for s in x) for x in sides)
    if pa == pb:
        return "other"
    f = _free(sides[1] if pa else sides[0])
    return f[0] if len(f) == 1 and f[0] in RADICALS else "other"


def mechanism_labels(folders):
    index = {r["folder"].split(";")[0].strip(): r for r in
             csv.DictReader(open(HERE / ".." / ".." / ".." / "ammonia_mechanisms" / "mechanism_index.csv"))}
    base = {f: index[f]["first_author"].split()[0].rstrip(",") + " " + index[f]["year"] for f in folders}
    out = {}
    for f in sorted(folders):
        same = sorted(g for g in folders if base[g] == base[f])
        out[f] = base[f] + ("abcdefghij"[same.index(f)] if len(same) > 1 else "")
    return out
