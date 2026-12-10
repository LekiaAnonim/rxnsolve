"""Check that each repaired mechanism file has the chemistry of the published files.

Usage: python repair_check.py data/repair_check.json

staged_batch.py uses a repaired file from ammonia_mechanisms/cantera_yaml/ when the published file does not
load in Cantera 3.2. For each of these mechanisms the script compares the repaired file with the files in
the download folder of its paper:
  species      the species of the repaired file against the SPECIES block of the published mechanism
  numbers      every number of every reaction and every NASA polynomial of the repaired file, looked up among
               the numbers of the published files
  expressions  every rate expression of the published mechanism (the Arrhenius line of a reaction and its
               LOW, HIGH and PLOG lines), looked up among the rate expressions of the repaired file
  photons      the published reactions that contain the photon symbol HV, which Cantera cannot read
Reads data/staged_scan.json and the mechanism index. Run with /opt/anaconda3/envs/pyteck310/bin/python.
"""
import csv
import json
import pathlib
import re
import sys
import tempfile

import cantera as ct
from ruamel.yaml import YAML

HERE = pathlib.Path(__file__).parent
ROOT = HERE / ".." / ".." / ".." / "ammonia_mechanisms"
INDEX = {r["folder"].split(";")[0].strip(): r for r in csv.DictReader(open(ROOT / "mechanism_index.csv"))}
NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?"
LINE = re.compile(rf"^(\S.*?=.*?)\s+({NUM})\s+({NUM})\s+({NUM})\s*$")
AUX = re.compile(r"^(LOW|TROE|PLOG|REV|SRI|CHEB|TCHEB|PCHEB|DUP\w*|HIGH)\b", re.I)
SKIP = (".pdf", ".doc", ".docx", ".xls", ".xlsx", ".zip", ".rar", ".png", ".jpg")


def num(s):
    return float(s.replace("D", "E").replace("d", "e"))


def numbers(text):
    return {num(m) for m in re.findall(NUM, text)}


def uncomment(text):
    return "\n".join(line.split("!")[0] for line in text.splitlines())


def close(u, v):
    return u == v or abs(u - v) <= 1e-9 * max(abs(u), abs(v))


def found(v, pool):
    return v in pool or any(close(v, p) for p in pool)


def repaired(folder):
    """The repaired file, read by Cantera and written again in the units of its header."""
    path = ROOT / "cantera_yaml" / f"{folder}.yaml"
    head = re.search(r"^units: \{(.*)\}", path.read_text(errors="replace"), re.M).group(1)
    units = dict(kv.split(": ") for kv in head.split(", "))
    gas = ct.Solution(str(path))
    with tempfile.TemporaryDirectory() as d:
        out = pathlib.Path(d) / "m.yaml"
        gas.write_yaml(str(out), units=units, header=False, skip_user_defined=True)
        return gas, YAML(typ="safe").load(out.read_text())


def expressions(rx):
    """The (A, b, Ea) of every rate expression of a reaction of the repaired file."""
    out = [tuple(float(rx[k][x]) for x in ("A", "b", "Ea"))
           for k in ("rate-constant", "high-P-rate-constant", "low-P-rate-constant") if k in rx]
    return out + [tuple(float(rc[x]) for x in ("A", "b", "Ea")) for rc in rx.get("rate-constants", [])]


def reaction_numbers(rx):
    vals = [v for e in expressions(rx) for v in e]
    vals += [float(v) for v in rx.get("Troe", {}).values()] + [float(v) for v in rx.get("efficiencies", {}).values()]
    return vals + [float(v) for row in rx.get("data", []) for v in row]


def published(mech):
    """Each reaction of the published mechanism with its rate expressions, from the REACTIONS block."""
    body = re.search(r"^\s*REAC\w*.*?$(.*)", mech, re.S | re.M | re.I).group(1)
    lines = [line.strip() for line in body.splitlines()]
    out = []
    for i, line in enumerate(lines):
        m = LINE.match(line)
        if not m or AUX.match(line):
            continue
        aux = []
        for nxt in lines[i + 1:]:
            if LINE.match(nxt) and not AUX.match(nxt):
                break
            aux.append(nxt)
        kinds = [a.split("/")[0].strip().upper() for a in aux if "/" in a]
        placeholder = any(k in ("PLOG", "CHEB", "TCHEB", "PCHEB") for k in kinds)
        exprs = [] if placeholder else [("line", tuple(num(x) for x in m.group(2, 3, 4)))]
        for a in aux:
            k = a.split("/")[0].strip().upper()
            vals = [num(x) for x in re.findall(NUM, a.split("/", 1)[1])] if "/" in a else []
            if k in ("LOW", "HIGH") and len(vals) >= 3:
                exprs.append((k, tuple(vals[:3])))
            elif k == "PLOG" and len(vals) >= 4:
                exprs.append((f"PLOG {vals[0]:g} atm", tuple(vals[1:4])))
        out.append({"equation": m.group(1), "expressions": exprs})
    return out


def has_nitrogen(equation, gas):
    names = {n.upper(): n for n in gas.species_names}
    for tok in re.split(r"<=>|=>|=|\(\+[^)]*\)|\+", equation.replace(" ", "")):
        tok = re.sub(r"^\d+(\.\d+)?", "", tok).upper()
        if tok in names and gas.species(names[tok]).composition.get("N", 0) > 0:
            return True
    return False


def check(folder):
    ix = INDEX[folder]
    mech_path = ROOT / "downloads" / ix["main_mechanism_file"]
    top = mech_path
    while top.parent != ROOT / "downloads":
        top = top.parent
    files = [p for p in top.rglob("*") if p.is_file() and p.suffix.lower() not in SKIP]
    mech = uncomment(mech_path.read_text(errors="replace"))
    rx_pool = numbers(mech)
    all_pool = set().union(*(numbers(uncomment(p.read_text(errors="replace"))) for p in files))
    gas, doc = repaired(folder)
    rx_bad = [rx["equation"] for rx in doc["reactions"] if any(not found(v, rx_pool) for v in reaction_numbers(rx))]
    th_bad = []
    for s in doc["species"]:
        th = s["thermo"]
        vals = [float(v) for v in th.get("temperature-ranges", [])] + [float(v) for r in th.get("data", []) for v in r]
        if any(not found(v, all_pool) for v in vals):
            th_bad.append(str(s["name"]))
    block = re.search(r"^\s*SPEC\w*\b(.*?)^\s*END", mech, re.S | re.M | re.I).group(1).split()
    species_pub = {s for s in block if s.upper() not in ("SPECIES", "SPEC")}
    have = [e for rx in doc["reactions"] for e in expressions(rx)]
    pub = published(mech)
    missing = [{"equation": r["equation"], "expression": k, "A_b_Ea": e, "contains_N": has_nitrogen(r["equation"], gas)}
               for r in pub for k, e in r["expressions"] if not any(all(close(u, v) for u, v in zip(e, h)) for h in have)]
    photons = [r["equation"] for r in pub if re.search(r"(^|\+)HV(\+|=|$)", r["equation"].replace(" ", ""), re.I)]
    return {"folder": folder, "load_error": ix["cantera_3.2_check"], "main_file": ix["main_mechanism_file"],
            "species_repaired": gas.n_species, "species_same": set(gas.species_names) == species_pub,
            "reactions_repaired": gas.n_reactions, "reaction_lines_published": len(pub),
            "reactions_with_numbers_not_published": rx_bad, "species_with_thermo_not_published": th_bad,
            "published_expressions_not_in_repaired": missing, "photon_reactions": photons}


def main():
    scan = json.load(open(HERE / "data" / "staged_scan.json"))
    folders = [r["folder"] for r in scan if r["source"] == "cantera_yaml"]
    out = [check(f) for f in folders]
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    for r in out:
        print(r["folder"], "species same:", r["species_same"], "numbers not published:",
              len(r["reactions_with_numbers_not_published"]) + len(r["species_with_thermo_not_published"]),
              "expressions removed:", [(m["equation"], m["expression"]) for m in r["published_expressions_not_in_repaired"]],
              "photon reactions:", r["photon_reactions"])


if __name__ == "__main__":
    main()
