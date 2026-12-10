"""Build refs.bib from Crossref BibTeX, with our own keys and cleaned titles.

Usage: python fetch_bib.py [OUT]. Needs network access to api.crossref.org.
The mechanism references (keys m<folder>) come from the DOIs in
ammonia_mechanisms/mechanism_index.csv for the folders in data/staged_scan.json.
"""
import csv, json, pathlib, re, sys, time, urllib.request
HERE = pathlib.Path(__file__).resolve().parent
OUT = sys.argv[1] if len(sys.argv) > 1 else HERE / "refs.bib"
REFS = {
 "valera2018": "10.1016/j.pecs.2018.07.001", "kobayashi2019": "10.1016/j.proci.2018.09.029",
 "glarborg2018": "10.1016/j.pecs.2018.01.002", "somarathne2017": "10.1016/j.ijhydene.2017.09.089",
 "mashruk2020": "10.1016/j.ijhydene.2020.10.204", "gubbi2024": "10.1115/1.4064219",
 "bedick2025": "10.1115/1.4069551", "lamioni2024": "10.1016/j.applthermaleng.2024.122734",
 "szanthoffer2023": "10.1016/j.jaecs.2023.100127", "girhe2024": "10.1016/j.combustflame.2024.113560",
 "grinbergdana2024": "10.1021/acs.energyfuels.4c03352", "revel1994": "10.1051/jcp/1994910365",
 "grcar2006": "10.1080/13647830600551917", "helbig2024": "10.1016/j.combustflame.2024.113330",
 "bai2015": "10.1021/jz502239v", "bai2015sens": "10.1021/acs.jpca.5b07655",
 "bai2019": "10.1016/j.combustflame.2019.01.006", "laurent2016": "10.1016/j.combustflame.2016.08.016",
 "turanyi2014": "10.1007/978-3-662-44562-4", "jochum1980": "10.1002/anie.198004953",
}
rows = list(csv.DictReader(open(HERE.parents[3] / "ammonia_mechanisms" / "mechanism_index.csv")))
scan = json.load(open(HERE.parent / "data" / "staged_scan.json"))
folders = {r["folder"] for r in scan}
for r in rows:
    f = r["folder"].split(";")[0].strip()
    if f in folders and r["doi"]:
        REFS["m" + f] = r["doi"]
def clean(b):
    b = re.sub(r"<(?:mml:)?sub>(.*?)</(?:mml:)?sub>", r"$_{\1}$", b)
    b = re.sub(r"<(?:mml:)?sup>(.*?)</(?:mml:)?sup>", r"$^{\1}$", b)
    b = re.sub(r"</?[a-zA-Z:]+[^>]*>", "", b)
    b = b.replace("&amp;", r"\&").replace("&lt;", "<").replace("&gt;", ">")
    b = b.replace("–", "--").replace("—", "--").replace("’", "'").replace("‘", "'")
    b = b.replace("“", "``").replace("”", "''").replace("α", r"$\alpha$").replace("β", r"$\beta$")
    b = b.replace(" ", " ").replace(" ", " ").replace("‐", "-").replace("−", "-")
    return b
def formulas(t):
    """Subscript the digits of chemical formulas in a title (NH3 -> NH$_{3}$)."""
    t = re.sub(r"\bNOx\b", r"NO$_x$", t)
    sub = lambda m: re.sub(r"(\d+)", r"$_{\1}$", m.group(1)) if re.search(r"\d", m.group(1)) else m.group(1)
    return re.sub(r"(?<![\w$\\])((?:[A-Z][a-z]?\d*)+)(?!\w)", sub, t)
out = []
for key, doi in REFS.items():
    req = urllib.request.Request(f"https://api.crossref.org/works/{doi}/transform/application/x-bibtex",
                                 headers={"User-Agent": "bib-builder/1.0"})
    try:
        b = urllib.request.urlopen(req, timeout=30).read().decode("utf-8")
    except Exception as e:
        print("FAIL", key, doi, e); continue
    b = re.sub(r",\s*month=\w+", "", b)
    b = re.sub(r",\s*url=\{[^}]*\}", "", b)
    b = re.sub(r"title=\{(.*?)\},\s*(?=\w+=)", lambda m: "title={{" + m.group(1) + "}}, ", b, count=1)
    b = re.sub(r"^@(\w+)\{[^,]*,", lambda m: "@" + m.group(1) + "{" + key + ",", b.strip(), count=1)
    b = re.sub(r",\s*(\w+)=", r",\n  \1=", b)
    b = clean(b)
    b = re.sub(r"title=\{\{(.*?)\}\}", lambda m: "title={{" + formulas(m.group(1)) + "}}", b, count=1)
    out.append(b)
    time.sleep(0.4)
out.append("""@book{kemeny1960,
  title={Finite Markov Chains},
  author={Kemeny, John G. and Snell, J. Laurie},
  publisher={D. Van Nostrand},
  address={Princeton, NJ},
  year={1960}
}""")
out.append("""@misc{cantera,
  title={Cantera: An Object-oriented Software Toolkit for Chemical Kinetics, Thermodynamics, and Transport Processes},
  author={Goodwin, David G. and Speth, Raymond L. and Moffat, Harry K. and Weber, Bryan W.},
  note={Version 3.2},
  doi={10.5281/zenodo.1174508},
  year={2025}
}""")
open(OUT, "w").write("\n\n".join(out) + "\n")
print(len(out), "entries")
