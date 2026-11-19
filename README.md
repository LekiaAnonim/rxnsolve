# rxnsolve: reaction-constrained species identification for CHEMKIN files

A second species-identification system for Prometheus, independent of RMG-Py.
The RMG importer (`importChemkin.py`) asks *"does an RMG reaction family
reproduce this CHEMKIN reaction?"*. rxnsolve instead solves the chemistry
directly: for each candidate structure it works out the Lewis structure
(bond orders, lone pairs, radicals, formal charges), the atom-to-atom mapping
of every reaction, the bonds broken and formed, the atoms that move, and the
electron flow. It then asks which structure lets the whole mechanism run with
the fewest bond changes, consistent with the thermochemistry.

Pure Python 3.9+, standard library only. No RDKit, no RMG, no cluster.

## What it does

| Piece | Module | Output |
|---|---|---|
| Lewis structures | `lewis.py` | bond orders, lone pairs, unpaired electrons, formal charges, all resonance forms, electron census |
| Reaction solver | `mcd.py` | minimum-chemical-distance atom map, σ bonds broken/formed, π-bond order changes, atoms transferred between molecules, per-atom Δ(lone pairs, radicals, charge), fishhook/full arrows, reaction class |
| Isomer enumeration | `isomers.py` | every constitutional isomer of a formula with a valid Lewis structure + a chemical-plausibility prior |
| Name hints | `names.py` | aliases (GRI/USC/Aramco/LLNL), condensed formulas (`CH3CH(OH)CH3`), LLNL patterns (`C7H14OOH2-4`, `NC7KET24`), N-/I-/S-/T- prefixes |
| Thermo evidence | `thermo.py` | thermo library + Benson-style group additivity learned from `RMG-models` |
| Identification | `identify.py` | iterative constraint propagation over the whole mechanism; audit of existing `SMILES.txt` |
| Drawing / report | `draw.py`, `report.py` | SVG Lewis structures (lone-pair and radical dots, charges) and atom-mapped mechanisms with curly arrows; a static report site with one evidence page per species |
| Web app | `webapp.py`, `pipeline.py` | connect RMG-models, pick a mechanism, run identify/audit, browse the reports |

## Electron spin (singlet, doublet, triplet, ...)

Identity is the connectivity, so CH₂ and CH₂(S) share one structure. Spin is a
separate label, the multiplicity 2S+1, set in this order:

1. the `--known` SMILES. An explicit prefix (`singlet[CH2]`, `triplet[O]`) always
   wins. A bare bracket SMILES follows RMG's convention, where every unfilled
   valence is a radical (`[CH2]` is a triplet). For the ground-state species in
   item 3 the table overrides it instead, so `[C]` is read as triplet carbon
   rather than a quintet, and `[CH]` as a doublet rather than a quartet.
2. spin labels in the name: `(S)`, `CH2S`, `S-CH2`, `CH2*`, `SING`, `(1D)` → singlet;
   `(T)`, `TRIP` → triplet. `--no-spin-labels` turns this off.
3. Hund's-rule ground states where Lewis theory pairs electrons wrongly: O₂, CH₂, O,
   C, S, Si, NH, S₂, SO, NCN, CCO are triplets; N is a quartet; CH is a doublet
4. otherwise the Lewis solver pairs every electron it can: an odd electron count
   gives a doublet, an even count gives a singlet

The multiplicity is the target number of unpaired electrons for the Lewis solver.
It spreads radicals over atoms before it splits a lone pair, so triplet O₂ is
·O–O· and singlet CH₂ keeps a lone pair. Output SMILES carry a prefix
(`singlet[CH2]`, `singlet[O]`) whenever RMG's bracket convention would otherwise
imply a different spin. The reaction solver checks spin conservation (Wigner's
rule: some total spin must be reachable from both sides) and marks steps such
as `triplet CH2 + H2 -> CH4` as spin-forbidden.

## How a species is identified

For a species *S* and candidate structure *c*:

```
log P(c | mechanism) = prior(c) + name(c) + thermo(c) + entropy_cp(c) + kinetics(c)
                       + Σ_reactions −1.5 · w_r · (d_r(c) − min d_r)
```

* **formula:** hard constraint from the NASA thermo card.
* **prior(c):** Lewis-structure plausibility. It penalizes carbenes, charge separation, ylides, small rings, O–O–O chains and enols, and gives aromatic rings a bonus.
* **name(c):** a soft hint only.
* **thermo(c):** two sources:
  * the library vote: same-formula records whose H₂₉₈/S₂₉₈ match.
  * otherwise, group additivity vs. the mechanism's NASA H₂₉₈.

  This term is robust to bad thermo cards: a mismatch saturates at −3, and when no candidate fits, the species' thermo counts a quarter as much.
* **entropy_cp(c):** S₂₉₈ and Cp from 300 to 1500 K predicted from the structure
  (group additivity plus R ln(2S+1) for spin) against the species' own thermo
  card. Rings have lower entropy than their open-chain isomers. Sigma widens for
  groups seen in few structures, deviations within one sigma are ignored, and a
  card whose H₂₉₈ fits no candidate is down-weighted as a whole.
* **kinetics(c):** competing H-abstraction channels from one parent, where the
  other product is already identified. A larger A should go with more
  equivalent hydrogens, a lower Ea with the weaker C–H bond. Each contradiction
  costs ln(0.1/0.9) ≈ −2.2, at most three per species.
* **d_r(c):** the minimum number of σ bonds broken + formed to run reaction *r* with *S = c*, with every other species of *r* already resolved. Elementary steps need 1–3 edits.
* **w_r:** 0.25 for lumped steps (3+ species on one side). It is halved again when no candidate explains the step in under 3 edits.

What thermochemistry is available decides how it is used:

| Available | Used |
|---|---|
| `data/thermo_library.json` (from `build-thermo`) | library votes, plus group additivity fitted on the library (refitted without the mechanism under test when it is left out) |
| only `data/group_additivity.json` (715 saved group values) | group additivity alone; the report says "group additivity only" |
| neither | no thermochemistry; the run log and report say so |

USC Mech II blind scores 104 correct with the library, 89 with group additivity
alone, and 64 with no thermochemistry. The saved group values were fitted on all
of RMG-models, USC included, so 89 is somewhat optimistic. `build-thermo`
rewrites both files.

Candidates come from three places:

* the formula (complete enumeration for small species)
* the name
* **reaction-driven generation:** structures assembled from the fragments left when the known species are carved out of the other side of a reaction. This is the main source for large species.

Species that pass the confidence threshold (0.90, relaxed to 0.5 if stuck) are fixed. That turns more reactions into witnesses for the rest. Two species never receive the same structure.

## Benchmarks against the RMG importer's identifications

Each `RMG-models/*/SMILES.txt` (from `importChemkin.py`) is hidden and used as
the answer key. The mechanism under test is excluded from the thermo library.
*blind* = species names are not used as structure hints (formula + thermo +
reactions only). Spin labels such as `(S)` are still read unless
`--no-spin-labels` is given. They don't affect the scores, which compare
connectivity.

Run `python benchmarks/benchmark.py <model> --mode names|blind`. Current numbers are
in `benchmarks/RESULTS.md`.

## Web app

```bash
python -m rxnsolve serve --models ../RMG-models      # then open http://127.0.0.1:8770
```

The app lists every mechanism folder under the connected directory: the RMG-models
layout with `import.sh`, or any folder with a CHEMKIN `*.inp`. You can connect a
different folder from the page. Pick a mechanism, choose **Identify** or **Audit
SMILES.txt, then identify the rest**, and press Run. Progress shows live. Each run
writes a report site under `rxnsolve_runs/<model>/<time>-<mode>/`, and earlier
runs stay listed. The server only listens on 127.0.0.1.

Options:

* **Use species names as hints**: off means blind mode.
* **Start from the structures in SMILES.txt**: those structures are taken as given.
* **Leave this mechanism out of the thermo library**: keep this on for an honest
  test. Otherwise its own thermo matches itself.
* **Use thermochemistry.**

## The report

Every run (CLI or app) writes a small static site:

* `index.html`: summary numbers, the six-step identification process, audit flags
  and a searchable species table. The "deciding evidence" column names what
  separated the winner from the runner-up (e.g. `thermochemistry +8.3, name +1.5`).
* `species/<id>.html`: one page per species, laid out as the argument for its
  structure:
  * the Lewis structure and electron counts (valence electrons, bonding pairs,
    lone pairs, unpaired electrons, spin state, formal charges)
  * then the numbered evidence chain: Formula → Candidates → Lewis structure →
    Name → Thermochemistry → Reactions (bond edits for this structure vs. the
    runner-up) → Decision (probability bars)
  * the deciding reactions, solved with the atom map, curly arrows and spin check
* `reactions.html`: every solved reaction, filterable by species, reaction class
  and spin.

## Usage

```bash
# identify every species (optionally seed with species you already know)
python -m rxnsolve identify chem.inp -t therm.dat -k SMILES.txt -o out/
#   -> out/index.html (report site)  out/SMILES.txt (RMG importer format)  out/identification.json

# check an existing identification (e.g. an RMG-models SMILES.txt)
python -m rxnsolve audit chem.inp -t therm.dat -k SMILES.txt -o audit/
#   each given structure is re-scored against alternatives with every other
#   species held fixed; flagged when an alternative is > e^3 (20x) more likely.
#   Then the species the SMILES file does not cover are identified, seeded by
#   the given ones (--audit-only skips that step).

# solve one reaction: bonds broken/formed, atoms moved, arrows, class
python -m rxnsolve solve "CCO[O] >> C=C + [O]O" --svg ho2_elim.svg

# Lewis structures / resonance / electron census
python -m rxnsolve lewis "[O-][O+]=O"

# all constitutional isomers of a formula, ranked by plausibility
python -m rxnsolve isomers C3H6O

# rebuild the thermo library from identified models
python -m rxnsolve build-thermo --models ../RMG-models
```

Python API:

```python
from rxnsolve.identify import identify
ident = identify("chem.inp", "therm.dat", known="SMILES.txt", use_names=True)
ident.solve_all_reactions()
print(ident.smiles_txt())
```

## Tests

```bash
python3 -m unittest discover -s tests -v
```

## Known limits

* Stereochemistry (cis/trans, R/S) is not represented. Positional isomers that no
  reaction or thermo card can separate (e.g. o- vs p-cresol) stay ambiguous; the
  report lists the ranked alternatives.
* σ-edit counting favours very reactive structures (carbenes, ylides) in lumped
  reactions. Priors and the thermo term correct most of this, but lumped
  mechanisms give weaker evidence.
* Group additivity overestimates aromatics by about 5–7 kcal/mol (benzene 26.9 vs
  19.8). That is still more than 40 kcal/mol from the open-chain isomers.
* The thermo library is only as good as the identifications it is built from.
  `audit` flags suspect entries. For example, `PCI2017/111-Jin` lists `pC3H4`
  (propyne) as `[CH]C=C`.
* Pure Python: a 250-species / 1,500-reaction mechanism takes about 1–3 minutes.
* Memory: the bond-deletion cache keeps at most 200,000 states (about 1.6 GB),
  least recently used first out. Without the cap, Narayanaswamy reached 14 GB
  in 200 s and 18 GB per run later. A run now stays near 3 GB.
* Limits count work, not seconds. Work is the number of bond-deletion states
  built, node visits in canonical labelling and nodes of the Lewis search, each
  weighted by its measured cost. A run therefore stops at the same point on any
  machine and under any load, and the same input gives the same result. Each
  run starts with empty structure caches, so this also holds for a second run
  in the web app.
* Identification gives each open species about 15 s of work per round (on the
  benchmark laptop), and a run stops after about 30 minutes of work. Bond-edit
  distances are cached, so the next round continues where the last one
  stopped. A species that was cut off is only decided once at least 10 of its
  reactions have been scored. `--time-limit` adds a wall-clock stop; results
  then depend on machine speed.
* `audit` checks each species on at most 24 witness reactions (elementary and
  small first) and 40 alternatives, within about 20 s of work. Species that
  run out of work are listed as partly checked. It takes about 1 minute for a
  110-species model.
* Input: CHEMKIN gas-phase files. Thermo cards may be double-spaced, carry
  comments after the card number, use the extended `&` layout, or live in a file
  whose name differs from `import.sh`; a mechanism without a SPECIES block takes
  its species from the reactions. Other formats (FlameMaster "Let allowed atoms
  be…", surface/catalyst blocks) are reported as unreadable rather than run.
  All 134 RMG-models folders were scanned: formulas are found for 57,147 of
  57,240 species; the 4 unreadable models are of that kind.
* Output prefixes `doublet`/`quartet` (e.g. `doublet[CH]`) are understood by
  rxnsolve. RMG's importer may only read `singlet`/`triplet`.
