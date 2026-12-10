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

| Piece              | Module                         | Output                                                                                                                                                                                                  |
| ------------------ | ------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Lewis structures   | `lewis.py`                   | bond orders, lone pairs, unpaired electrons, formal charges, all resonance forms, electron census                                                                                                       |
| Reaction solver    | `mcd.py`                     | minimum-chemical-distance atom map, σ bonds broken/formed, π-bond order changes, atoms transferred between molecules, per-atom Δ(lone pairs, radicals, charge), fishhook/full arrows, reaction class |
| Isomer enumeration | `isomers.py`                 | every constitutional isomer of a formula with a valid Lewis structure + a chemical-plausibility prior                                                                                                   |
| Name hints         | `names.py`                   | aliases (GRI/USC/Aramco/LLNL), condensed formulas (`CH3CH(OH)CH3`), LLNL patterns (`C7H14OOH2-4`, `NC7KET24`), N-/I-/S-/T- prefixes                                                               |
| Thermo evidence    | `thermo.py`                  | thermo library + Benson-style group additivity learned from `RMG-models`                                                                                                                              |
| Identification     | `identify.py`                | iterative constraint propagation over the whole mechanism; audit of existing `SMILES.txt`                                                                                                             |
| Drawing / report   | `draw.py`, `report.py`     | SVG Lewis structures (lone-pair and radical dots, charges) and atom-mapped mechanisms with curly arrows; a static report site with one evidence page per species                                        |
| Web app            | `webapp.py`, `pipeline.py` | connect RMG-models, pick a mechanism, run identify/audit, browse the reports                                                                                                                            |
| Candidate channels | `predict.py`, `barriers.py`  | from reactants alone, every elementary channel (bonds broken and formed, products) with what the corpus of mechanisms knows about it (the exact rate at 1000 K, a barrier-rule estimate, or no precedent). Not a mechanism generator |
| Pathways           | `pathways.py`                | for a mechanism, a fuel and a target species, the reactions that make and destroy it in a stirred reactor or a rich-then-lean pair of them, where the fuel's atoms end up and through which bonds, which steps form and break each bond type, and what the target is sensitive to (needs Cantera) |
| Levers             | `levers.py`                  | for a mechanism, a fuel and target species to raise or lower, the operating changes, inlet additions and chemistry changes (steps made faster or removed, species removed) ranked by their effect on every target, why the best ones work, and a recipe of changes applied in turn (needs Cantera) |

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

| Available                                                    | Used                                                                                                                       |
| ------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| `data/thermo_library.json` (from `build-thermo`)         | library votes, plus group additivity fitted on the library (refitted without the mechanism under test when it is left out) |
| only `data/group_additivity.json` (715 saved group values) | group additivity alone; the report says "group additivity only"                                                            |
| neither                                                      | no thermochemistry; the run log and report say so                                                                          |

A candidate with 3 or more library records is compared with their median H298.
With 1 or 2 records, the candidate keeps the better of group additivity and the
closest record, so a few records can support a structure but never penalize it
more than group additivity does. Two kinds of record do not count: a copy of the
mechanism's own polynomial (that is a vote) and a record whose polynomial more
models give to another structure (a likely misidentification in its own model).

USC Mech II blind scores 105 correct (3 wrong) with the library, 89 with group
additivity alone, and 64 (28 wrong) with no thermochemistry. The saved group values were fitted on all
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
  and a searchable species table with a drawing of each structure. The
  "deciding evidence" column names what separated the winner from the runner-up
  (e.g. `thermochemistry +8.3, name +1.5`).
* `species/<id>.html`: one page per species, laid out as the argument for its
  structure:
  * the Lewis structure and electron counts (valence electrons, bonding pairs,
    lone pairs, unpaired electrons, spin state, formal charges)
  * then the numbered evidence chain: Formula → Candidates → Lewis structure →
    Name → Thermochemistry → Reactions (bond edits for this structure vs. the
    runner-up) → Decision (probability bars)
  * the candidates: the 8 most probable structures, drawn, each with its
    probability and every evidence term (structure plausibility, name, H298,
    entropy and heat capacity, reactions, kinetics)
  * the deciding reactions, solved with the atom map, curly arrows and spin check
* `reactions.html`: every solved reaction, filterable by species, reaction class
  and spin.

## Candidate channels and barrier rules

`predict` works the other way round from `identify`. It gets only the reactants
and lists the elementary channels open to them. Each channel shows which bonds
break and form and what each radical bonds with. It also shows the rate that the
mechanisms in `RMG-models` give that channel. When other mechanisms contain the
reaction, this is their exact rate. Otherwise it is an estimate from barrier
rules fitted to those mechanisms. A channel with neither has no rate.

The output is a list of candidates, not a prediction. A channel with a corpus
rate is in other mechanisms, so a mechanism that has these reactants but lacks
the channel may be missing it. A channel without precedent is chemistry that no
mechanism in the corpus contains.

`predict` does not do the jobs that other tools already do better.

* To build or extend a mechanism, use RMG. Its reaction families and rate rules
  are curated, its rates depend on temperature and pressure, and its flux-based
  enlargement keeps only the reactions that matter at the conditions you set.
* For the rate of a channel without precedent, use quantum chemistry with
  transition-state theory, for example with ARC or KinBot. The barrier rules
  here only reproduce the rates that mechanism authors use.

`predict` works in four steps.

1. **Edits.** Every edit of at most 1 σ bond broken and 1 formed (`--break 2`
   for concerted steps such as HO₂ elimination from RO₂). A new bond needs one
   electron from each end. The electron comes from a radical site, from a bond to
   that atom broken in the same step, or from a π bond on that atom (the other
   atom of the π bond becomes the radical). A singlet carbene or nitrene also
   gets its two closed-shell steps, which form two bonds at once: insertion into
   a σ bond (CH₂(S) + CH₄ → C₂H₆) and addition across a π bond (CH₂(S) + C₂H₄ →
   cyclopropane).
2. **Products.** Each product needs a valid Lewis structure. Ylides and other
   structures with several plausibility penalties are dropped. A charge-separated
   structure is kept only if some mechanism in the thermo library contains it,
   so CO, NO₂, N₂O and O₃ stay and carbonyl oxides go. O₂, O, CH, CH₂ and the
   other Hund's-rule species get their ground-state spin. A structure written
   closed-shell is a singlet, so write ground-state O₂ as `[O][O]`. `O=O` is
   singlet O₂.
3. **Thermochemistry.** ΔH₂₉₈ and ΔS₂₉₈ come from the thermo library, as the
   median of the records with the same structure and spin. So singlet CH₂ gets
   102.5 kcal/mol and triplet CH₂ 93.5. Otherwise they come from group
   additivity. Group additivity has no values for a carbene or nitrene centre,
   so a channel with such a product that the library does not contain is
   listed without ΔH and without a rate. Spin conservation uses Wigner's rule.
4. **Rate.** When the exact reaction is in the corpus, its rate is the median
   over the mechanisms that contain it (`source` column `corpus N`), so
   H + O₂ → OH + O gets the value of 107 mechanisms. They write it as
   O + OH → H + O₂, and Kc turns it around. Otherwise the step is
   solved in its exothermic direction. Its class, the ring size of a cyclic
   transition state, the bonds broken and formed, the radical and π atoms of
   the centre and their neighbours select a rule `Ea = E0 + α·ΔH`,
   `k = degeneracy · A_site · exp(−Ea/RT)` at 1000 K (`source` column `rule`).
   An uphill step gets k of its reverse divided by Kc. Branching is shared
   among the channels with a rate.

```
$ python -m rxnsolve predict "[H]" "[O][O]"
 log10 k  branch     Ea   dH298  class                                ring deg  source      products
   13.99   99.9%    0.9   -49.2  radical recombination                   -   2  corpus 94   [O]O   [rules give 14.11]
   10.69    0.1%   15.3    16.4  substitution (H displaced)              -   1  corpus 107  [OH] + [O]   [electron-deficient centre (carbene/nitrene), 2 e- short]
```

Ea and k are at 1000 K. The second line agrees with the common expression
3.5×10¹⁵ T⁻⁰·⁴ exp(−16.6 kcal/mol / RT), which gives log10 k = 10.72.

### Where the rules come from

`fit-barriers` reads every reaction in `RMG-models` whose species all have a
structure in `SMILES.txt`. 333 folders give 155,631 reaction records and 28,027
distinct reactions. For each reaction it computes:

* k at 1000 K as written. Falloff reactions give the high-pressure limit. PLOG
  gives the highest pressure listed. Duplicates are summed. Third-body reactions
  without falloff and Chebyshev fits are skipped.
* the effective activation energy `Ea_eff = −R d ln k / d(1/T)`.
* ΔH and ΔS from the same mechanism's NASA polynomials.

A reaction written endothermic is turned around with that mechanism's Kc. After
that, H-abstractions written in either direction, and additions written as
β-scissions, are in one data set. The same reaction in many mechanisms is one
sample (the median), so a rate copied into 80 models counts once.

A species whose H₂₉₈ is more than 15 kcal/mol from the median of the other
models' values for the same structure is a different species under the same
SMILES. Examples are excited OH* and CH*, solid carbon written `[C]`, and wrong
SMILES. Its reactions are dropped, because its thermo would turn them around
wrongly and its rate belongs to another reaction. This drops 1,232 reaction
records.

Each distinct reaction is solved for its class, transition-state ring size,
reaction centre and degeneracy. When two atom maps are equally short, the formed
bonds first join different molecules and then go to radical or π atoms. So a
reaction gets the same centre whichever order its species are written in, and
CH₂(S) + C₂H₄ → propene is an insertion, not an H shift inside ethylene. Rules
are fitted at three levels, each shrunk toward its parent:

| Level | Group                                                                                  |
| ----- | -------------------------------------------------------------------------------------- |
| 0     | class, ring size, number of radical or π centre atoms                                   |
| 1     | + element pairs of the bonds broken and formed, and which centre atoms are radical or π |
| 2     | + each centre atom with its neighbours                                                 |

A rate needs precedent at level 1 or deeper, with at least 3 reactions whose
residuals average 6 kcal/mol or less. Otherwise the channel is listed without a
rate. Channels that rebond atoms inside one of two reactants are not elementary
and get no rate. In the corpus, 1,856 such reactions are lumped steps or isomer
mismatches in `SMILES.txt` (sec-butyl + O₂ → n-butylperoxy). Some fitted values:
H-abstraction α = 0.27, E0 = 10.9 kcal/mol; radical recombination E0 = −0.6,
α = 0. H-shifts have their lowest intrinsic barrier at a 6-membered transition
state, and A falls as the ring grows.

### How well it works

5-fold cross-validation on 24,252 reactions, k at 1000 K:

| Held out                         | Coverage | Ea MAE (median), kcal/mol | log10 k MAE (median) |
| -------------------------------- | -------- | ------------------------- | -------------------- |
| by reaction                      | 89.2%    | 2.41 (1.17)               | 0.67 (0.34)          |
| by centre environment (template) | 87.0%    | 2.90 (1.84)               | 0.82 (0.51)          |
| baseline: class median Ea        | 100%     | 4.83 (3.18)               |                      |

For reactants with two or more channels in the corpus and a clear winner, the
fastest channel is ranked first in 77% of 2,181 unimolecular cases (ΔH alone
gives 37%) and in 77% of 5,023 bimolecular cases (ΔH alone gives 72%). A channel
without a rate counts against the rules.

The rules reproduce the rates that mechanism authors use, many of which are
themselves rate rules. They do not give the true rate, and they give no rate for
chemistry that no mechanism contains. Such channels are listed without a rate.

The corpus table `data/corpus_rates.json.gz` keeps, for each of the 24,252
reactions, the median log10 k at 1000 K, the number of mechanisms that contain
the reaction and the standard deviation of their log10 k. 10,903 reactions are
in 3 or more mechanisms. For 1,762 of them the standard deviation is above 0.5
(a factor of 3), and for 604 it is above 1 (a factor of 10). 7,930 reactions are
in only one mechanism. Part of the spread comes from how falloff is treated
here. A falloff reaction gives its high-pressure limit, and a PLOG reaction gives
its rate at its highest pressure.

## What makes and destroys a species (`pathways`)

`pathways` answers a different question from `predict`. You give a mechanism, a
fuel and the species you want more or less of. It runs an adiabatic perfectly
stirred reactor and reports four things.

1. **Scan.** Each target's mole fraction, the fuel left and the temperature over
   equivalence ratio, pressure and residence time, next to the HP equilibrium value. A target far
   above its equilibrium value is made by kinetics, so conditions can move it.
2. **Budget.** The reactions that make and destroy each target, as shares of its
   total production and destruction.
3. **Fate and bonds.** Where the fuel's atoms end up, and which reactions form
   and break each bond type. An atom's fate is decided in the step that bonds it
   to a partner. In ammonia combustion, NH + OH → HNO + H forms an N–O bond, which
   leads to NO. NH + NO → N₂O + H forms an N–N bond, which leads to N₂ or N₂O. The
   bonds broken and formed come from the reaction solver's atom map, and the rates
   come from Cantera. A bond here is a connection between two atoms, so a change
   of bond order alone is not counted.
4. **Sensitivity.** Each target's change when one rate constant is doubled, and
   when one species' enthalpy of formation is raised by 1 kcal/mol. The change of
   reactor temperature is shown too. A large temperature change means the target
   moved because the heat release changed.

```
$ python -m rxnsolve pathways chem_LMR-R.yaml --target NO N2O --fuel NH3 \
      --phi 0.6 0.8 1.0 1.2 --pressure 1 10 --at 0.8:1 --top 3
1. Scan (ppm; eq = HP equilibrium at the same inlet)
 P atm   phi    T K     NO ppm    N2O ppm   NH3 left |      eq NO     eq N2O
     1  0.60   1793     7544.9     1055.0        219 |     2449.0        0.1
     1  0.80   2039    11058.9      221.2        126 |     3399.9        0.2
...
  fuel N ends in  N2 93.3%,  NO 6.3%,  N2O 0.3%,  NH3 0.1%
  N-N bonds formed 0.0492, broken 0.000316 kmol/m3/s
    formed  42.5%  NH + NO <=> H + N2O
    formed  17.8%  N + NO <=> N2 + O
  N-O bonds formed 0.0582, broken 0.0515 kmol/m3/s
    formed  31.7%  NH + OH <=> H + HNO
    formed  17.8%  NH2 + O <=> H + HNO
    formed  10.2%  NH + O2 <=> HNO + O
...
  NO when one rate is multiplied by 2
    x1.27  (N2O x0.94)  T   -8 K  NH + OH <=> H + HNO
    x0.79  (N2O x1.29)  T   +4 K  NH + NO <=> H + N2O
```

This is the CRECK mechanism of Stagni et al. (2025) with an inlet at 600 K and a
residence time of 10 ms. At φ 0.8 and 1 atm, 93% of the fuel nitrogen already
ends in N₂. At φ 1.2 it is 98%, because NH + NH₂ and N + NH₂ form N–N bonds
without NO. At φ 0.8, NO falls by about half from 1 to 10 atm. N₂O is made almost
only by NH + NO and is destroyed mainly by N₂O (+M) → N₂ + O, which is slow in
cooler lean gas. So N₂O is 1,055 ppm at φ 0.6 and 221 ppm at φ 0.8. Raising one
species' H₂₉₈ by 1 kcal/mol moves NO by at most 8%, mostly through the heat
release. In this mechanism the rates, not the thermochemistry, decide NO and N₂O.

Residence time changes the result too. With `--tau 0.001 0.01 0.1` the reactor
blows out at 0.5 ms and 1 atm. At φ 1.2 and 1 atm, NO falls from 2,016 ppm at
1 ms to 1,068 ppm at 10 ms and 856 ppm at 100 ms. N₂O falls from 310 to 39 to
5.7 ppm, and the NH₃ left falls from 12,323 to 3,473 to 653 ppm. At 50 ms, 99.0%
of the fuel nitrogen ends in N₂ against 93.0% at 1 ms, and N + NO → N₂ + O
destroys half of the NO. At φ 0.8 and 1 atm, NO goes through a maximum of about
11,700 ppm near 2 ms, while N₂O falls from 1,455 ppm at 1 ms to 27 ppm at 100 ms.
`--at` and `--sens-at` take `PHI:P` or `PHI:P:TAU` with TAU in seconds.

The bond types default to the bonds between heavy atoms inside the targets, plus
the bond between two atoms of each element that the fuel carries into the
targets. For NO and N₂O from NH₃ that is N–O and N–N (`--bonds` changes them).
Structures come from a `NAME SMILES` file (`--smiles`), otherwise from the name
table. A species without a structure drops only its reactions from the bond
accounting. A CHEMKIN mechanism is converted with Cantera's ck2yaml; pass
`--thermo` when its thermo data are in a separate file.

### Rich-then-lean staging (`--lean`)

`--lean PHI` adds a second stage. The first reactor burns the fuel rich at each
`--phi`. Oxidizer at `--air-t` (default the inlet temperature) is then mixed into
its outlet until the whole mixture has the lean equivalence ratio, and the mixture
burns out in a second adiabatic stirred reactor for `--lean-tau`. The scan shows
each target as it leaves the rich stage and as it leaves the lean stage. The
breakdown gives the budgets, the fuel's fate and the bond fluxes of each stage.
The sensitivities are those of the lean stage's outlet, with the temperature
change of both stages.

```
$ python -m rxnsolve pathways chem_LMR-R.yaml --target NO N2O --fuel NH3 \
      --phi 1.0 1.1 1.2 1.3 1.4 --lean 0.5 --tau 0.01 0.05 --at 1.2:1:0.05:0.5
1. Scan (ppm; rich = leaving the rich stage, out = leaving the lean stage; eq = HP equilibrium of the whole mixture)
 P atm tau1 ms  phi1  phi2   T1 K   T2 K    NO rich     NO out   N2O rich    N2O out   NH3 rich    NH3 out |      eq NO     eq N2O
     1      10  1.00  0.50   2219   1660     5894.5     3436.4       62.7       11.4        260          1 |     1634.3        0.1
     1      10  1.10  0.50   2207   1662     2151.8     1623.7       46.3       11.4       1199          2 |     1634.3        0.1
     1      10  1.20  0.50   2151   1659     1068.4     1762.5       39.2       18.6       3473          4 |     1634.3        0.1
     1      10  1.30  0.50   2090   1657      645.8     2373.0       35.0       35.0       7225          7 |     1634.3        0.1
     1      10  1.40  0.50   2033   1654      431.6     3152.5       32.9       66.9      13362         11 |     1634.3        0.1
     1      50  1.00  0.50   2232   1661     5592.4     3234.0       13.2        2.9         57          0 |     1634.3        0.1
     1      50  1.10  0.50   2216   1663     2048.5     1230.8       10.3        2.8        269          0 |     1634.3        0.1
     1      50  1.20  0.50   2160   1661      865.1      978.2       10.4        4.6       1223          1 |     1634.3        0.1
     1      50  1.30  0.50   2098   1658      463.6     1425.8        9.8       10.2       3246          3 |     1634.3        0.1
     1      50  1.40  0.50   2040   1656      272.8     2139.8        8.9       23.2       6740          5 |     1634.3        0.1
```

One lean stirred reactor at the same overall φ of 0.5 and 10 ms gives 4,346 ppm
NO and 2,501 ppm N₂O at 1 atm. With a rich stage of 10 ms and a lean stage of
10 ms, the best rich φ is 1.1, with 1,624 ppm NO and 11.4 ppm N₂O. With a rich
stage of 50 ms, the best rich φ is 1.2, with 978 ppm NO and 4.6 ppm N₂O.

The rich equivalence ratio has an optimum. A richer first stage makes less NO, but
more ammonia leaves it, and the lean stage turns most of that ammonia into NO. At
φ 1.4 and 10 ms the rich stage makes 432 ppm NO and leaves 13,362 ppm NH₃, and
3,153 ppm NO leaves the lean stage. A longer rich stage leaves less ammonia, so the
optimum moves to a richer φ. At 10 atm with a 50 ms rich stage the best rich φ is
1.1, with 525 ppm NO. In the breakdown at φ 1.2 and 50 ms, 99.0% of the fuel
nitrogen is N₂ after the rich stage. The 0.5% that leaves as NH₃ gives most of the
NO that the lean stage adds. The lean stage's residence time matters less. From
2 to 50 ms, NO falls from 1,026 to 912 ppm. When one rate is doubled, the outlet
NO changes by 13% at most (NH + NO → N₂O + H), so the staging conditions decide NO
more than any one reaction does.

### Where each fuel atom goes (atom histories)

The fate in item 3 is a mass balance. It says how much fuel nitrogen leaves as NO,
but not which atoms of the N₂ were once in NO. The breakdown also follows single
fuel atoms. An atom's state is the species it is in, its position in that species,
the element it first bonded to other than hydrogen, and whether it has ever been
bonded to oxygen. In the stirred reactor an atom leaves its species by outflow
(rate 1/τ) or by a reaction that consumes the species (net rate divided by the
species concentration). The reaction's atom map gives the atom's next species and
position. These steps form an absorbing Markov chain, and the chain gives the share
of fuel atoms in each history and the step where each atom first bonds to N, O or
C. With `--lean`, the atoms that leave the rich stage start the lean stage's chain.

```
  FUEL N ATOMS through both stages: 43.5% are bonded to O at some point; 0.81% leave as NO or NO2 (1.9% of the oxidized), 99.2% as N2 (43.1% of that N2 had been bonded to O)
    first bonded to N 56.5%,  first bonded to O 43.5%
    first bond made in the rich, to N 56.4%,  rich, to O 43.3%,  lean, to O 0.3%
    where a N atom first bonds to an atom other than H (share of fuel N; where those atoms end)
      rich     21.7%  to N  N + NO <=> N2 + O                  then NO 0.0%, N2 100.0%
      rich     18.9%  to O  NH + OH <=> H + HNO                then NO 1.3%, N2 98.7%
      rich     15.8%  to O  N + OH <=> H + NO                  then NO 1.3%, N2 98.7%
      rich     11.4%  to N  NH + NO <=> H + N2O                then NO 0.0%, N2 100.0%
```

This is the Stagni mechanism with a rich stage at φ 1.15 and 50 ms, then air to
φ 0.5 and a lean stage of 10 ms, at 1 atm. The NO yield is the product of two
shares. The first is the share of fuel nitrogen that is ever bonded to oxygen
(43.5%). The second is the share of that nitrogen which leaves as NO or NO₂ (1.9%).
So most of the N₂ that leaves the reactor went through NO or HNO first. The chain
agrees with the mass balance of item 3 to within 0.2% of the fuel nitrogen (a
test checks this). A step whose reaction has no atom map, because a species has
no structure, moves the atom by its element count and keeps its history. The
report gives the number of such steps per atom.

`atom_histories` also splits the fate of the oxidized atoms by step. Its
`"oxidations"` give the step where each atom first bonds to oxygen, with the share
of fuel atoms and where those atoms end. They sum to the share ever bonded to O.
Its `"pair_bonds"` give the step that made the N–N bond an atom still has when it
leaves, split by whether the atom had been bonded to oxygen. With
`"paired_since_inlet"` they sum to the share that leaves bonded to another N atom.
`added={stage: {species: atoms per entering atom}}` adds atoms that enter at a
stage, for example the N₂ of the secondary air. A chain of the fuel nitrogen plus a
chain of the N₂ of the air gives the NO of the nitrogen mass balance. Terms of one
rate expression (duplicate reactions, and the same reaction written in reverse)
are added into one step before the atom moves (`merge_duplicates=True`). When a
term with a negative A is followed as its own reaction, it runs backwards, and the
chain moves atoms through a step that the net rate does not have.

### The staged reactor across 32 ammonia mechanisms

`benchmarks/ammonia_staging/` runs the staged reactor (600 K inlet, rich φ 1.0 to
1.4 for 50 ms, air to φ 0.5, 10 ms) and the atom histories with 32 published
ammonia mechanisms, one per research group. For 29 of them the best rich φ is
1.10 to 1.20 at 1 atm and 1.10 at 20 atm. At the best φ their outlet NO spans 725
to 1,163 ppm at 1 atm and 226 to 444 ppm at 20 atm. The atom histories show where
that spread comes from. All 29 oxidize 40 to 46% of the fuel nitrogen at 1 atm,
but 1.3 to 2.3% of the oxidized nitrogen survives as NO. The standard deviation of
the logarithm of the surviving share is 3.1 times that of the oxidized share at
1 atm and 10.8 times at 20 atm. The mechanisms differ in how much NO they destroy,
not in how much they make. NH, N and NH₂ both oxidize the nitrogen and reduce it
again. The surviving share falls as the rate constant of NH + NO → N₂O + H rises
(Spearman ρ −0.60 at 1 atm). In these mechanisms the nitrogen of the air adds at
most 0.04% of the NOx. Three mechanisms fall outside the band, and the study's
README gives the reaction that puts each one there.

## Ways to raise or lower a species (`levers`)

`levers` answers the question "what can I change to get more or less of this
species?". You give a mechanism, a fuel and one or more targets, each with a
direction (`NO:down`, `H2:up`; the default is down). It changes one thing at a
time, solves the stirred reactor (or the rich-then-lean pair with `--lean`) again
from the base state, and ranks the changes by how far they move the first target
in its direction. Each row also gives the change of every other target and of the
temperature, and says when another target gets more than 10% worse.

Three kinds of change are tried.

1. Operating settings. Equivalence ratio ±0.05, pressure ×1.5 and ÷1.5, inlet
   temperature ±50 K and residence time ×1.5 and ÷1.5. With `--lean` also the lean
   equivalence ratio, the lean residence time and the temperature of the added
   oxidizer (±100 K).
2. Additions to the inlet. 1% of a co-fuel or additive (H₂, CO, CH₄, C₂H₂, CH₃OH,
   H₂O₂, NH₃, NO and others) or 5% of a diluent (N₂, H₂O, CO₂, Ar, He), from the
   species that the mechanism has. `--additives` gives your own list, and
   `--amount` and `--dilute` the mole fractions.
3. Chemistry. For the reactions that carry most of the targets' production and
   destruction (`--max-rates`, default 40), each rate is doubled, which gives the
   local sensitivity. The most sensitive ones are then made 10 times faster (what a
   catalyst for that step would do) and removed. Last, intermediate species are
   removed one at a time with all their reactions. These are changes to the
   mechanism, not to a reactor. They show which steps an additive or a catalyst
   would have to speed up or block.

For the best changes the report says why. The feed and the contribution of every
reaction in every stage add up to the outlet mole fraction of the target. The
change of the outlet is split into what the feed carries in, dilution (mixing
alone, such as more added air diluting the rich-stage gas) and the change in the
chemistry of each stage. The chemistry change is grouped by the species that the
target is exchanged with (NO ⇄ N₂ + O, NO ⇄ HNO, ...), so a fast cycle such as
NO + O → NO₂, NO₂ + H → NO + OH shows only its net effect. Last, a recipe applies
the best operating change or addition that keeps every other target within 10%,
ranks the changes again from there, and repeats (`--steps`, default 3).

```
$ python -m rxnsolve levers chem_LMR-R.yaml --target NO:down N2O:down NH3:down --fuel NH3 \
      --phi 1.15 --tau 0.05 --lean 0.5 --lean-tau 0.01
```

With the Stagni 2025 mechanism (34 species, 256 reactions) this takes about 4 s.
The base case gives 958 ppm NO, 3.34 ppm N₂O and 0.74 ppm NH₃ at 2190 K in the
rich stage and 1662 K in the lean stage.

* Of the 14 operating changes, three make all three targets lower. Pressure ×1.5
  lowers NO by 12%, N₂O by 5% and NH₃ by 9%. A rich residence time ×1.5 lowers them
  by 9%, 28% and 35%, and a lean residence time ×1.5 by 1%, 11% and 18%. A leaner
  lean stage (φ 0.45) lowers NO by 10% but raises N₂O by 53%.
* No addition lowers all three. 5% Ar, N₂ or He lowers NO by 3 to 7% and raises N₂O
  and NH₃ by 41 to 100%, and 5% H₂O raises all three.
* In the chemistry, NH₂ + NO → NNH + OH made 10 times faster lowers NO by 33%, N₂O
  by 46% and NH₃ by 48%, and N + OH → H + NO removed lowers them by 37%, 32% and
  11%. N + NO → N₂ + O and NH + NO → H + N₂O made 10 times faster each lower NO by
  47%, but the first raises NH₃ by 21% and the second raises N₂O by 109%.
* The leaner lean stage lowers NO by 92 ppm. Of this, 56.5 ppm comes from dilution
  and 35.4 ppm from the NO ⇄ NO₂ chemistry of the lean stage. The rich stage does not
  change.
* The recipe raises the pressure three times, to 3.4 atm. NO falls from 958 to
  654 ppm, N₂O from 3.34 to 2.62 ppm and NH₃ from 0.74 to 0.73 ppm.

The tool does not depend on ammonia. With GRI-Mech 3.0, CH₄ and air at φ 2,
100 ms and a 700 K inlet, `--target H2:up CO2:down` gives 13.97% H₂ and 2.56% CO₂
in about 3 s. A 750 K inlet raises H₂ by 4% and lowers CO₂ by 5%, and 1% C₂H₂ in
the inlet raises H₂ by 6% and lowers CO₂ by 5%. In the chemistry, removing
H₂ + O ⇄ H + OH raises H₂ by 6%. The recipe (1% C₂H₂, a 750 K inlet, 1% more
C₂H₂) gives 16.12% H₂ and 2.21% CO₂.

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

# from reactants alone: candidate channels, bonds broken/formed, corpus or rule rate at 1000 K
python -m rxnsolve predict CCC "[OH]"
python -m rxnsolve predict --break 2 "CCC(C)O[O]" --all   # concerted steps; list unrated channels too

# rebuild the barrier rules (about 17 minutes with 8 workers)
python -m rxnsolve fit-barriers --models ../RMG-models

# what makes and destroys NO and N2O in an NH3/air stirred reactor (needs Cantera)
python -m rxnsolve pathways chem.yaml --target NO N2O --fuel NH3 --phi 0.6 0.8 1.0 1.2 --pressure 1 10
python -m rxnsolve pathways chem.inp --thermo therm.dat --target CO --fuel CH4 --at 0.9:1 --json out.json
python -m rxnsolve pathways chem.yaml --target NO N2O --fuel NH3 --phi 0.8 1.2 --tau 0.001 0.01 0.1 --at 1.2:1:0.05
python -m rxnsolve pathways chem.yaml --target NO N2O --fuel NH3 --phi 1.0 1.1 1.2 1.3 1.4 --lean 0.5 --tau 0.01 0.05

# ways to lower NO, N2O and NH3 from a rich-then-lean NH3 burner, or to raise H2 from rich CH4 (needs Cantera)
python -m rxnsolve levers chem.yaml --target NO:down N2O:down NH3:down --fuel NH3 --phi 1.15 --tau 0.05 --lean 0.5
python -m rxnsolve levers gri30.yaml --target H2:up CO2:down --fuel CH4 --phi 2 --tau 0.1 --t-in 700 --json out.json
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
* `predict` gives rates at 1000 K only, where the rules were fitted. Low-temperature
  branching (1-butoxy isomerization against β-scission near 300 K, for example) can
  be different.
* `predict` covers neutral chemistry: homolytic edits with at most 1 bond formed
  (`--form 2` allows more), plus the insertion and π-addition of singlet carbenes
  and nitrenes. Other closed-shell, ionic or surface chemistry is not generated.
* Nitrogen chemistry is thin. All 206 `RMG-models/Ammonia` folders have an empty
  `SMILES.txt`, so their reactions are not in the fit. N–H abstraction rests on 9
  reactions from 5 other mechanisms. NH₃ + OH itself gets its corpus rate, but the
  rule for that family puts NH₃ + OH 0.9 decades low (log10 k 11.41 against
  12.29), because NH₃ is less exothermic than the amines and hydrazine in its
  group. Expect that size of error for nitrogen reactions not in the corpus.
* About 11 to 13% of held-out corpus reactions get no rate, because their reaction centre
  has no consistent precedent. Channels with 3 or more fragments are never rated.
* `pathways` needs Cantera. It models one adiabatic perfectly stirred reactor, or
  two with `--lean`, so a flame or an engine can give different numbers. With
  `--lean` the oxidizer mixes into the rich outlet at once and completely, and no
  heat is lost between the stages. Budget and bond-flux shares are gross. A fast
  cycle such as NO + O → NO₂ followed by NO₂ + H → NO + OH appears on both sides
  of the NO budget. Its
  sensitivity runs one reactor per perturbed reaction; in a large mechanism only
  the 400 most active reactions are perturbed (`--max-sens`).
* `levers` uses the reactors of `pathways` and has their limits. It tries one step
  size for each setting, one setting at a time, so it gives local effects. Two
  changes together can act differently from the two apart, and the recipe takes the
  best single step each time, so it can miss a better combination. A rate made 10
  times faster or removed is a change to the mechanism. Nothing says that an
  additive or a catalyst can make that change.
* Atom histories follow an atom only through reactions that the reaction solver
  can map. A species without a structure breaks the map of each of its reactions.
  The atom then moves by element count, and its first bond is not recorded in that
  step. Across the 32 ammonia mechanisms this happens at most 0.23 times per fuel
  nitrogen atom (Ou 2025) and for most of them never.
* Output prefixes `doublet`/`quartet` (e.g. `doublet[CH]`) are understood by
  rxnsolve. RMG's importer may only read `singlet`/`triplet`.
