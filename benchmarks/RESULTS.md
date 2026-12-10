# Benchmark results (2026-11-18)

Answer key: the `SMILES.txt` written by the RMG importer for each model in
`RMG-models`. The model under test is excluded from the thermo library.
*names* = species names used as soft hints. *blind* = names not used as structure
hints; only the formula, thermochemistry and reactions are used (spin labels such
as `(S)` are still read; scoring compares connectivity, so they don't change the
counts). No species are given as known.

| Mechanism | Species | Mode | Correct | Wrong | Left open | Precision | Truth in top 3 | Time |
|---|---|---|---|---|---|---|---|---|
| GRI-Mech 3.0 (+RMG extras) | 59 | names | 59 | 0 | 0 | 100% | 59 | 30 s |
| GRI-Mech 3.0 (+RMG extras) | 59 | blind | 59 | 0 | 0 | 100% | 59 | 30 s |
| USC Mech II | 110 | names | 106 | 2 | 2 | 98.1% | 110 | 49 s |
| USC Mech II | 110 | blind | 105 | 3 | 2 | 97.2% | 110 | 67 s |
| AramcoMech 1.3 (C4) | 251 | names | 245 | 4 | 2 | 98.4% | 249 | 59 s |
| AramcoMech 1.3 (C4) | 251 | blind | 245 | 4 | 2 | 98.4% | 248 | 64 s |

Precision = correct / (correct + wrong). Times are wall-clock with six runs in
parallel on one laptop; each run includes about 20 s to fit the thermo models
without the mechanism under test. Numbers include the fix for Fortran blank-sign
exponents in thermo cards (`0.869E 01`), which had hidden the thermo of 3 USC
species and 1 Aramco species.

## How much depends on thermo copied between models

Most mechanisms copy thermo from shared sources (Burcat, GRI, earlier models).
For most benchmark species, the same NASA polynomial already sits in another
RMG-models folder under a known structure:

| Mechanism | Thermo match in another model, right structure | Match, wrong structure | No match |
|---|---|---|---|
| GRI-Mech 3.0 | 83% | 0% | 17% |
| USC Mech II | 97% | 3% | 0% |
| AramcoMech 1.3 | 94% | 6% | 0% |

The ablation below switches the thermo-library lookup off (no record votes, no
library H298). Group additivity for H298, S298 and Cp stays on, fitted without
the model under test. This is the situation for a species whose thermo exists in
no other model.

| Mechanism | Mode | With lookup: correct / wrong / open | Without lookup, H298 only | Without lookup, + entropy and Cp |
|---|---|---|---|---|
| GRI-Mech 3.0 | blind | 59 / 0 / 0 | 58 / 0 / 1 | 59 / 0 / 0 |
| USC Mech II | names | 106 / 2 / 2 | 96 / 8 / 6 | 98 / 6 / 6 |
| USC Mech II | blind | 105 / 3 / 2 | 89 / 8 / 13 | 88 / 5 / 17 |
| AramcoMech 1.3 | names | 245 / 4 / 2 | 227 / 14 / 10 | 236 / 8 / 7 |
| AramcoMech 1.3 | blind | 245 / 4 / 2 | 206 / 8 / 37 | 224 / 12 / 15 |

The lookup adds about 10 to 20 species per mechanism. Without it, blind
identification gets 80 to 89% correct with 95% precision, and most of the
remaining loss is "left open", not wrong answers. Group additivity is learned
from other models' species, so it carries general thermochemistry from them,
but it never matches a species' own polynomial.

With no thermochemistry at all (`--no-thermo`, no library and no group
additivity):

| Mechanism | Mode | With thermochemistry | Without thermochemistry |
|---|---|---|---|
| USC Mech II | names | 106 / 2 / 2 | 92 / 8 / 10 |
| USC Mech II | blind | 105 / 3 / 2 | 64 / 28 / 18 |
| AramcoMech 1.3 | blind | 245 / 4 / 2 | 154 / 11 / 86 |

In round 1 no reaction has all its other species known, so thermochemistry and
names decide the first species and the reactions build on them. Without
thermochemistry, blind USC gives 9 times as many wrong answers.

### Entropy and heat capacity

Each candidate's S298 and Cp (300 to 1500 K) are predicted by group additivity
plus R ln(2S+1) for spin and compared with the species' own thermo card.
Held-out errors: S298 median 1.1 cal/mol/K (mean 2.1), Cp median 0.4 to 0.65.
On thermo evidence alone, ranking the truth among every isomer of its formula:

| Model | H298 only, truth first | H + S + Cp, truth first | Ring species first |
|---|---|---|---|
| USC Mech II | 40% | 64% | 1 to 9 of 19 |
| AramcoMech 1.3 | 42% | 56% | 2 to 7 of 14 |
| GRI-Mech 3.0 | 68% | 81% | none |

The first version over-trusted two cases: groups seen in very few structures
(vinylidene, whose rarest group appears once) and the 1 to 2 cal/mol/K
differences between positional isomers. Sigma now widens up to 3x for groups
seen in fewer than 10 structures, deviations within one sigma count as no
evidence, and a card whose H298 fits no candidate has its S and Cp down-weighted
too (this fixed three GRI species with a bad card, CH3OOH at -54.9 kcal/mol).

### Kinetics

Competing H-abstraction channels from one parent were tested on 5,001 pairs in
7 identified mechanisms: the larger A goes with more equivalent hydrogens in
90% of pairs, and the lower Ea with the weaker C-H in 90%. Used as evidence, it
changed no result on GRI, USC or Aramco: the species still wrong or open there
are not products of competing channels (4 of 21 in USC, 2 of 45 in Aramco), and
their siblings were already identified. It decides only one species (C3H4-A,
correctly). Its value on large low-temperature mechanisms is not measured yet.

## How the evidence adds up (USC Mech II, names mode)

| Version | Correct | Wrong |
|---|---|---|
| reactions + names + plausibility only | 86 | 17 |
| + thermo library and group additivity | 104 | 3 |
| + library votes per formula, lumped-reaction weighting, ylide prior, ring names | 105 | 2 |
| + thermo parser reads blank-sign exponents | 106 | 2 |

Blind USC went from 59 to 104 correct once thermochemistry was added: rings and
aromatics (benzene, phenol, cyclopentadiene, oxiranes) need it as an anchor.

## What is still wrong or open, and why

* **Positional isomers that no evidence separates.** USC `OC6H4CH3`/`HOC6H4CH3`
  (o- vs p-cresol) and Aramco `C4H8OH-2O2` have the same reactions and nearly
  equal thermo. The open ones are left open, with the truth ranked 1–2.
* **`H2C4O`** (`C=C=C=C=O` vs `C#COC#C`): 3 witness reactions, close thermo.
  It is picked wrongly in USC and Aramco. In Aramco it used to be left open,
  until the larger thermo library from the parser fixes tipped it. The truth is
  ranked 1st–2nd.
* **`CH3CHOCH2` in blind mode.** Methyloxirane and methyl vinyl ether are only
  ~3 kcal/mol apart, and the 3-ring prior tips the choice to the ether. With
  names (`CH3CHOCH2` reads as a ring) it is correct.
* **`aC3H4` in blind mode.** Vinylcarbene beats allene because USC's
  `C2H2 + CH3 = aC3H4 + H`-type steps are chemically activated (multi-well)
  reactions. Counting σ edits favours the carbene (2 edits vs 4).
* **Possible answer-key issues.** In AramcoMech, `C4H5-2` is CH₂=C=C•–CH₃ in
  some mechanisms but is mapped to `C=[C]C=C` in the RMG-models key. `CC4H8O`
  (2- vs 3-methyloxetane) needs a closer look.

## Other models run through the web app

| Model | Species | Agree with SMILES.txt | Differ | Time |
|---|---|---|---|---|
| 2-BTP (Br/F flame-inhibitor chemistry), names, own thermo excluded | 188 | 183 | 4 (H2C4O, C6H3, the cresol/methylphenoxy pair) | 65 s |

For the methylphenoxy and cresol species, 2-BTP's key says *meta* while USC
Mech II's key says *ortho*. The RMG importer's own answers for these
positional isomers are not consistent between models.

## Whole-network inference (tried and removed)

The rounds use a reaction only when all its other species are resolved, so two
open species that react with each other never inform each other. A
whole-network phase was tried after the rounds: loopy belief propagation over
the reactions between open species. It was removed because it identified no
species. With its final safeguards, it identified nothing on GRI (names,
blind), USC and Aramco (names, blind, both without lookup), Narayanaswamy or
Chernov, and it took 68 s on Narayanaswamy and 174 s on Chernov.

The species that stay open are open because no evidence separates them
(positional isomers) or because the true structure is never generated (large
aromatics). Reactions between open species do not change that. The rounds
already accept a structure at 0.5 when it leads the runner-up by 0.3, so what
is left open has smaller margins than that.

Each version that identified more species was mostly wrong (all benchmark runs
together):

| Version | Species it identified | Wrong |
|---|---|---|
| Guesses fed back to each species | 27 | 13 |
| Belief propagation, one factor per reaction, relaxed thresholds, revisions | 8 | 6 |
| One factor per set of open species, relaxed thresholds, revisions | 8 | 6 |
| Strict 0.9 threshold, no revisions | 1 | 1 |
| Decide only when the probabilities settle | 0 | 0 |

* Feeding guesses back let two weak species confirm each other (USC blind: 2 of
  2 wrong).
* Separate factors for the 7 reactions shared by the cresol / methylphenoxy
  pair formed short loops and gave probability 1.00 for the meta isomers. One
  factor for the pair gives 0.74.
* At the relaxed thresholds, 0.74 was still enough to identify the pair, and
  the meta preference comes from another model's answer key. Two large
  aromatics in Chernov were identified with their true structure absent from
  the candidate list.
* Revising species from the rounds changed 2-butene to 1-butene (USC) and
  i-C4H3 to n-C4H3 (Chernov). Both were wrong, because partners were wrong.
* The last Chernov decision (A3-, 0.945) came from a pass whose probabilities
  still changed by 0.2 after 8 sweeps. A check that identifies nothing until
  the probabilities settle removed it.

## Large species

Names mode, current code:

| Model | Large species | Correct | Wrong | Open | All species: correct / wrong / open | Work | Time |
|---|---|---|---|---|---|---|---|
| Chernov | 23 | 1 | 7 | 15 | 73 / 11 / 17 | 502 M | 883 s |
| Narayanaswamy | 29 | 11 | 1 | 17 | 122 / 16 / 20 | 600 M | 1079 s |

### Reproducibility

Each model was run twice with different Python hash seeds
(`PYTHONHASHSEED=11` and `977`), four runs in parallel. In both models, the
two runs gave the same verdict and probability for every species and the same
work count, to the unit. GRI, USC and Aramco gave the same result in the same
way.

With the old 15 s wall-clock limit per species, 8 of the 158 Narayanaswamy
species got a different verdict in two runs: under different machine load, a
species was scored on a different number of reactions before its time ran
out. The limits now count work (see the README), so they stop at the same
point on any machine and under any load.

Against the old runs, which shared the laptop with 4 to 5 other runs, the
work budget gives each species more search than 15 s did then. The work
weights were measured with 3 runs in parallel.

* Narayanaswamy, 9 species changed, none for the worse: 6 wrong and 2 open
  species are now correct (naphthyl radicals, ethynyl- and vinylnaphthalenes,
  methylbenzyl, tolualdehyde), and phenanthrene (`A3`), wrong before, is open.
* Chernov, 1 species changed: ethynylphenanthrene (`A3C2H`), open before, is
  now wrong at 0.998. Its true structure is not among the candidates, and
  with more reactions scored, a wrong candidate leads clearly.

Large aromatics are the weak spot: there are no complete isomer lists above 9
heavy atoms, and thermo and reactions separate their isomers poorly. A faster
setting (one bond deletion per side above 14 heavy atoms, 20 candidates instead
of 50) added 5 wrong large species on Chernov and was not adopted.

## Audit of existing identifications

`python -m rxnsolve audit` re-scores every given structure against
alternatives while the rest of the mechanism stays fixed.

| Model | Species checked | Flagged | Time |
|---|---|---|---|
| GRI-Mech 3.0 | 59 | 0 | <1 s |
| USC Mech II | 110 | 2: `C4H7` (+3.1, borderline), `C6H3` (+11.1) | 72 s |
| PCI2017/111-Jin | 109 | 1: `pC3H4` given `[CH]C=C`, evidence prefers propyne `C#CC` (+20.0) | 66 s |

The Jin flag is the misidentification listed below. The USC flags are the
isomer pairs that identification also disputes: worth a look, not proof.

## Answer-key problems found along the way

Building the thermo library exposed suspect entries in `RMG-models`:

* `PCI2017/111-Jin`: `pC3H4` (propyne) is recorded as `[CH]C=C` (vinylcarbene)
  and carries propyne's thermo.
* `PCI2013/411-Darcy`: `CC3H4` (cyclopropene) is recorded as `[CH]C=C`.
* `PCI2015/0325-Nawdiyal`: `A2R5` carries the acenaphthylene polynomial that two
  other models give to acenaphthylene, but is recorded as 1-ethynylnaphthalene;
  `A2R5-` is recorded as an ethynylnaphthyl radical.
* `IC4H8O` in 16 models (Nawdiyal, Malewicki, Darcy, Somers, Wang, n-Heptane and
  others) is recorded as the diradical `[CH2]C(C)C[O]` with H298 = -31.5
  kcal/mol. A diradical of that formula should be near +34 kcal/mol (isobutanol
  -67.8 plus an O-H and a C-H bond energy, minus two H atoms). The value fits
  2,2-dimethyloxirane, which two models (Malewicki 2013, Cai 2014) record for the
  same polynomial. AramcoMech 1.3 forms it by `IC4H8 + HO2 = IC4H8O + OH` and by
  `IC4H8O2H-T = IC4H8O + OH`, the usual QOOH route to a cyclic ether. The AramcoMech 1.3
  answer key has the diradical too, so a correct epoxide would count as wrong.

98 structures in the library have thermo values spread by more than
15 kcal/mol across models, which is worth an audit pass
(`python -m rxnsolve audit`).

Reproduce:

```bash
python benchmarks/benchmark.py GRI-mech-3.0   --mode blind
python benchmarks/benchmark.py USC_Mech_ii    --mode names
python benchmarks/benchmark.py AramcoMech_1.3 --mode blind
```
