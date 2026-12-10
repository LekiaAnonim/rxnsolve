# Changelog

## Unreleased

### Added
- `pathways` command (`pathways.py`, needs Cantera). For a mechanism, a fuel and
  target species it runs an adiabatic perfectly stirred reactor and reports the
  targets over equivalence ratio, pressure and residence time next to HP
  equilibrium, the
  reactions that make and destroy each target, where the fuel's atoms end up,
  which reactions form and break each bond type (Cantera rates times the bonds
  broken and formed in each reaction's atom map), and each target's sensitivity
  to every rate and to each species' H298, with the temperature change. CHEMKIN
  input is converted with ck2yaml. Detail and sensitivity cases are PHI:P or
  PHI:P:TAU. Results can be written as JSON. With `--lean`, a rich stirred
  reactor is followed by oxidizer added up to an overall lean equivalence ratio
  and a lean stirred reactor (`--lean-tau`, `--air-t`). Each stage gets its own
  budgets, fuel fate and bond fluxes, and the sensitivities are of the lean
  outlet with the temperature change of both stages.
- Atom histories in `pathways`. Each fuel atom is followed through the atom map
  of every reaction as an absorbing Markov chain over (species, position, first
  heavy-atom bond, ever bonded to O). The report gives the share of fuel atoms
  ever bonded to O, the share of those that leave as NO or NO2, the share of N2
  that was once bonded to O, and the steps where atoms first bond to N, O or C,
  per stage with `--lean`. `solve_reactions(gas, structures, elements)` solves
  each reaction once and skips those whose reactants lack the given elements.
  `atom_histories(..., graph=True)` also returns the chain collected by species
  and by "ever bonded to O": the expected visits of each node, the expected
  steps along each edge with the reactions that carry them, and the exits.
- `benchmarks/ammonia_staging/`. The staged reactor and the atom histories for
  32 published ammonia mechanisms, two figures and the scripts that rebuild
  them. For 29 mechanisms the best rich equivalence ratio is 1.10 to 1.20, and
  the spread of outlet NO comes from the share of oxidized nitrogen that
  survives, not from the share that is oxidized.
- Markov chain figure and draft manuscript in `benchmarks/ammonia_staging/`.
  `chain_graph.py` writes the chain of one mechanism (Stagni 2025, 1 atm,
  rich phi 1.15) and `fig_markov_chain.py` draws it. `manuscript_numbers.py`
  writes every number the text quotes and the two tables. `manuscript/` holds
  the LaTeX draft (elsarticle) and its references. `atoms_batch.py` also
  records the NOx share from the nitrogen mass balance, which includes the
  nitrogen of the air.
- `atom_histories` splits the fate of the oxidized atoms by step.
  `"oxidations"` give the step where each atom first bonds to O, with the share
  of fuel atoms and where they end; they sum to the share ever bonded to O.
  `"pair_bonds"` give the step that made the N-N bond an atom keeps until it
  leaves, split by whether the atom had been bonded to O; with
  `"paired_since_inlet"` they sum to the share that leaves bonded to N. The
  N-N bonds are followed with a second absorption over the N-N-bonded states,
  coupled across the stages the same way as the outcomes.
- `atom_histories(..., added={stage: {species: atoms per entering atom}})` adds
  atoms that enter at a stage, for example the N2 of the secondary air. The
  chain of the fuel nitrogen plus the chain of the N2 of the air gives the NO of
  the nitrogen mass balance: 3.8e-7 relative at most over 32 ammonia mechanisms
  at 1 and 20 atm.
- Ammonia study: `fig_chain_closure.py` (chain NO over the reactor's NO, with
  and without the merge below), `fig_formation_destruction.py` (for all 32
  mechanisms, which radical oxidizes the fuel N and which reduces it again, at
  1 or 20 atm), `naming.py` (mechanism labels, step names, the radical of a
  step), and the matching manuscript sections, including an appendix at 20 atm.
  `atoms_batch.py` writes the air chain, the fuel chain with each rate term
  followed as its own reaction, and the number of N steps with a negative A.
- Ammonia study supplementary material (`manuscript/supplementary.tex`, 13
  figures, 5 tables, 2 CSV data files). `sweep_batch.py` repeats the scan and
  the chain at 1 to 40 atm and with one reactor setting changed at a time (22
  settings); the surviving share carries 101 to 177% of the variance of ln y in
  every setting. `key_rates_T.py` gives the key rate constants from 1000 to
  2500 K. `figS_species.py`, `figS_sweep.py`, `figS_rates.py` and
  `figS_rate_scatter.py` draw the supplementary figures, and
  `fig_markov_chain.py IN OUT` draws the chain of any mechanism.
  `supplement_tables.py` writes the tables and the CSV files.
  `manuscript_numbers.py` adds the Holm-corrected p of every rank correlation
  (3 of 52 stay below 0.05), the rate constants near the median, and the
  sweep summary. `main.tex` points to the supplement and links to it with
  xr-hyper.
- Ammonia study: `repair_check.py` compares the nine repaired mechanism files
  with the published files. Species and every published number are kept; one
  duplicate PLOG expression (HCCO + OH, Wang 2026b) was removed and the photon
  symbol HV was dropped in Guo 2027 and Wang 2026c. The Methods of `main.tex`
  now say so instead of "as published".
- `levers` command (`levers.py`, needs Cantera). For any mechanism, a fuel and
  target species with a direction (`NO:down`, `H2:up`), it ranks the ways to
  raise or lower the targets in a stirred reactor or in the rich-then-lean pair
  (`--lean`). It changes one thing at a time and solves the reactor again from
  the base state. The changes are the operating settings in both directions,
  1% of an additive or 5% of a diluent in the inlet (`--additives`), and the
  chemistry: each active rate doubled, the most sensitive ones made 10 times
  faster or removed, and intermediate species removed with all their reactions.
  Each row gives the change of every target and of the temperature, and flags a
  target made more than 10% worse. For the best changes it gives the routes
  whose contribution changed most and splits the change of the outlet into
  feed, dilution and the chemistry of each stage. A greedy recipe applies the
  best change that keeps the other targets within 10%, then ranks again
  (`--steps`). Results can be written as JSON. A stage counts as burning when it
  is hotter than its feed by 300 K or by half its equilibrium temperature rise,
  whichever is smaller.
- Name table: H2NO, HONO2 and HNNO (also cHNNO and tHNNO).
- Forward prediction (`predict.py`, `python -m rxnsolve predict`). From reactants
  alone it lists every elementary channel of at most 1 (or 2) bonds broken and
  1 formed, where each new bond has an electron on both ends (radical site,
  bond broken in the same step, or pi bond). Products need a valid Lewis
  structure and plausible connectivity. Each channel gets dH298, dS298, spin
  check, transition-state ring size, degeneracy, Ea and log10 k at 1000 K, and a
  branching fraction. Library thermo is the median of the records with the same
  structure and spin (singlet CH2 102.5 and triplet CH2 93.5 kcal/mol, where a
  structure-only median gave 94.6 to both; singlet O2 22.6). Group additivity is
  not used for a carbene or nitrene centre that the library does not contain,
  because it has no values for one: 2-butylidene came out near butane, and
  sec-butyl + O2 -> 2-butylidene + HO2 got dH -6.2 kcal/mol and a rate. Such a
  channel is now listed without dH and without a rate.
- Barrier rules learned from RMG-models (`barriers.py`, `python -m rxnsolve
  fit-barriers`, `data/barrier_rules.json`). 155,631 reaction records from 333
  folders become 28,027 distinct reactions in the exothermic direction, turned
  around with each mechanism's own Kc. Species are keyed by structure and spin.
  A structure written closed-shell is a singlet, so O=O (named O2X, H298 23
  kcal/mol, in two models) is singlet O2 and [O][O] is ground-state O2. A
  species whose H298 is more than 15 kcal/mol from the other models' median for
  the same structure (excited OH* and CH*, solid carbon written [C], wrong
  SMILES) has its reactions dropped, 1,232 records. Evans-Polanyi rules are fitted by class,
  ring size and reaction centre at three levels with shrinkage. A rate needs
  precedent at the reaction-centre level from at least 3 consistent reactions.
  Cross-validated log10 k MAE is 0.67 (median 0.34) at 89% coverage. The
  fastest of competing unimolecular channels is ranked first in 77% of cases,
  against 37% by reaction enthalpy alone.
- `predict` uses the exact corpus rate (median over the mechanisms that contain
  the reaction, `data/corpus_rates.json.gz`) before the rules. A reaction with
  a one-of-a-kind centre had no rule: H + O2 -> OH + O, in 107 mechanisms, got
  no rate. NH3 + OH was 0.9 decades low from its family rule.
- `predict` generates the closed-shell steps of singlet carbenes and nitrenes:
  insertion into a sigma bond and addition across a pi bond.
- `predict` keeps a charge-separated product only if a mechanism in the thermo
  library contains it (CO, NO2, N2O, O3 stay; carbonyl oxides go).
- CHEMKIN parser keeps the units of the REACTIONS line (`Mechanism.ea_unit`,
  `a_unit`, `ea_kcal()`) and the PLOG, LOW, HIGH, TROE, SRI, REV and CHEB lines
  of each reaction (`Reaction.aux`). Existing fields are unchanged.
- Entropy and heat-capacity evidence. Each candidate's S298 and Cp (300 to
  1500 K) are predicted by group additivity plus R ln(2S+1) and compared with
  the species' own thermo card. Fitted values ship in
  `data/entropy_cp_additivity.json`.
- Kinetics evidence from competing H-abstraction channels: a larger A should go
  with more equivalent hydrogens, a lower Ea with the weaker C-H bond.
- Reaction rate parameters (A, n, Ea) are kept when parsing.
- Species pages show "Entropy and heat capacity" and "Kinetics" steps.
- The thermo library stores Cp at 300, 500, 800, 1000 and 1500 K.
- Benchmarks report large species (more than 10 heavy atoms) separately.

### Changed
- Identification, audit and isomer enumeration are limited by work instead of
  seconds: bond-deletion states, node visits in canonical labelling and Lewis
  search nodes, weighted by their cost measured on USC, Aramco and Chernov
  (R^2 = 0.97). The same input now gives the same result on any machine and
  under any load. Before, 8 of the 158 Narayanaswamy species could change
  between two runs. The budgets equal the old limits on the benchmark laptop
  with 3 runs in parallel: 15 s per species per round, 20 s per audited
  species, 1800 s per run. `--time-limit` is now off by default.
  GRI, USC and Aramco results do not change. Narayanaswamy gives 122 / 16 / 20
  (was 114 to 118 / 18 to 23 / 21 to 22); Chernov has one more wrong large
  species (`A3C2H`, open before).
- Each Identifier starts with empty structure caches, so a second run in the
  web app gives the same result as the first.
- Entropy and Cp uncertainty widens up to 3x for groups seen in fewer than 10
  structures, and deviations within one sigma count as no evidence.
- A thermo card whose H298 fits no candidate is down-weighted as a whole,
  including its S298 and Cp.
- The deciding-evidence line names structures that kinetics ruled out.
- Faster identification without changing results: structure caches for Lewis
  feasibility, plausibility, group features and SMILES; fragment memoization in
  the bond-deletion search; an exact lower bound on bond edits; no isomer
  enumeration for formulas with 7 or more heavy atoms and DBE of at least 3.5,
  which never finish.

### Fixed
- Atom histories added the terms of a rate expression as separate reactions.
  A term with a negative A then ran backwards and moved atoms through a step
  that the net rate does not have. Terms with the same species on each side (in
  either direction) are now added into one step before the atom moves
  (`merge_duplicates=True`; False gives the old behaviour). In the ammonia study
  12 mechanisms have such a term, and in 8 of them 7 to 22% of the fuel NO had
  been counted as NO from the air. The earlier finding that the air adds 7 to
  19% of the NOx in 7 mechanisms came from this error. The air adds at most
  0.04% in the 29 core mechanisms, and 39% only in Ren 2026 at 20 atm.
- Reaction class: a group that leaves without forming the new bond was called
  transferred (OH + C3H8 -> C3H7OH + H was "H-abstraction", H + C3H7OH ->
  C3H8 + OH was "HO-atom transfer", ipso H + propene -> C2H4 + CH3 was
  "CH3-atom transfer"). These are now "substitution (X displaced)". Only report
  labels change; identification scores do not use the class.
- Tied minimum-edit atom maps are chosen the same way every time for barrier
  rules: new bonds first join different molecules, then sit on radical or pi
  atoms.
- Memory: the bond-deletion cache and the side-state cache had no limit. On
  Narayanaswamy a run reached 14 GB in 200 s and 18 GB later, and parallel runs
  filled swap. Both caches now drop the least recently used entries (at most
  200,000 deletion states). Distances do not change; a run stays near 3 GB.
  Each deletion state keeps the molecule its bonds were deleted from, so atom
  maps stay correct after an entry is dropped.
- Uniqueness compared spin as written, so a radical given in SMILES.txt and the
  same radical found by the engine counted as different species. It now
  compares the stated spin or the Lewis ground state.
- `mcd.lewis_set` reused a cached Lewis structure for a molecule with the same
  constitution, spin and bond index pairs but a different element order. An
  [OH] made as H-O by `predict` (from CH4 + O) then gave a later [OH] reactant
  its radical on H, and CH4 + OH lost its H-abstraction channel. The element
  order is now part of the cache key. The corpus annotations behind the barrier
  rules do not change (1,500 reactions from four models compared).

## 2026-11-17

- First version: Lewis structures, minimum-bond-edit reaction solver, isomer
  enumeration, name hints, thermo library and group additivity, audit mode,
  spin handling, web app, report site, and benchmarks against RMG-models.
