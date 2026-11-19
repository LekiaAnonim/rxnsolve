# Changelog

## Unreleased

### Added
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
- Memory: the bond-deletion cache and the side-state cache had no limit. On
  Narayanaswamy a run reached 14 GB in 200 s and 18 GB later, and parallel runs
  filled swap. Both caches now drop the least recently used entries (at most
  200,000 deletion states). Distances do not change; a run stays near 3 GB.
  Each deletion state keeps the molecule its bonds were deleted from, so atom
  maps stay correct after an entry is dropped.
- Uniqueness compared spin as written, so a radical given in SMILES.txt and the
  same radical found by the engine counted as different species. It now
  compares the stated spin or the Lewis ground state.

## 2026-11-17

- First version: Lewis structures, minimum-bond-edit reaction solver, isomer
  enumeration, name hints, thermo library and group additivity, audit mode,
  spin handling, web app, report site, and benchmarks against RMG-models.
