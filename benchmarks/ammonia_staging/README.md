# Rich-then-lean ammonia combustion across 32 mechanisms

This folder runs the staged stirred reactor of `rxnsolve pathways --lean` with 32
published ammonia mechanisms. It answers two questions. Do the mechanisms agree on
the best rich equivalence ratio? And where does their disagreement on outlet NO come
from?

## The reactor

Ammonia and air enter at 600 K. The rich stage is an adiabatic perfectly stirred
reactor at φ 1.00 to 1.40 (step 0.05) with a residence time of 50 ms. Air at 600 K
is mixed into its outlet until the whole mixture has φ 0.5, and the mixture burns
out in a lean stirred reactor of 10 ms. Pressures are 1 and 20 atm.

## The mechanisms

The mechanisms come from `Prometheus/ammonia_mechanisms/` (`mechanism_index.csv`).
`staged_batch.py` takes the latest mechanism of each research group (26), and the
carbon-free one when the group has one, plus the carbon-free mechanisms of groups
with one paper (6). A repaired file in `cantera_yaml/` is used when it exists (9
mechanisms). For Stagni 2025 the script uses `chem_LMR-R.yaml` from the CRECK
GitHub download. A CHEMKIN file is converted with Cantera's ck2yaml. When its
thermo data are in a separate file, the script uses the file of the same paper
that has a THERMO line (18 mechanisms). The one `.cti` file (Guan 2025) goes
through cti2yaml. Converted files go to `yaml_cache/`, which is not kept in git.

## Rebuild

Run each script with the Python that has Cantera (`pyteck310`), from this folder.

```bash
/opt/anaconda3/envs/pyteck310/bin/python staged_batch.py data/staged_scan.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python atoms_batch.py data/atoms.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python key_rates.py data/key_rates.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_staging_optimum.py
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_oxidation_survival.py
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python chain_graph.py data/markov_chain.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_markov_chain.py
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python manuscript_numbers.py data/manuscript_numbers.json
```

The draft manuscript is `manuscript/main.tex`. Build it in `manuscript/` with
`latexmk -pdf main.tex`. `manuscript/fetch_bib.py` rebuilds `refs.bib` from
Crossref; it needs network access.

| script | writes | what it does |
|---|---|---|
| `staged_batch.py` | `data/staged_scan.json` | the staged scan, both stages' outlet NO, N2O, NH3 and NO2, and HP equilibrium (about 1 minute with 6 workers) |
| `atoms_batch.py` | `data/atoms.json` | atom histories of the fuel nitrogen at rich φ 1.15 and 1 atm and at rich φ 1.10 and 20 atm, staged and rich stage alone (about 15 seconds) |
| `key_rates.py` | `data/key_rates.json` | forward rate constants of 14 nitrogen steps at 2000 K and 1 atm, in cm³/mol/s, summed over duplicates and either written direction |
| `fig_staging_optimum.py` | `figures/fig_staging_optimum.{pdf,png}` and `_caption.tex` | outlet NO against rich φ, band and median of the 29 core mechanisms, the three outliers drawn separately |
| `fig_oxidation_survival.py` | `figures/fig_oxidation_survival.{pdf,png}` and `_caption.tex` | share of fuel nitrogen ever bonded to oxygen against the share of that nitrogen which survives as NO, with lines of equal NO yield |
| `chain_graph.py` | `data/markov_chain.json` | the atom chain of one mechanism (default Stagni 2025, 1 atm, rich φ 1.15), collapsed to species and "ever bonded to O", with the steps per fuel atom along each edge |
| `fig_markov_chain.py` | `figures/fig_markov_chain.{pdf,png}` and `_caption.tex` | the chain drawn as boxes and arrows, arrow width and number proportional to the steps per 100 fuel nitrogen atoms |
| `manuscript_numbers.py` | `data/manuscript_numbers.json`, `manuscript/table_*.tex` | every number the manuscript quotes, and its two tables |
| `manuscript/fetch_bib.py` | `manuscript/refs.bib` | the references, from Crossref by DOI |
| `figure_colours.py` | | one colour, line style and marker for each outlier, and the colours of the two atom lanes, shared by all figures |

The figure scripts write the captions with every number taken from the data files.

## Results

For 29 of the 32 mechanisms the best rich φ is 1.10 to 1.20 at 1 atm (1.15 for
23 of them) and 1.10 at 20 atm (25 of them). At the best φ their outlet NO spans
725 to 1,163 ppm at 1 atm (median 939) and 226 to 444 ppm at 20 atm (median 372).
So the design rule is robust and the NO level is not.

The atom histories split the NO yield into two shares. The first is the share of
fuel nitrogen that is bonded to oxygen at some point. The second is the share of
that oxidized nitrogen which leaves as NO or NO₂. The 29 mechanisms oxidize 39 to
46% of the fuel nitrogen at 1 atm and 43 to 48% at 20 atm. Of that nitrogen, 1.3
to 2.3% survives at 1 atm and 0.40 to 0.80% at 20 atm. The standard deviation of
the logarithm of the surviving share is 2.6 times that of the oxidized share at
1 atm and 5.8 times at 20 atm. The mechanisms differ in how much NO they destroy,
not in how much they make. In the median mechanism 43% of the N₂ that leaves had
been bonded to oxygen, and 99% of the oxidation happens in the rich stage.

Across the 29 mechanisms the surviving share falls as k(NH + NO → N₂O + H) at
2000 K rises (Spearman ρ −0.55 at 1 atm, −0.52 at 20 atm, p < 0.01). At 20 atm it
also falls with NH₂ + NO → N₂ + H₂O (−0.49), N + NO → N₂ + O (−0.47) and
H + N₂O → N₂ + OH (−0.41). The oxidized share rises with N + OH → NO + H (+0.56 at
1 atm) and NH + H → N + H₂ (+0.52). These are rank correlations across mechanisms,
not proof that one rate causes the spread. `manuscript_numbers.py` computes them.

The chain follows fuel nitrogen only. In 22 of the 29 mechanisms the total NO and
NO₂ from a nitrogen mass balance equals the chain's fuel-nitrogen NO to within 1%.
In the other 7 the nitrogen of the air adds 7 to 11% of the NOx at 1 atm and 10 to
19% at 20 atm. None of these 7 has an untracked step, so the difference comes from
their chemistry.

## The three outliers

* **Kovács 2026** (33 species, data-driven) gives its least NO at φ 1.0, 164 ppm at
  1 atm. It has no NH + OH → HNO + H, N + OH → NO + H, NH + NO → N₂O + H or
  NH + O₂ → NO + OH.
* **Li 2026** gives its least NO at φ 1.35, 2,209 ppm at 1 atm. It is the only
  mechanism with NH + H₂O → HNO + H₂ (A 2.0 × 10¹³, Ea 13.85 kcal/mol, marked in
  the file as taken from a donor mechanism). That step bonds 45% of the fuel
  nitrogen to oxygen at 1 atm (88% of the oxidized nitrogen) and 50% at 20 atm
  (96%).
* **Ren 2026** gives almost no N₂O. Its file has `NH+O2=NO+OH 1.37E17 -1.1
  -65277.61`, which at 2000 K is 3 × 10⁹ times the median of the other mechanisms
  and above the collision limit. Its NH + NO → N₂O + H is 2 × 10⁸ times the median
  and its H + N₂O → N₂ + OH 750 times. Both lines are in the published file; they
  are not conversion errors.

## Limits

* Each stage is one adiabatic perfectly stirred reactor. The air mixes into the
  rich outlet at once and completely, and no heat is lost between the stages. A
  flame or an engine can give different numbers.
* Atom histories follow an atom only through reactions with an atom map. A species
  without a structure breaks the map of its reactions, and the atom then moves by
  element count. This happens at most 0.23 times per fuel nitrogen atom (Ou 2025),
  and for most mechanisms never.
* All mechanisms are used as published. No rate was corrected.
