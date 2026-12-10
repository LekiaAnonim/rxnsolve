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
/opt/anaconda3/envs/pyteck310/bin/python fig_chain_closure.py
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_formation_destruction.py 1
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_formation_destruction.py 20
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python chain_graph.py data/markov_chain.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_markov_chain.py
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python sweep_batch.py scan data/sweep_scan.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python sweep_batch.py atoms data/sweep_atoms.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python key_rates_T.py data/key_rates_T.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python repair_check.py data/repair_check.json
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python manuscript_numbers.py data/manuscript_numbers.json
```

The supplementary material needs the steps above and then these. The five extra chains are
Gong 2026, Liao 2024, Li 2026 and Ren 2026 at 1 atm and rich φ 1.15, and Stagni 2025 at
20 atm and rich φ 1.10; build each one with its folder, pressure and φ in the same way.

```bash
/opt/anaconda3/envs/pyteck310/bin/python chain_graph.py data/chains/markov_chain_271_Gong_2026_1atm.json 271_Gong_2026 1 1.15
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python fig_markov_chain.py data/chains/markov_chain_271_Gong_2026_1atm.json figS_chain_271_Gong_2026_1atm
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_species.py outlet
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_species.py rich
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_sweep.py pressure
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_sweep.py robustness
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_rates.py no
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_rates.py other
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_rate_scatter.py survival
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python figS_rate_scatter.py oxidized
```

```bash
/opt/anaconda3/envs/pyteck310/bin/python supplement_tables.py
```

The draft manuscript is `manuscript/main.tex` and its supplementary material is
`manuscript/supplementary.tex`. Each refers to labels of the other through `xr-hyper`, so build
them in `manuscript/` in turn: `latexmk -pdf main.tex`, then `latexmk -pdf supplementary.tex`,
then `latexmk -pdf main.tex` again. `manuscript/fetch_bib.py` rebuilds `refs.bib` from
Crossref; it needs network access.

| script | writes | what it does |
|---|---|---|
| `staged_batch.py` | `data/staged_scan.json` | the staged scan, both stages' outlet NO, N2O, NH3 and NO2, and HP equilibrium (about 1 minute with 6 workers) |
| `atoms_batch.py` | `data/atoms.json` | atom histories of the fuel nitrogen at rich φ 1.15 and 1 atm and at rich φ 1.10 and 20 atm, staged and rich stage alone, the chain of the N₂ of the air, and the fuel chain with each rate term followed as its own reaction (about 15 seconds) |
| `key_rates.py` | `data/key_rates.json` | forward rate constants of 14 nitrogen steps at 2000 K and 1 atm, in cm³/mol/s, summed over duplicates and either written direction |
| `fig_staging_optimum.py` | `figures/fig_staging_optimum.{pdf,png}` and `_caption.tex` | outlet NO against rich φ, band and median of the 29 core mechanisms, the three outliers drawn separately |
| `fig_oxidation_survival.py` | `figures/fig_oxidation_survival.{pdf,png}` and `_caption.tex` | share of fuel nitrogen ever bonded to oxygen against the share of that nitrogen which survives as NO, with lines of equal NO yield |
| `fig_chain_closure.py` | `figures/fig_chain_closure.{pdf,png}` and `_caption.tex` | NO of the chains divided by the NO of a nitrogen mass balance of the reactor, for the fuel and air chains together, the fuel chain alone, and the fuel chain with each rate term followed as its own reaction |
| `fig_formation_destruction.py` | `figures/fig_formation_destruction{,_20atm}.{pdf,png}` and `_caption.tex` | for all 32 mechanisms at 1 or 20 atm (the argument), the oxidized share split by the radical that reacts in the oxidizing step, and the oxidized atoms that leave bonded to nitrogen per oxidized atom that leaves as NO, split by the radical that reacts in the step that made that N–N bond |
| `chain_graph.py` | `data/markov_chain.json` | the atom chain of one mechanism (default Stagni 2025, 1 atm, rich φ 1.15), collapsed to species and "ever bonded to O", with the steps per fuel atom along each edge |
| `fig_markov_chain.py` | `figures/fig_markov_chain.{pdf,png}` and `_caption.tex` | the chain drawn as boxes and arrows, arrow width and number proportional to the steps per 100 fuel nitrogen atoms |
| `sweep_batch.py` | `data/sweep_scan.json`, `data/sweep_atoms.json` | the staged scan and the chain of all 32 mechanisms in 22 settings: 1, 2, 5, 10, 20 and 40 atm, and at 1 and 20 atm one change at a time (rich or lean residence time, inlet temperature, lean φ); `atoms` solves the chain at the best rich φ of most core mechanisms of each setting (about 10 minutes for `scan`, 2 minutes for `atoms`, 8 workers) |
| `key_rates_T.py` | `data/key_rates_T.json` | the rate constants of `key_rates.py` from 1000 to 2500 K in steps of 100 K |
| `repair_check.py` | `data/repair_check.json` | compares each repaired file in `cantera_yaml/` with the published files: species, every number of every reaction and NASA polynomial, every published rate expression, and reactions with the photon symbol HV (about 20 seconds) |
| `manuscript_numbers.py` | `data/manuscript_numbers.json`, `manuscript/table_*.tex` | every number the manuscript quotes, and its two tables; also the Holm-corrected p of each rank correlation and the summary of the sweeps |
| `figS_species.py` | `figures/figS_outlet_species`, `figures/figS_rich_stage` | Figs. S1 and S2: outlet N2O, NH3 and NO2 (`outlet`), and NO and NH3 leaving the rich stage (`rich`), against rich φ |
| `figS_sweep.py` | `figures/figS_pressure`, `figures/figS_robustness` | Figs. S3 and S4: NO, the two shares and the ratio of their spreads from 1 to 40 atm (`pressure`), and the two shares and the variance share of ln s for each one-at-a-time setting (`robustness`) |
| `fig_markov_chain.py IN OUT` | `figures/figS_chain_*` | Figs. S5 to S9: the chain of `IN` drawn as in Fig. 3, with a caption written for the supplementary material |
| `figS_rates.py` | `figures/figS_rates_no`, `figures/figS_rates_other` | Figs. S10 and S11: rate constants against temperature, band and median of the core, outliers drawn separately, and the branching of NH + NO and NH2 + NO |
| `figS_rate_scatter.py` | `figures/figS_scatter_survival`, `figures/figS_scatter_oxidized` | Figs. S12 and S13: the rank correlations with p < 0.05 as scatter plots of the share against k divided by the core median |
| `supplement_tables.py` | `manuscript/tableS_*.tex`, `manuscript/supplementary_data/*.csv` | Tables S1 to S5 (source of each mechanism, atom-map coverage, chain results at 1 and 20 atm, rank correlations with Holm-corrected p) and Data S1 and S2 (every scan case, and the chain results of each mechanism); reads `data/manuscript_numbers.json` |
| `manuscript/fetch_bib.py` | `manuscript/refs.bib` | the references, from Crossref by DOI |
| `figure_colours.py` | | one colour, line style and marker for each outlier, the colours of the two atom lanes, and the colour and hatch of each radical, shared by all figures |
| `naming.py` | | the mechanism labels (Wang 2026a to 2026e, Liu 2026a to 2026c), the step names, and the radical (NH, N or NH₂) that reacts in a step, shared by the figure scripts and `manuscript_numbers.py` |

The figure scripts write the captions with every number taken from the data files.

## Results

For 29 of the 32 mechanisms the best rich φ is 1.10 to 1.20 at 1 atm (1.15 for
23 of them) and 1.10 at 20 atm (25 of them). At the best φ their outlet NO spans
725 to 1,163 ppm at 1 atm (median 939) and 226 to 444 ppm at 20 atm (median 372).
So the design rule is robust and the NO level is not.

The atom histories split the NO yield into two shares. The first is the share of
fuel nitrogen that is bonded to oxygen at some point. The second is the share of
that oxidized nitrogen which leaves as NO or NO₂. The 29 mechanisms oxidize 40 to
46% of the fuel nitrogen at 1 atm and 46 to 48% at 20 atm. Of that nitrogen, 1.3
to 2.3% survives at 1 atm and 0.40 to 0.80% at 20 atm. The standard deviation of
the logarithm of the surviving share is 3.1 times that of the oxidized share at
1 atm and 10.8 times at 20 atm. The mechanisms differ in how much NO they destroy,
not in how much they make. In the median mechanism 43% of the N₂ that leaves had
been bonded to oxygen at 1 atm (47% at 20 atm), and 99% of the oxidation happens
in the rich stage. The lean stage still makes 22 to 57% of the outlet NO at 1 atm
(median 37%) and 13 to 34% at 20 atm (median 27%).

The same radicals oxidize the nitrogen and reduce it again. At 1 atm NH gives 38
to 66% of the oxidized nitrogen its first bond to oxygen (median 57%), N gives 28
to 56% (median 38%) and NH₂ gives 3 to 12% (median 5%). For each oxidized atom
that leaves as NO or NO₂, 43 to 73 oxidized atoms leave bonded to another nitrogen
atom at 1 atm (median 53) and 124 to 246 at 20 atm (median 146). This ratio falls
as the NO yield rises (Spearman ρ −0.93 at 1 atm, −0.99 at 20 atm). Of its
variance across the 29 mechanisms, the steps of NH carry 53%, those of N 35% and
those of NH₂ 12% at 1 atm. At 20 atm NH₂ carries 53%, NH 43% and N 4%.

Across the 29 mechanisms the surviving share falls as k(NH + NO → N₂O + H) at
2000 K rises (Spearman ρ −0.60 at 1 atm, −0.65 at 20 atm, p < 0.001). At 1 atm it
rises with NH + NO → N₂ + OH (+0.43), and at 20 atm it falls with N + NO → N₂ + O
(−0.38). The oxidized share rises with N + OH → NO + H (+0.54 at 1 atm) and
NH + H → N + H₂ (+0.54), and falls with NH + O₂ → HNO + O (−0.44 at 1 atm, −0.66
at 20 atm). These are rank correlations across mechanisms, not proof that one rate
causes the spread. `manuscript_numbers.py` computes them. After a Holm correction
for all 52 correlations, three stay below p = 0.05: NH + NO → N₂O + H with the
surviving share at 1 and 20 atm, and NH + O₂ → HNO + O with the oxidized share at
20 atm. For NH + NO → N₂ + OH and NH + H → N + H₂, 26 and 24 of the 29 mechanisms
use a rate constant within 10% of the median, so those two correlations rest on
few mechanisms.

The sweeps repeat the analysis from 1 to 40 atm and with one setting changed at a
time. In all 22 settings the variance of ln s is 101 to 177% of the variance of
ln y, and the share of ln f_ox is 1 to 28%. The ratio of their standard deviations
rises from 3.1 at 1 atm to 10.8 at 20 atm and 8.3 at 40 atm. The air adds at most
0.04% of the NOx of the core mechanisms at any pressure of the base case, and at
most 4.4% in any setting (lean φ 0.7 at 20 atm).

The chain of the fuel nitrogen and a second chain for the N₂ of the air together
give the NO and NO₂ of a nitrogen mass balance of the reactor to within 4 × 10⁻⁷
in all 64 cases. In the 29 mechanisms the air adds at most 0.04% of the NOx. Only
Ren 2026 at 20 atm makes NO from the air, 39% of its NOx, through N₂ + OH → N₂O + H,
N₂ + O (+M) → N₂O (+M), N₂O + H → NH + NO and NH + O₂ → NO + OH.

The chains add the terms of a rate expression into one step. Twelve mechanisms fit
a nitrogen step with a term of negative A. When each term is followed as its own
reaction, the negative term runs backwards. In seven of the 29 mechanisms the fuel
chain then loses 7 to 11% of its NO at 1 atm and 10 to 19% at 20 atm, and the air
chain gains the same amount. In Ren 2026 the loss is 22% at 1 atm and 7% at
20 atm. The total NO does not change, because it comes from the reactor solution.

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
  and its H + N₂O → N₂ + OH 680 times. Both lines are in the published file; they
  are not conversion errors.

## Limits

* Each stage is one adiabatic perfectly stirred reactor. The air mixes into the
  rich outlet at once and completely, and no heat is lost between the stages. A
  flame or an engine can give different numbers.
* Atom histories follow an atom only through reactions with an atom map. A species
  without a structure breaks the map of its reactions, and the atom then moves by
  element count. This happens at most 0.23 times per fuel nitrogen atom (Ou 2025),
  and for most mechanisms never.
* Nine mechanisms use a repaired file from `cantera_yaml/`. `repair_check.py` compares each one with
  the published files. The species are the same. Every number in a repaired file appears in the
  published files, and every published rate expression appears in the repaired file, except one
  duplicate PLOG expression for HCCO + OH → CH₂ + CO₂ in Wang 2026b, which is negative at low
  temperature. Guo 2027 and Wang 2026c lose the photon symbol HV in the light emission of OH* and
  CH*. No nitrogen reaction changes, and no rate was corrected.
