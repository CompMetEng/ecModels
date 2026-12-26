# ecYeastGEM 9.1.2

The enzyme-constrained version of [yeast-GEM](https://github.com/SysBioChalmers/yeast-GEM)
**9.1.2**, built with [geckopy](https://github.com/CompMetEng/geckopy)
and tuned against measured growth rates and exchange fluxes with CMA-ES.
It is derived from the `v9.1.2` release of yeast-GEM and describes that
release only: the reaction and gene identifiers of later yeast-GEM
versions are not guaranteed to match it.

The model is `models/ecYeastGEM.yml`. This folder also holds everything
needed to rebuild it from the raw inputs: one script (`build.py`), one
parameter file (`model_adapter.toml`), the pinned geckopy version
(`requirements.txt`), and the database snapshots and experimental data in
`data/`. geckopy's `tutorials/full_ecModel` walks
through the same protocol step by step; its model is a teaching example,
not for reuse.

## Using the model

```bash
git clone --depth 1 https://github.com/CompMetEng/ecModels.git
pip install -r ecModels/ecYeastGEM/requirements.txt
```

```python
from geckopy import ModelAdapter, load_ec_model

adapter = ModelAdapter.from_folder("ecModels/ecYeastGEM")
model = load_ec_model("ecYeastGEM.yml", adapter=adapter)  # read from ecModels/ecYeastGEM/models/
model.reactions.get_by_id(adapter.params.c_source).lower_bound = -1000  # unconstrained glucose
model.objective = adapter.params.bio_rxn
print(model.optimize().objective_value)                                  # 0.4100 /h
```

### Without the model adapter, or in MATLAB

geckopy, and RAVEN in MATLAB, also open the model file by its path. The
reactions are then named by their identifiers: `r_1714` is the exchange of
glucose and `r_2111` is growth.

```python
from pathlib import Path
from geckopy import load_ec_model

path = Path("ecModels/ecYeastGEM/models/ecYeastGEM.yml").resolve()
model = load_ec_model(path)                              # a full path needs no adapter
model.reactions.get_by_id("r_1714").lower_bound = -1000  # unconstrained glucose
model.objective = "r_2111"
print(model.optimize().objective_value)                  # 0.4100 /h
```

```matlab
ecModel = readYAMLmodel('ecModels/ecYeastGEM/models/ecYeastGEM.yml');
ecModel = setParam(ecModel, 'lb', 'r_1714', -1000);  % unconstrained glucose
ecModel = setParam(ecModel, 'obj', 'r_2111', 1);
sol = solveLP(ecModel);
sol.f                                                % 0.4100 /h
```

A function that reads parameters of the project, such as the tuning, needs
the model adapter.

## Status

| | |
|---|---|
| Base model | yeast-GEM 9.1.2 (release `v9.1.2`): 4105 reactions, 2749 metabolites, 1146 genes |
| ecModel | 8204 reactions, 1147 enzymes (1146 gene products and the `standard` pseudo-enzyme), 5003 enzyme-constrained reaction entries |
| kcats | 5003, all positive; median 5.3 1/s |
| Protein budget | `prot_pool_exchange` upper bound 125 mg/gDW |
| Maximum growth, glucose unconstrained | 0.1689 /h before tuning, **0.4100 /h** after (measured 0.41) |
| Fit to the tuning data | RMSE 7.69 before tuning, **1.090** after (a second seed: 1.086) |
| Kcats tuned | 138 searched, 135 moved, 47 by more than 2-fold |

The RMSE is measured on the same 33 flux conditions and 8 maximum growth
rates the kcats were fitted to. It is an in-sample fit. The held-out test
of [Validation on data the tuning did not see](#validation-on-data-the-tuning-did-not-see)
leaves 10 of those conditions out.

## Layout

| path | what it is |
|------|------------|
| `model_adapter.toml` | organism parameters, kcat trust tiers, CMA-ES settings |
| `build.py` | the pipeline, one subcommand per stage |
| `models/yeast-GEM.yml` | yeast-GEM 9.1.2, fetched by `build.py` and not tracked |
| `anaerobic.py` | the anaerobic switch the tuner applies to oxygen-free conditions |
| `requirements.txt` | the geckopy version the model is built with |
| `data/` | database snapshots, curated kcats and the experimental data tuned against |
| `models/` | `ecYeastGEM.yml` is the tuned model; the yeast-GEM base and the stage checkpoints are built by `build.py` and not tracked |
| `output/` | what the build reports about itself |

## Rebuilding

```bash
pip install -r requirements.txt
python build.py all --n-proc 32
```

Run from this folder (`ecYeastGEM`), in a new environment.
`requirements.txt` pins the version of every package that the build uses.

Each step skips itself when its output is already on disk, so a run can
be interrupted and resumed, or driven one step at a time. The tuned model
and the reports are tracked; `screen` and `tune` are skipped only when
their run files (`output/*.pkl`) exist, so a fresh clone rebuilds
everything and overwrites them:

| step | does | output | time at 32 cores with HiGHS |
|------|------|--------|-----------------|
| `base` | fetches the yeast-GEM commit of `base.toml`, merges its annotation tables into the model, copies its anaerobic condition | `models/yeast-GEM.yml`, `data/conditions/anaerobic.yml` | under a minute |
| `stage1` | expands yeast-GEM into an ecModel, applies Complex Portal stoichiometry | `models/ecYeastGEM_stage1.yml` | about a minute |
| `kcats` | fills EC codes, matches BRENDA, resolves metabolite SMILES | `data/kcats/brenda.tsv`, `models/ecYeastGEM_stage2_smiles.yml` | about a minute |
| `okp` | predicts a kcat for every enzyme-substrate pair, when the stored predictions are not those of the model | `data/kcats/okp_kinform_h.tsv` | depends on the predictor's queue |
| `stage2` | assigns one kcat per reaction, finishes the untuned model | `models/ecYeastGEM_stage2.yml`, `output/*_kcatDecisions.tsv` | about two minutes |
| `screen` | ranks kcats by how much the measured data can speak to them | `output/kcat_leverage_screen.*` | about two hours |
| `tune` | fits the highest-leverage kcats with CMA-ES | `models/ecYeastGEM.yml`, `output/corrections.tsv` and the other reports | about 1.5 hours |

`tune` takes `--seed` (default 0) and `--target-impact-share` (default
0.95, see [Choosing how many kcats to tune](#choosing-how-many-kcats-to-tune)).
Only `screen` and `tune` are parallel; `--n-proc` sets their worker
count. `--solver` sets the LP solver of every step, HiGHS unless given,
which is the solver `requirements.txt` pins. With Gurobi, a `gurobi.env`
next to `build.py` containing `Threads 1` keeps each worker's LP solve
single-threaded so the workers do not oversubscribe the machine.

To build from another yeast-GEM commit, such as that of a release branch,
run `python build.py base --commit <sha>`. This rewrites `base.toml`.

`okp` submits the whole model when `data/kcats/okp_kinform_h.tsv` does not
exist, or when the enzymes, sequences or SMILES of the model differ from
those that the header of the file records. The result replaces the file. A new
job needs an OpenKineticsPredictor API key (free, generated at
<https://predictor.openkinetics.org/api-docs>) in `OKP_API_KEY` or
`data/okpApiKey.txt`; both stay out of git. For the model of `base.toml`, the
stored predictions are used and no key is needed. `stage2` stops when the
predictions are not those of the model; `--allow-missing` skips this check, for
tests of the build.

`python metrics.py` writes the size of the tuned model, its kcats per
source, its error on the tuning data, the maximum growth rates and a
simulated chemostat to `output/metrics.json`.
`data/PhylDist.mat` is downloaded from RAVEN on the first `kcats` run and
is likewise untracked.

## Inputs

| input | what | where |
|-------|------|-------|
| yeast-GEM | the conventional model with its annotation tables, at the commit in `base.toml`, checked against a sha256 | `models/yeast-GEM.yml` |
| Anaerobic condition | `data/conditions/anaerobic.yml` of the same yeast-GEM commit | `data/conditions/anaerobic.yml` |
| UniProt | reviewed *S. cerevisiae* proteome UP000002311: sequences, molecular weights, EC codes | `data/uniprot.tsv` |
| KEGG | organism `sce`: gene links and EC codes | `data/kegg.tsv` |
| Complex Portal | complexes of taxon 559292, for subunit stoichiometry | `data/ComplexPortal.json` |
| BRENDA | release 2026.1 (generated 2026-05-28): about 39 000 kcat, 28 000 molecular-weight and 18 000 specific-activity entries, bundled with geckopy | `geckopy/data/brenda/` |
| KEGG phylogenetic distances | to pick the closest organism when BRENDA has no exact match | `data/PhylDist.mat` |
| OpenKineticsPredictor | KinForm-H kcat predictions | `data/kcats/okp_kinform_h.tsv` |
| Curated kcats | 92 entries with a stated source, covering 219 model kcats | `data/kcats/custom.tsv` |
| Metabolite lists | currency and ignored metabolites excluded from predictor input; pseudo-reactions excluded from the standard kcat | `data/DLKcat*.tsv`, `data/pseudoRxns.tsv` |
| Tuning data | see [Tuning data](#tuning-data) | `data/fluxData.tsv`, `data/maxGrowth.tsv`, `data/zeroFlux.tsv` |

## How the model is built

### Stage 1: ecModel structure

`make_ec_model` expands yeast-GEM into 8009 reactions. Reversible
reactions get a `_REV` copy, and a reaction catalysed by several isozymes
or complexes becomes one `_EXP_<n>` entry per alternative. Each of the
1143 genes becomes an enzyme with a molecular weight from UniProt and a
usage reaction that draws on a shared protein pool. `apply_complex_data`
then sets subunit stoichiometry from Complex Portal wherever a complex
matches the model's subunits. The result has 4679 enzyme-constrained
reaction entries.

### Stage 2: assigning kcats

**EC codes.** `fill_eccodes_from_database` takes each enzyme's EC codes
from UniProt and KEGG.

**BRENDA.** `load_brenda_data` reads the bundled snapshot and drops any
row whose kcat is more than four orders of magnitude below the median of
its own EC class (the class widens to a shorter EC prefix when fewer
than five reference values exist). Such rows are almost always errors in
a specific-activity × molecular-weight join, and a kcat that small makes
an enzyme's protein cost enormous. `fuzzy_kcat_matching` then matches each
reaction to BRENDA by progressively relaxing the EC number (wildcards
from the right), the substrate and the organism, using the KEGG
phylogenetic distance to pick the closest organism when the exact one is
absent. Each match carries an *origin* (1-6) and a wildcard level:

| origin | matched on |
|-------:|------------|
| 1 | organism, substrate, kcat |
| 2 | any organism, substrate, kcat |
| 3 | organism, any substrate, kcat |
| 4 | any organism, any substrate, kcat |
| 5 | organism, specific activity × molecular weight |
| 6 | any organism, specific activity × molecular weight |

**Predictions.** `find_met_smiles` resolves metabolite SMILES (cached in
`data/smilesDB.tsv`). `kcats_from_okp` predicts a kcat for the
enzyme-substrate pairs of the model with KinForm-H, the method
OpenKineticsPredictor uses in geckopy unless `[kcat_sources.okp] method` sets
another; sequences beyond the 1024-residue limit of the method are truncated
server-side.

**Assignment.** `assign_kcats` takes, for each reaction, the first source
with a value, in the order set by `[kcat_assignment]` in
`model_adapter.toml`:

1. `custom`: a curated kcat in `data/kcats/custom.tsv`,
2. `database_top`: a fuzzy BRENDA match with no EC wildcard and origin
   ≤ 4 (`top_origin_limit = 4`),
3. `okp`: the KinForm-H prediction,
4. `database_bottom`: any other BRENDA match, up to origin 6 and three
   wildcards.

Origins 5 and 6 are specific-activity-derived, so they rank below a
prediction; they are used only where no prediction exists. Two steps fill
the gaps:

1. a reaction with no kcat takes the mean of its sibling isozymes' kcats,
2. a `standard` pseudo-enzyme (median UniProt molecular weight) with a
   standard kcat (the median of the assigned kcats, per subsystem where
   there are enough) is attached to reactions that have no gene
   association, and enzyme-associated reactions that still have no kcat
   take the standard kcat, so every constrained reaction carries a protein
   cost.

`output/*_kcatDecisions.tsv` lists the source of the kcat of each reaction.

**Constraints and budget.** `apply_kcat_constraints` writes each kcat into
the stoichiometry: reaction *r* consumes `subunits · MW / (kcat · 3600)`
of its enzyme's usage metabolite, with MW in Da and kcat in 1/s.
`set_prot_pool_size` bounds the shared protein pool at
`p_tot · f · sigma · 1000` = 0.5 · 0.5 · 0.5 · 1000 = **125 mg/gDW**,
where `p_tot` is total protein per dry weight, `f` the fraction that is
model enzymes and `sigma` their average saturation.

The finished stage 2 model grows at 0.1689 /h on unlimited glucose, with
the protein pool fully used.

### Where the 5003 kcats come from

| source (`ec.source`) | kcats | prior width in tuning |
|--------|------:|----------------------:|
| BRENDA, fuzzy-matched | 2912 | 0.2 |
| KinForm-H prediction | 1600 | 0.25 |
| `data/kcats/custom.tsv` | 219 | 0.1 |
| standard kcat | 269 | 0.3 |
| filled from an isozyme | 3 | 0.3 |

The BRENDA-matched kcats by origin: 214, 688, 693, 637, 542 and 138 for
origins 1 to 6. Twenty-four kcats are below 10⁻³ 1/s (the lowest is
1.6×10⁻⁴) and are worth checking against the literature. Curate any of
them at the source in `data/kcats/custom.tsv`.

## Tuning

### Tuning data

| file | content |
|------|---------|
| `fluxData.tsv` | 33 conditions (30 on glucose, 2 on fructose, 1 on sucrose): growth rate and exchange fluxes |
| `maxGrowth.tsv` | 8 maximum growth rates, one carbon source each, uptake unconstrained (glucose, fructose, sucrose, galactose, maltose, mannose, acetate, ethanol) |
| `zeroFlux.tsv` | 219 reactions assumed to carry no flux in any condition |

Conditions without oxygen are simulated with the anaerobic condition of
yeast-GEM, applied by `anaerobic.py`.

### Screen

`screen` moves each group of tied isozyme copies up and down two-fold and
records the largest change in RMSE, for each of the 4457 groups. The
leverage is weighted by the source's prior width, so a trusted kcat needs
proportionally more measured effect to rank alongside an untrusted one.
`output/kcat_leverage_screen.tsv` is useful for curation on its own: it
lists what the measured data can and cannot speak to.

### Choosing how many kcats to tune

`select_tunable_mask` keeps the fewest highest-ranked groups whose
combined leverage reaches `target_impact_share` of the total. The share
sets how many kcats are searched, and the fit depends steeply on it
(mean of two seeds; measured with `sweep_tunable_mask_size`):

| `target_impact_share` | kcats | RMSE |
|------:|------:|-----:|
| 0.2 | 2 | 5.95 |
| 0.5 | 8 | 5.73 |
| 0.6 | 10 | 4.75 |
| 0.7 | 17 | 2.88 |
| 0.8 | 32 | 2.25 |
| 0.9 | 55 | 1.46 |
| 0.93 | 76 | 1.43 |
| **0.95** | **108** | **0.93** |
| 0.97 | 207 | 0.92 |
| 0.99 | 815 | 0.82 |

The fit improves steeply up to about 100 kcats and slowly after. 0.95
gives 108 kcats and is the default; going to 815 kcats improves the RMSE
by 0.1 and moves seven times as many kcats. The adapter's
`max_generations = 212` corresponds to a search over about 110 kcats.

### CMA-ES

`cmaes_kcat_tuning` searches the selected kcats in log space, starting
from their assigned values. The objective is the fit,
`(RMSE_flux + w · RMSE_maxgrowth) / (w + 1)` with `w = 2` so the eight
maximum-growth conditions count double against the 33 flux conditions,
plus a prior term `0.03 · mean((log(k/k0) / sigma0_log)²)` that charges
for moving a kcat away from its assigned value `k0`. `sigma0_log` is the
source's prior width (custom 0.1, database 0.2, prediction 0.25, other 0.3),
so a trusted source is charged more for the same move. The RMSE quoted
throughout is the fit term alone. The search runs 212 generations without
reaching the 0.2 RMSE threshold, and `models/ecYeastGEM.yml` holds the
best kcat vector it found.

### Result

The RMSE falls from 7.69 to 1.090 (seed 0). Of the 138 searched kcats,
135 changed, with a median 1.65-fold move; 47 moved by more than 2-fold
and 9 by more than 5-fold. Median fold change over the searched kcats, by
source: custom 1.19, database 1.44, unlabelled 1.74, prediction 1.90. The
order follows the prior widths, which charge a custom kcat most for the
same move. The two custom kcats that moved by more than 2-fold are on
fructose-bisphosphate aldolase (32.5 to 74.0 1/s) and on one copy of
glyceraldehyde-3-phosphate dehydrogenase (`r_0486`, 29.0 to 100.8 1/s).

Leverage is concentrated: the top 5 corrections carry 30% of it, the top
10 49%, the top 25 70% and the top 50 85%. Seven of the top ten are
isozyme copies of `r_1166`, glucose transport.

### Validation on data the tuning did not see

The 10 aerobic glucose chemostat conditions of van Hoek et al. (1998)
were removed from `data/fluxData.tsv`, and the screen and the tuning were
repeated on the remaining 23 conditions with both seeds. The error of the
resulting models on those 10 conditions is 1.01 (seed 0) and 0.70 (seed
1), against 1.85 for the untuned model and 1.00 and 1.04 for the models
tuned with them. The tuning therefore transfers to conditions it did not
see, rather than fitting those rows alone. The models of this test are
not part of the release.

## Reading the tuning result

`output/` holds the artifacts worth reviewing, rather than the kcat vector
itself:

- `corrections.tsv`: one row per changed kcat, ranked by leverage, with
  its prior value, tuned value, fold change and source.
- `kcat_leverage_screen.tsv`: what the data could speak to at all.
- `cmaes_trace.tsv`: best-so-far RMSE and objective per generation.
- `tuning_summary.txt`: how far the fit moved, by source.
- `seed_reproducibility.txt`: a second seed's run against the first,
  written by `seed_report.py` from the two `corrections.tsv`.
- `metrics.json`: size, kcat sources, error, maximum growth rates,
  anaerobic growth and the chemostat, written by `metrics.py`.
- `yeastGEM_v9.1.2_kcatDecisions.tsv`: the source of each kcat.
- `data/kcats/brenda.tsv` and `data/kcats/okp_kinform_h.tsv`: the
  candidate kcats each source offered, before the assignment chose.

**Which corrections to trust.** A second seed reaches a similar fit
(1.086 against 1.090) but moves some kcats differently, so a kcat the
seeds disagree on is undetermined by the data. Of the 44 corrections
beyond 2-fold that both seeds make, 28 (64%) go the same direction at the
second seed and 37 (84%) land within 5-fold of each other. Of the nine
beyond 5-fold at seed 0, three agree closely across seeds: `r_0079`
(phosphoribosylformylglycinamidine synthetase, 0.05 → 0.44 and 0.47),
`r_0109` (acetyl-CoA carboxylase, 1.23 → 9.5 and 9.8) and `r_1135_EXP_5`
(galactose transport, 4.8 → 104 and 125). `r_0149` (adenylate kinase, 4.0
→ 31.8 and 6.2) and `r_0723` (mannose-6-phosphate isomerase, 20 → 136 and
54) agree on direction only, so their size is undetermined.
`output/seed_reproducibility.txt` has the full table.

A correction that both seeds make, to a database value, is a candidate
for curation at the source: put it in `data/kcats/custom.tsv` with its
reference and rebuild. A kcat the seeds disagree on carries the fit
without saying anything about that enzyme.
