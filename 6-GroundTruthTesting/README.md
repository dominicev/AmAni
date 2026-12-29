# 6-GroundTruthTesting

Tests the AmAni gamma richness estimator on groups whose Amazon species
richness is known independently. Every run uses `run_animal_model()` in
count-only mode: it computes the gamma estimate only, with no range simulation
and no extinction model.

Run everything in order with `scripts/00_runAll.R`. Each step skips finished
runs, so it can be restarted after an interruption. You can also run the steps
one at a time, from the project root or by sourcing them in RStudio.

## Truth: bird range maps

BirdLife/HBW range maps (BOTW 2026.2) are gridded onto the AmAni grid
(`2-ModellingAnimals/data/allBirds_fromRanges/`). For the three bird groups
already modelled from GBIF data, the number of species in the range-map subset
(GBIF backbone names) is the true Amazon gamma.

| group | taxon | truth |
|---|---|---|
| antbirds | Thamnophilidae | 172 |
| finches | Fringillidae | 25 |
| tyrannidae | Tyrannidae + *Myiobius*, *Onychorhynchus*, *Terenotriccus* | 310 |
| pooled | all three | 507 |

## Test 1: range maps vs GBIF, no filtering

- `01_runBirdGroups.R` runs each group on the range-map data and on its GBIF
  data (6 runs). There is no cell filtering and no outlier cutoff, and plant
  range filling is on. The sampling extension is on for GBIF and off for
  ranges.
- `02_compareBirdGamma.R` writes `output/bird_gamma_comparison.csv` and `.pdf`.

## Test 2: filtering and sampling of the GBIF data

- `03_buildBirdTestInputs.R` builds one input file per test in
  `2-ModellingAnimals/data/groundTruth/` and writes the design table
  `output/bird_test_design.csv`. All selection happens here, so the model's own
  filters are off in every run.
- `04_runBirdTests.R` runs every row of the design table into
  `output/tests/<test_id>/`. With all three fit parameters the sampling
  extension is on, so the report gives the surrogate estimate and the extended
  one; the other fit variants give the surrogate only. Set `gt_workers` (or
  `--workers=N`) to run tests in parallel worker processes.
- `05_compareBirdTests.R` writes `output/bird_test_results.csv` and `.pdf`,
  one page per family. Each estimate is shown divided by the truth.

The design mirrors the step 5 simulations so the figures can be compared
directly. Every input is run with plant ranges filled and not filled (balanced
in every family). Animal range filling is not tested.

| set | family | what is varied | step 5 counterpart |
|---|---|---|---|
| main | richness | each group's full GBIF data, and the three pooled (truth 25 to 507) | Rich |
| main | truth_endemism | pooled species split into quarters by true range size | End |
| main | cells | 5, 10, 20 or 40 cells drawn with `clusterWeights()`, medium or high clustering (checkerboard), 6 replicates per group | S.Cell.Number, S.Cell.Clustering (fewCellBlocks) |
| main | completeness | Chao1 floor 0.3, 0.5, 0.7, 0.9 on the richness and truth_endemism inputs, plus ≥ 20 records and ≥ 6 species per cell (finches: ≥ 5 and ≥ 3) | completeness sweep |
| main | fit variants | richness, truth_endemism and cells inputs refitted with amplitude only, amplitude + meanlog, amplitude + sdlog | fit_params |
| extra | band | "insect-like": keep cells with 0.15 ≤ completeness < 0.85 … 0.35 | none |
| extra | endemism_blocks | 30-cell blocks ranked by weighted endemism; 6 blocks from the top to the median | none |
| extra | clustering | 30 cells, random / low / medium / high, 5 replicates | none |

Share of species sampled and sampling evenness are not varied: the GBIF
records are used as recorded.

The settings (thresholds, floors, cell counts, replicates, seeds) are at the
top of `03_buildBirdTestInputs.R`.

## Test 2 analysis: what makes a good estimate?

`06_analyseBirdTestAccuracy.R` relates each test's accuracy to the
characteristics of its dataset, following the step 5 analysis of simulated
data (`5-SensitivityTesting/scripts/5-IDParamSens.2.R`). The range-map groups
are treated as perfectly known. Results go to `output/accuracy/`.

- **Accuracy:**
  - surrogate estimate before the observed-richness floor, and surrogate +
    extension, as estimate / truth and log2(estimate / truth)
  - precision of the extension's 95% interval, log2(upper / lower), and whether
    it covers the truth
  - how much the extension improved the surrogate, and the correction it
    applied compared with the correction needed
- **Dataset characteristics:**
  - biological: true richness, range sizes of the true and sampled species,
    endemism and true richness of the sampled cells
  - sampling: number of cells, share of species sampled, Chao1 and Chao2
    completeness, true per-cell completeness, records per cell, singletons,
    share of range cells sampled, spatial clustering (Clark–Evans ratio) and
    spread (convex hull)
  - model: plant filling, the log-normal fit stage reached, and the fitted
    shape shift
- **Analyses:**
  - accuracy per test family, level and filling, with configurations ranked
    from best to worst, and the best and worst single tests
  - Type III partial eta-squared variable importance, as in step 5
  - univariate effects of each characteristic
  - plant filling compared in pairs (same input, filled vs not)
  - regression trees showing which conditions give good or bad estimates
  - figures (PDF, plus PNGs in `output/accuracy/plots/`)

Three figures in the style of the step 5 figures (`utils/gt_plot_helpers.R`
copies their panel and layout code), each as PNG, PDF and SVG in
`output/accuracy/`, with a stats CSV:

- `07_plotSamplingEffects.R` → `bird_sampling_effects_<dv>`: the panels of
  step 5's `8-PlotSignificantEffects.R` (accuracy by organism, by sampling
  parameter and by measured sample completeness).
- `08_plotParameterEffects.R` → `bird_parameter_effects_<dv>`: the bird-only
  tests (completeness band, endemism blocks, clustering, spacing; no
  simulation counterpart) above a black line, then the panels of step 5's
  `9-PlotParameterEffects.R` (plant filling, completeness floor,
  cells filtered, fitted range-size distribution).
  Runs whose requested shape parameters were not fit (amplitude-only
  fallback, plant shape used) are left out; each panel pairs the fill
  levels of its own runs, so the panels differ in their inputs.

Both down-sample every panel to equal numbers along its x axis
(`5-SensitivityTesting/scripts/utils/balanceSamples.R`); group sizes before and
after are in `bird_sampling_effects_balance.csv` and
`bird_parameter_effects_balance.csv`.

- `09_plotSpeciesRecovery.R` → `bird_total_expected_species_recovery`
  (SVG, PNG): as step 5's `total_expected_species_recovery` (from
  `7-PredictiveModel.R`), the proportional error of the predicted total
  (surrogate + extension) and its 95% PI per run against median Chao1 cell
  completeness, one facet per fill_plants level, coloured by organism (true
  richness and mean range size in the legend). "All birds" adds, as
  triangles, the sum of the three organisms' runs with the same settings,
  compared with the pooled truth. Runs whose truth is a range-size quarter
  are left out.
- `10_plotRangeSizeAccuracy.R` → `bird_range_size_accuracy` (PNG, PDF, SVG,
  plus `_stats.csv` and `_data.csv`): as step 5's `rangeSize_accuracy_byFauna`.
  The range-size distribution each run gives its animals, compared with the
  range-map sizes of the test's true species, for the four fit settings: mean,
  spread, skewness, narrow-ranged and widespread species, whole distribution,
  and the error at every percentile. Reconstruction and descriptors are in
  `5-SensitivityTesting/scripts/utils/rangeSizeAccuracy.R`. Runs whose shape
  could not be fitted keep the plant shape, as in the model.

`<dv>` is the surrogate (as step 5) or surrogate + extension, as absolute or
signed proportional error (estimate / truth − 1).

Unlike step 5, each panel has its own y range, linear from −1 to 1 and
logarithmic above 1, as a few runs over-estimate several-fold. The colour
gradient spans the whole figure, so a colour means the same error in every
panel. Boxes, means and fits are computed on the untransformed error.

The tests share inputs and cells, so they are not independent: treat p-values
as descriptive.

## Inputs that must exist first

- `2-ModellingAnimals/data/allBirds_fromRanges/birdRange_standin_points_<group>_gbifNames.csv`
  (`birdRangesToGrid.R` → `makeBirdRangeCSV.R` → `birdTaxonSubsets.R`)
- the cleaned GBIF bird files listed in `scripts/utils/gt_helpers.R`
- Stage 1 plant outputs and the plant-side caches of count-only runs
  (`1-FilteringPlantData/output/plant_side_*_cache.rds`; rebuilt automatically
  if missing)
