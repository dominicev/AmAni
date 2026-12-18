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
| pooled (species tests) | all three | 507 |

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
  `output/tests/<test_id>/`. The sampling extension is on, so the report gives
  the surrogate estimate and the extended one.
- `05_compareBirdTests.R` writes `output/bird_test_results.csv` and `.pdf`,
  one page per family. Each estimate is shown divided by the truth.

| family | what is varied | plant filling |
|---|---|---|
| baseline | no filtering | on, off |
| completeness | keep cells with Chao1 completeness ≥ 0.85 … 0.35. Same rule as Track A (`extraStrict`), plus ≥ 20 records and ≥ 6 species per cell (finches: ≥ 5 and ≥ 3) | on, off |
| band | "insect-like": keep cells with 0.15 ≤ completeness < 0.85 … 0.35, plus the same cell minimums | on, off |
| endemism | 30-cell blocks ranked by weighted endemism (from the range data); 6 blocks from the top to the median | on |
| species | three groups pooled; species ranked by Amazon range size from the range data, split into quarters (plus all species) | on |
| clustering | 30 cells sampled as in step 5 (`clusterWeights()`): random / low / medium / high, 5 replicates each | on |

The settings (thresholds, band floor, block size, replicates, seeds) are at the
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

`07_plotSignificantEffects.R` draws one figure of the significant effects
(p < 0.05 in the multivariable model) in the style of the step 5 combined
figure: `output/accuracy/bird_significant_effects.png`, `.pdf` and `.svg`.

The tests share inputs and cells, so they are not independent: treat p-values
as descriptive.

## Inputs that must exist first

- `2-ModellingAnimals/data/allBirds_fromRanges/birdRange_standin_points_<group>_gbifNames.csv`
  (`birdRangesToGrid.R` → `makeBirdRangeCSV.R` → `birdTaxonSubsets.R`)
- the cleaned GBIF bird files listed in `scripts/utils/gt_helpers.R`
- Stage 1 plant outputs and the plant-side caches of count-only runs
  (`1-FilteringPlantData/output/plant_side_*_cache.rds`; rebuilt automatically
  if missing)
