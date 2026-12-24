# Final assessment: sensitivity round of 2026-12-23

Pipeline done 2026-12-24 07:17 CST; all 7 steps rc=0. Before = `results_before.tgz`; after = `5-SensitivityTesting/results/`.
fpF / fpT = fill_plants FALSE / TRUE.

## Verdict
**The extension-model parameters changed significantly.** By the decision rule the empirical data (`AmAni.run.R`) need rerunning. NOT started.
Look at "Before rerunning" first: the new fpF model gives an implausible result for Mantodea.

## Run
- 260 of 6,670 runs gave no gamma report, all fpF ("Insufficient plant range-size variation"). They are kept as missing by design. No fpT failure, no redraws.
- Training rows: fpF 161 -> 615, fpT 171 -> 667. The old rows are identical in both tables, so changes come only from the added samples.

## Coefficients (original units, SE in brackets)
Scaled betas are not comparable: the predictor SDs changed. z uses design-clustered SEs (replicates share a design); it is approximate, since the old rows are in both fits.

| fpF term | before | after | z |
|---|---|---|---|
| n_grid_cells (log) | 0.158 (0.011) | 0.178 (0.005) | 1.5 |
| sample_mean_range_size | -0.058 (0.017) | -0.035 (0.004) | 1.0 |
| comp_median | 0.553 (0.057) | 0.283 (0.041) | **-2.8** |
| chao2_completeness | -0.138 (0.092), n.s. | -0.504 (0.054), sig. | **-2.6** |
| comp_spread | -0.137 (0.062) | dropped | |
| comp_sd | not in model | -1.48 (0.12) | new |
| delta_meanlog | not in model | 0.038 (0.008) | new |
| ratio_sdlog | not in model | 0.068 (0.026); clustered p = 0.09 | new |

| fpT term | before | after | z |
|---|---|---|---|
| n_grid_cells (log) | 0.202 (0.021) | 0.220 (0.009) | 0.7 |
| sample_mean_range_size | 0.129 (0.024) | 0.070 (0.007) | -1.7 |
| comp_median | 0.168 (0.107), n.s. | 0.144 (0.071) | -0.2 |
| comp_spread | -0.240 (0.114), sig. | -0.159 (0.107), n.s. | 0.5 |
| chao2_completeness | not in model | 0.388 (0.076) | new |
| ratio_sdlog | not in model | 0.095 (0.038) | new |
| delta_meanlog, comp_sd | not in model | -0.023, 0.70; clustered p = 0.05, 0.16 | new |

- No shared term changed sign.
- Chow test, old vs added rows, same 8 terms: fpF F(9,597) = 5.9, p = 6e-8; fpT F(9,649) = 3.7, p = 2e-4 (ignores clustering).
- fpT comp_sd / comp_spread are collinear (VIF 9.5 / 11.5): do not interpret them singly.
- The comp_sd and chao2 shifts in fpF come mostly from sections 1-5.

## Fit (MS_step, leave-one-design-out)
| | fpF before | fpF after | fpT before | fpT after |
|---|---|---|---|---|
| CV R2 | 0.756 | 0.757 | 0.725 | 0.831 |
| PI coverage of signed error | 96.9% | 96.3% | 95.9% | 93.9% |
| median abs. error, corrected | 0.203 | 0.174 | 0.266 | 0.213 |
| uncorrectable rows (1 + error <= 0) | 2 | 6 | 6 | 30 |

R2 on the added rows, old -> new model (the new model was fitted to them):
- Sections 1-5: fpF -0.12 -> 0.28; fpT 0.72 -> 0.86.
- Organism-like on other truths: fpF 0.56 -> 0.72; fpT 0.83 -> 0.85.

## Coverage of the total-species interval (baseline truth)
| | before | after, all | after, old samples only |
|---|---|---|---|
| fpF | 84.0% | 74.6% | 82.1% |
| fpT | 67.1% | 55.5% | 66.7% |

(The task text quotes 63.9% for fpT; that was with the 5x cap. The saved "before" table, at 6x, has 67.1%.)
- The drop is mainly from the harder added samples.
- **Most misses come from the lower-bound floor, not the cap.** `7-PredictiveModel.R` floors the lower bound at best_estimate, so an overestimating surrogate can never be covered. That accounts for 15.0 points (fpF) and 32.2 points (fpT); without it coverage would be about 90% and 88%.
- `SamplingExtensionModel.R` dropped that floor on 2026-12-18 (it floors at observed richness), so the table understates the live function.

## Cap (`upr_cap_mult`, now 6 / 6)
Coverage at 6x / 10x / no cap: fpF 74.6 / 78.7 / 80.9%; fpT 55.5 / 59.8 / 60.6%.
The step-5 log does not suggest a change; the cap is not the main limit. Keep 6x.

## Expected effect on the real organisms
The predictors in the latest saved `sampling_extension_report` of 31 runs were rescored with both models. No model was rerun. The old model reproduces the reported values.
- Of 29 runs with an estimate under both models, 18 change by > 10% and 14 by > 25%.
- 4 new estimates fall outside the old 95% interval: Mantodea, antbirds, hymenoptera, beetles.

| run | before | after |
|---|---|---|
| Mantodea | 1,400 | **23,200** (surrogate 237) |
| antbirds | 303 | 701 |
| hymenoptera | 42,114 | 65,800 |
| tyrannidae | 414 | 640 |
| cockroaches | 6,499 | 9,345 |
| flies | 29,729 | 41,061 |
| odonata-curated | 15,966 | 23,941 |
| arachnids | 20,454 | 26,645 |
| termites | 4,769 | 3,301 |
| moths | 53,912 | 42,560 |
| beetles | 145,626 | 157,841 |
| butterflies | 134,207 | 137,339 |

- Finches: predicted error is now <= -1, so no correction is possible and the code falls back to the surrogate (26 species; was 54). other_hymenoptera has this problem under both models.
- Antbirds, finches and tyrannidae have predictors outside the training range (clamped).

## Before rerunning
1. Mantodea and finches: total = surrogate / (1 + error) explodes as the predicted error nears -1. The log-ratio response cannot do this. In CV it has 0 uncorrectable rows and a lower RMSE of log(corrected/true): fpF 0.333 vs 0.373, fpT 0.441 vs 0.653. Its R2 is similar for fpF (0.746 vs 0.757) and lower for fpT (0.781 vs 0.831).
2. Settle the response scale first, otherwise the empirical runs may be needed twice.
3. Align the lower-bound floor in `7-PredictiveModel.R` with the live function.

## Notes
- The organism-like figures now have true-richness and true-endemism panels. The two are partly confounded: the richness truths are more endemic than the baseline, and the endemism truths have half its richness (21,578 vs 43,156).
- `p_interaction_summary.csv` and `p_conditional_screen.csv` date from 2026-12-18; this pipeline did not regenerate them. Step 5 reads the first.

---
# Addendum, 2026-12-24: observed-richness floor and log-ratio test

Supersedes the coverage table and "Before rerunning" above.

## 1. Observed-richness floor (applied)
`7-PredictiveModel.R` now floors the estimate and both bounds at `n_species` (species in the raw sample) after the 6x cap, the same order as the live function. Step 5 was rerun; coefficient, scaling and CV files are byte-identical.

| Coverage, baseline truth | best_estimate floor | observed-richness floor |
|---|---|---|
| fpF | 74.6% | **89.7%** |
| fpT | 55.5% | **87.6%** |

33 uncorrectable rows stay excluded (5 fpF and 28 fpT of them at the baseline truth). Backup: `7-PredictiveModel.before_obsfloor.R`; log: `step5_rerun_obsfloor.log`.

## 2. Log-ratio model on the real organisms (test only, nothing adopted)
Per run: `empirical_log_ratio.csv`. No run is uncorrectable. Mantodea 1,500 (signed model 23,200; reported 1,400). But finches 171, antbirds 840, tyrannidae 947 against true 25, 172, 310.
18 of 31 estimates move by > 25% from the reported values (signed model: 14 of 29).
Simulations, held-out designs, all truths: coverage fpF 89.9% (signed 91.1%), fpT 88.0% (signed 90.1%).

## 3. Bird tests with known truth (405 tests)
Per test: `bird_model_comparison.csv`. Median estimate / truth:

| | n | surrogate, no extension | extension before | signed, new | log ratio |
|---|---|---|---|---|---|
| fpF | 198 | 1.25 | 5.3 | 5.5 | 7.8 |
| fpT | 207 | 1.38 | 1.5 | 1.4 | 2.6 |

- Interval coverage, before / signed / log: fpF 9.6 / 0.5 / 0.0%; fpT 36 / 32 / 40%.
- fpF tests with no clamped predictor (n = 79) are worse: 9.2 / 11.7 / 12.1x.
- The signed fpF figure is flattered: 55 of 198 tests were uncorrectable and fell back to the surrogate.
- Caveat: these truths are 25 to about 500 species; the smallest simulated truth is 1,000. The tests also share four species pools, so they are not independent.

## Recommendation
Do not rerun the empirical data yet. With unfilled plants every version of the extension makes the bird estimates worse than no extension. Find out why first.

---
# Addendum 2, 2026-12-24: log-ratio model adopted (decision: Dominic)

- Response of the extension model is now log(estimate / true); correction = surrogate / exp(prediction). Reason: the proportional-error correction explodes as the predicted error nears -1 (Mantodea 237 -> 23,200).
- Changed: `7-PredictiveModel.R`, `10-AppraisePredictionBounds.R`, `SamplingExtensionModel.R`, report text in `02_animalAnalysis.R`. Models for real data are now in `p_model_log_ratio.rds`; `p_model_signed.rds` is retired. Previous versions: `5-SensitivityTesting/archive/2026-12-24_proportional_error_model/`.
- Upper cap stays 6x (`upr_cap_mult`), floor = observed richness.
- Every simulated run now has an estimate (33 had none).

| Held-out simulations, all truths | fpF signed | fpF log | fpT signed | fpT log |
|---|---|---|---|---|
| Coverage | 90.4% | 89.9% | 87.3% | 88.0% |
| median abs. error, corrected | 0.174 | 0.189 | 0.213 | 0.204 |
| RMSE of log(corrected / true) | 0.373 | 0.333 | 0.653 | 0.441 |

- Real organisms (latest saved inputs, no rerun): `empirical_log_model_final.csv`. Mantodea 1,500 (788-1,500). Corrections > 6x remain for Mantodea (6.3x), finches (6.6x), other_hymenoptera (8.7x): their upper bound equals the estimate.
- `AmAni.run.R`: insects unfilled (ants_combined, bees_combined changed), birds filled; butterflies fits all three parameters, redo = TRUE. The rescored values above still use the OLD fill setting for ants, bees and birds.
- The recommendation in Addendum 1 not to rerun because of the birds was set aside: Dominic decided to ignore the bird tests.
