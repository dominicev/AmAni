# AmAni

Estimating Amazonian animal species richness and extinction/IUCN vulnerability from plant occurrence data and simulations.

<!-- TODO: Overview, Installation, Pipeline stages (0–5), Usage, Citation -->

---

## FAQ

### Big picture

**Why use plants to predict biodiversity patterns for organisms that don't interact directly with plants?**
Biodiversity patterns of all organisms should correlate at large spatial scales. Organisms that interact should correlate more strongly, and well-sampled organisms make the shape of the correlation easier to identify. Plants come closest to meeting both criteria for all animals. Using "all animals minus one" to predict the missing group is another option, but is not planned in the near future.

**How are regional disappearance, global extinction, and simulated threat categories distinguished? Which IUCN criteria, time windows, and habitat-loss assumptions are used?**
IUCN categories are evaluated **only on simulated data**. No information from real Red List or IUCN-assessed species is used, only the IUCN criteria applied to simulated species.

- Criterion **A** (population reduction) is used to assign species to categories, with the percentage of a species' occupied grid cells lost standing in for population reduction ([IUCN summary sheet](https://nc.iucnredlist.org/redlist/content/attachment_files/summary_sheet_en_web.pdf)). The cutoffs are ≥90% (CR/EX, including complete loss), ≥70% (EN) and ≥50% (VU), which are the A1 thresholds; species below 50% are NT/LC. The 70% count is interpolated between the 50% and 75% counts in results made before 2026-12-27, and counted directly since. The 30% and 80% losses are also counted, so criterion A2 (80/50/30%) can be applied later without rerunning.
- Estimates of extinct, endangered and threatened species reflect **past deforestation only**; interactions between habitat loss and other factors are not considered.
- Assumptions: (a) 100% of animals are lost from any deforested area; (b) all animals are equally affected; (c) all deforestation is equivalent; (d) no area is more or less likely to be deforested.
- These assumptions likely *overestimate* extinction (especially (d)). At large scale, however, the estimate is expected to be an *underestimate*, since all pressures combined (invasive species, climate change, light pollution, etc.) would drive more extinction than deforestation alone. The aim is a conservative estimate.

**Most identifications are to genus, not species. Do you need analyses at both levels?**
A genus-level analysis could be valuable from a broad perspective. It may be added as an additional way of estimating total Amazonian richness.

**Can this identify the highest-diversity areas in the region, e.g. to produce a ranked conservation list?**
No. Any high-diversity areas the model identifies simply correspond to high-diversity *plant* habitats. Whatever sites or regions have the highest plant diversity/endemism are the same areas the predictions will highlight. This is a built-in assumption of the models.

**Has the model been validated by withholding regions or river basins, or by estimating richness for small, well-inventoried regions?**
Not yet, but it is a good idea and feasible with some effort. If there is an area where the total diversity of an animal group is well established, it can be used for validation.

**Which organism can be used to ground-truth the model?**
- **Butterflies**: hoped to combine endemism and strong sampling, but they are so diverse that they are not suitable.
- **Birds**: endemism may not be high enough, though this could be worth verifying.
- **Odonata**: currently considered the best option, with among the best sampling across the Amazon. Caveat: strong taxonomic bias, and damselflies are undersampled.

### Model parameters and filtering

**Estimates depend on sampling, dispersal range, and endemicity. Are these accounted for?**
Mostly. Endemicity is estimated from the data and is core to the prediction. Sampling strength is handled through the filtering parameters and the linear extension model. Simulations show lack of sampling is the major source of error. Dispersal strength is **not** directly accounted for.

**Is filtering out cells a good idea? If only 10 of 1000 cells are used, how can estimates be good? Are those cells representative?**
Simulations show accuracy is most affected by the *proportion of species sampled* and much less by the *number of sites*. Fewer sites do reduce accuracy, especially when sites have very low true endemism. Strong clustering of sites also hurts (mainly precision, somewhat accuracy). So capturing biogeographic variation matters less than retaining well-sampled sites with high endemism (of both plants and animals).

**Was the effect of filtering thresholds examined?**
Yes, but it is hard to say which level is best. An automatic threshold that maximizes the plant–animal richness correlation was considered, but could select cells undersampled in both groups and create an artificial correlation. Simulations showed that filtering cells did not meaningfully affect accuracy.

**How is sampling completeness calculated from heterogeneous records, and how are duplicates handled?**
- *Completeness*: Chao1 (local) and Chao2 (global) estimators. ACE and Good-Turing sample coverage were also tested but performed poorly and failed to retain truly well-sampled cells.
- *Duplicates (GBIF)*: a record is removed only if **all** of its specimen information (name, position, date, collector, catalogue number, …) is identical to another record's. GBIF's record IDs and publishing details (dataset, licence, issue flags) are ignored, because the same specimen is often published in two datasets. A catalogue number that appears for the same species and position in more than one dataset is also counted once, even if other details are written differently. Otherwise, if anything differs, the record is retained, so repeated specimens from one place count towards abundance. For plants, duplicate herbarium sheets (same species, place, date and collecting number) count as one collection. (Until 2026-12-26, one record was kept per taxon and position.)
- *Duplicates (curated datasets)*: every record is kept, and specimen counts are expanded to one row per specimen.
- *Curated + GBIF combined*: where the curated data has a species in a grid cell, GBIF records of that species in that cell are dropped, so specimens are not counted twice. GBIF records elsewhere are kept.
- *Sites without abundance data*: checklists record each species once, which makes Chao1 far too low. In curated runs (`completenessStandIn = TRUE`) these sites take the completeness of the five most similar sites in the same dataset (similar richness, favouring nearby), unless their own estimate is higher. Each run lists them in `completeness_standins_*.csv`. They are left out of the completeness predictors of the sampling extension model.

**How are synonyms and morphospecies harmonized, and how are overlapping GBIF and curated records handled?**
Morphospecies are a key issue: names aren't comparable across research groups, yet they account for a large share of records because most species are undescribed. For this reason GBIF-only, GBIF + curated, and curated-only inputs are compared, and the best choice differs by taxon. For ants, for example, occurrence data from multiple researchers were combined, morphotype designations were kept specific to the person/group that curated them, and it was assumed that no morphotypes overlap between groups. If that assumption is mostly true, results should be fairly robust.

**What is the justification for the maximum richness threshold?**
It was designed to exclude unrealistically diverse cells (e.g. bad GBIF data). Threshold values came from a survey of participants' opinions on the "maximum richness of a well-sampled Amazonian site". In practice the filter is rarely needed and was not used most of the time.

**Can the retained-cell locations, sampling characteristics, and reasons for exclusion be shared?**
Yes. These are now output as part of each organism's summary report.

**Is the plant–animal relationship stable when each retained cell is removed in turn?**
Not tested cell-by-cell, but the relationship does change noticeably with which and how many cells are retained. A jack-knife style test could be useful but is not currently planned.

**Was the sampling-extension model evaluated on simulations independent of those used for fitting? How are final richness intervals calculated and constrained?**
The sampling-extension model was fit on all simulations but tested only on the more realistic simulated datasets (poor sampling across multiple axes). Refitting on a wider range of input parameters is planned, though maybe not immediately. Final intervals start from 95% confidence intervals of the linear model, which were often unrealistically wide, so two constraints are applied:
1. The lower bound can never be below the gamma richness predicted by the surrogate model (a bug in this constraint has been identified and will be fixed).
2. When filling plant ranges, the upper bound is capped at 6× the surrogate-predicted gamma richness, or at the best estimate itself if that is higher (a conservative limit given the simulations).

**Does weighting simulated animal distributions by plant occurrence counts introduce botanical sampling-effort bias? Were alternative weights or freshwater predictors tested?**
Yes, it does introduce that bias, and alternatives have not been tested. There is hesitation to add predictors specific to individual animal groups, and uncertain value in doing so: range shape and location only inform the extinction estimator, which treats deforestation as random in space. Range shape does affect how many species go extinct, but not by much.

**Are species recorded in only one retained cell treated as range-restricted? How is true restriction distinguished from incomplete knowledge?**
Yes, they are treated as restricted; there is no way to extrapolate a range from a single locality. Buffering ranges (adding adjacent cells) and filling ranges (interpolating within a convex hull) were both tested in simulations, and neither improved accuracy or precision.
