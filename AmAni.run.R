#run_animal_model notes based on simulation results
# run_animal_model(folder_name,
#                  data_file = sub("^.*?data/", "data/", full_path),
#                  useSamplingExtension = TRUE, #adds the linear model extension based on sampling parameter
#                  clean = FALSE,
#                  redo = FALSE,
#                  # Completeness floor applied upstream via cell subsetting,
#                  # so the model's own filters stay disabled.
#                  min_occurrences = 1,
#                  min_completeness = 0,
#                  min_richness = 1,
#                  estimateBounds=FALSE,
#                  simulate_ranges = FALSE,
#                  skipRawEndemism = TRUE,
#                  customOutputFolderPrefix = "p_",
#                  gammaErrorType = "narrow", #The alternative "full" propogates the error from the log-normal model downstream into two more simulations. "narrow" just takes the error ranges of linear model from the best estimate of the surrogate model. Although "full" is niavely more appropriate, simulations were done on a situation akin to "narrow" and it was accurate >80% of the time when fill_plants = TRUE.
#                  disable_outlier_filter = TRUE,
#                  customOutputFolderSuffix = paste0("_",toString(set),"_",floor_tag),
#                  fill_plants=FALSE, #1. fill_plants does seem to improve accuracy in simulation while fill_animals does not.
#                                     #This might be because the animals are much more poorly sampled than the plants (in the simulation, this is by design), and so the filled animal ranges are unreliable. 
#                                     #2. If you set fill_plants = TRUE and fill_animals = TRUE at the same, set fit_params = c("amplitude"). You're artificially forcing spatial extents to correlate between the datasets.
#                                     #3. If you are highly undersampling endemic sites and highly oversampling low endemism sites, then set fill_plants = TRUE. If you over sample high endemism sites (e.g., cloud forests), then fill_plants = TRUE will increase error.
#                  fill_animals=FALSE, #You might want to turn this on if you think you have very good sampling completeness in sites. Important: See above comments for fill_plants.
#                  fit_params = c("amplitude", "meanlog", "sdlog"),
#                  filter_plant_completeness = NULL
# )
# 
###Notes:
###
###Things to do soon:
### 9. Add option to remove morphotypes
### 23. DECIDE: use GBIF individualCount as abundance? Curated files count every individual, GBIF records count once. Suggested: not for birds or camera traps, where the counts are sightings...OUTLINED 2026-12-27, not coded: rules in 2-ModellingAnimals/notes/GBIF_filter_notes.md

### 
###Things to do later:

### 4. Incorporate new Peru Blattodea data

### 6. Consider options to speed up large range simulation (i.e., parallelizing the small species ranges individually first, and then breaking up inndividual large ranges across multple cores )....i noticed that moths parallelizes but flies didn't...so maybe this can be addressed
### 7. Implement plant-animal correlation maximizer, and auto-filter/autofiller options
### 8. separate fill-ranges from buffer ranges options
### 9. V2: machine learning and bayesian?
### 10. simulate taxonomic bias and incorporate fix?/quantify error: V2
### 11. Add future deforestation
### 12. Separate out BOLD data to include analysis of just barcode OTUs
### 13. Re-download the GBIF plant data without the ISSUE filter, then rerun everything that uses the plant data. The current download (19 March 2025, 10.15468/dl.8agw2a, key 0017480-250310093411724) unintentionally KEPT ONLY records carrying one of 11 GBIF issue flags (COORDINATE_ROUNDED, GEODETIC_DATUM_ASSUMED_WGS84, etc.), so records with none of them are missing. Same query on 2026-12-31: ~14.8M records without the flag condition vs ~11.1M with it (~25% missing, before cleaning). Also update the plant download paragraph in the manuscript Methods. (Added 2026-12-31)
#     Settings for the new download (checked against GBIF 2027-01-01):
#     - Issues: select NONE (ticking an issue keeps only records that have it). "Has geospatial issue" = false already removes every record with the four flags the script filters on.
#     - Occurrence status = Detected/Present. Untick LIVING_SPECIMEN only if the non-native filter need not count those records.
#     - Smaller polygon, covers the whole Amazon boundary by >= 0.3 degrees; ~5.9M records instead of ~14.8M:
#       POLYGON((-44.19 -2.33,-44.44 -1.72,-51.56 5.4,-60.17 8.96,-63.14 8.96,-74.95 4.07,-78.66 0.36,-80.0 -2.88,-80.0 -5.71,-77.48 -11.8,-71.61 -17.67,-64.06 -20.79,-63.65 -20.79,-54.83 -17.14,-46.79 -9.1,-44.19 -2.82,-44.19 -2.33))
#     - The smaller polygon can change the non-native species list (plantfiltering.R counts native/introduced tags over the whole download); compare the lists.
#     - Update the zip name in curatingRawPlantData.R and plantfiltering.R, and move the cached output/introduced_species.rds away, or the old list is reused.
### --- 14-23: reruns suggested by the manuscript V3.5 review, 2026-12-31. Details: ../V3.6_workfiles/review_findings.md. Do 13 and 14 first, since they change the input data ---
### 14. Re-download arachnids (dl.ytx52r) and Orthoptera (dl.wrqh38) without the COUNTRY filter, then rerun both. It kept only BR, CO, PE, EC, GF, PA, VE, BO, so Guyana and Suriname are missing.
### 15. DECIDE which Odonata run goes in the results, then regenerate figures, tables and totals. Now "Odonata-curated" (350 spp. before filtering; gamma 2,013-6,102). "Odonata-combined" has 782 spp. (2,422-8,666). Set in utils/pub_4_fig_gamma.R and pub_2_style.R.
### 16. Parasitoid ratio (PUB_SETTINGS$hymenoptera_ratios, mean 12.7): it divides estimated TOTAL parasitoids by DESCRIBED non-parasitoids, then multiplies PREDICTED TOTAL ants + bees. Use a total/total ratio, carry its range (6.7-17.9) into the interval, then regenerate totals, figures and the Hymenoptera extinction numbers.
### 17. Test (and if needed refit) the sampling-extension model on simulations passed through the same cell filters as the empirical data. It was trained only on unfiltered simulations. Report interval coverage by number of cells (unfilled plants: 68% at 8-15 cells, 80% at 16-30).
### 18. Rerun every taxon across a range of filter thresholds and show how gamma changes. Number of cells is the strongest term in the extension model, and the filter sets it.
### 19. Get the min/max for the all-taxa total by simulating across taxa. Summing each taxon's lower (or upper) bounds does not give an interval with known coverage. Also report the best estimate (sums to ~619,000).
### 20. New simulated truths that break the model's assumptions (e.g., animal-plant range-size offset varying across the Amazon), since current truths use the plant range sizes the surrogate assumes.
### 21. Extend ground-truthing to a well-known group with smaller ranges than birds. Bird tests (6-GroundTruthTesting/output/bird_test_results.csv; 3 shape parameters, unfilled plants, extension on, n = 198): median estimate 5.25x truth, minimum above truth in 90% of runs.
### 22. DECIDED 2027-01-01: include ALL past clearing (current RAISG layer = clearing dated 2000-2020 only), then rerun stages 3 and 4.
###     Source: MapBiomas Amazonia annual land cover maps (made by RAISG, 30 m, 1985 onward). Files: https://drive.google.com/drive/folders/1c-IC0e8G5paL0DLrlft9RqjyCylk9jbG (~0.7 GB per year; end in 2023, so probably Collection 6: confirm).
###     Cleared = human-use class in ANY of 1985, 1990, ..., 2020 (the 2020 map alone counts regrown forest as forest). Collection 6 codes: 9, 14, 15, 18, 21, 24, 25, 30, 35.
###     Clip to amazon_sensulatissimo_gmm_v1.shp. About 8% of the current layer lies outside it: ~417,000 km2 inside = 5.6% of the study area, not 6.1% (sampled estimate).
###     Patch windows are 4000 x 4000 cells (~120 km). Old + new clearing may join into patches larger than that: test on Rondonia first.
###     Then replace the hard-coded 454509.4 (4-ExtModeller/scripts/01_simulate_neutral.R and 02_simulate_clustered.R), recompute the % cleared, and simulate that % instead of doubling the results.
### 23. Extinction sensitivity to the share of single-cell species (some are probably under-recorded, not true endemics) and to the rule that partly cleared cells can lose the whole population.
### --- 24-26: from Dominic's comments in manuscript V3.6, 2026-12-31 ---
### 24. On the next rerun, loosen the cell filters (min. Chao1 completeness) for most organisms.
### 25. Rerun dung beetles (dungb_combined) without the maximum richness cutoff (79 species).
### 26. Fig. SIM_REALISTIC (5-SensitivityTesting/scripts/8-PlotSignificantEffects.R): rename treatments to match the manuscript (S.C1-3, S.Bu1-4, S.Be1-3), and label each point in the true endemism and true richness panels with its dataset name.




# AmAni.run.R — Run the full pipeline for each organism
source("AmAni.manager.R")
coresNow<-55


#----Initialize some toy data (based on cockroach occurences) for troubleshooting (if needed)
#
# data_file <- "data/DarwinCoreAnimalOccurences.8-1-2026.xlsx"
# fill_plants <- FALSE
# fill_animals <- FALSE
# redo <- FALSE
# min_occurrences <- 50
# min_completeness <- 0.2
# min_richness <- 50
# max_richness <- 200
# fit_params <- c("amplitude", "meanlog","sdlog" )
#
#
#
#


# --- Cockroaches (Madre de Dios) ---
# Curated dataset — no cell filtering needed (min_occurrences = 0 disables it)
# fit_params controls which log-normal parameters are estimated from the animal
# MDD data when scaling the plant spatial extent distribution:
#   c("amplitude")                      — default (current behaviour, amplitude only)
#   c("amplitude", "meanlog")           — also shift location (range sizes)
#   c("amplitude", "meanlog", "sdlog")  — fit all three (location + spread)
check_status("cockroaches")
run_animal_model("cockroaches", clean = FALSE, 
                 min_occurrences = 1, 
                 min_completeness = 0, 
                 min_richness = 1,
                 fill_plants = FALSE,
                 fill_animals = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 redo = FALSE,
                 data_file = "data/cockroaches_curated/cockroaches_curated.csv",
                 fix_taxon_names = FALSE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 skipRawEndemism = FALSE,
                 disable_outlier_filter = TRUE,
                 fit_params = c("amplitude", "meanlog","sdlog" ))
print("=== Completed run_animal_model: cockroaches ===")


# --- Cockroaches, all South America (GBIF) ---
# Very sparse GBIF data (267 spp, ~5k records). Auto filter likely triggers
# the safety guard (< 30 cells), so filtering is effectively skipped.
# check_status("allRoaches")
# run_animal_model("allRoaches", clean = TRUE, redo = FALSE,
#                  min_occurrences = "auto", min_completeness = "auto",
#                  min_richness = 15,
#                  redo = FALSE,
#                  data_file = "data/cockroaches all s america/0011428-250402121839773.csv")
# run_extinction_model("allRoaches")

# --- Butterflies (Curated and GBIF combined) ---
# Curated dataset — no cell filtering needed (min_occurrences = 0 disables it)
# fit_params controls which log-normal parameters are estimated from the animal
#  c("amplitude")                      — default (current behaviour, amplitude only)
#   c("amplitude", "meanlog")           — also shift location (range sizes)
#   c("amplitude", "meanlog", "sdlog")  — fit all three (location + spread)





# --- Odonata (GBIF) ---
source("AmAni.manager.R")
check_status("odonata")
run_animal_model("odonata", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod = "Chao1",
                 min_completeness = 0.6,
                 min_occurrences=4,
                 min_richness=20,
                 max_richness=135,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 fix_taxon_names = FALSE,
                 simulate_ranges = "SkipUpper",
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 gammaErrorType = "narrow",

                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/odonata/0059398-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: odonata ===")

# --- Odonata (Curated) ---
check_status("odonata-curated")
run_animal_model("odonata-curated", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                  completenessMethod ="Chao1",
                  completenessStandIn = TRUE,
                 min_completeness = 0.65,
                 min_occurrences=5,
                 min_richness=21,
                 max_richness=135,
                 disable_outlier_filter=TRUE,
                 fill_plants = FALSE,
                 fill_animals = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 skipRawEndemism = FALSE,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/odonata_curated/allCombined_CuratedOccurences_corrected.csv")
print("=== Completed run_animal_model: odonata-curated ===")

# --- Odonata (COMBINED) ---
check_status("odonata-combined")
run_animal_model("odonata-combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.7,
                 min_occurrences=5,
                 min_richness=21,
                 max_richness=135,
                 fill_plants = FALSE,
                 fill_animals = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 disable_outlier_filter=TRUE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 skipRawEndemism = FALSE,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 
                 fix_taxon_names = FALSE,
                 # Curated + GBIF, combined at run time (2026-12-26) so each record is labelled
                 # with its source and GBIF records are dropped where the curated data has the species.
                 data_file = "data/odonata_curated/allCombined_CuratedOccurences_corrected.csv",
                 secondary_data_file = "data/odonata/0059398-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: odonata-combined ===")

# # --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Hemiptera (GBIF) ---
check_status("hemiptera")
run_animal_model("hemiptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.35,
                 min_occurrences=5,
                 min_richness=30,
                 
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 fill_animals = FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/hemiptera/0059425-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: hemiptera ===")


# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# --- Lepidoptera (GBIF) ---
check_status("lepidoptera")
run_animal_model("lepidoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.6,
                 min_occurrences=5,
                 min_richness=50,
                 
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/lepidoptera/0060839-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: lepidoptera ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# --- Lepidoptera combined no butterflies (GBIF+curated) ---
check_status("moths")
run_animal_model("moths", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.35,
                 min_occurrences=30,
                 min_richness=40,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/Leps_combo_final/moths_combined_dedup.csv")
print("=== Completed run_animal_model: lepidoptera ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# --- Butterflies (GBIF) ---
check_status("butterflies")
run_animal_model("butterflies", clean = FALSE, redo = TRUE,
                 
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.55,
                 min_occurrences=5,
                 min_richness=100,
                 
                 fill_plants = FALSE,
                 fit_params = c("amplitude","meanlog","sdlog"),  # all three: the sampling extension needs them
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 # 2026-12-23: butterfly-family download (10.15468/dl.pnxxr4). The file used
                 # before (0059395) is all Lepidoptera. Re-run with redo = TRUE.
                 data_file = "data/butterflies/0078048-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: butterflies ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

check_status("butterfl-curated")
run_animal_model("butterfl-curated", clean = FALSE,
                 # Curated + GBIF, combined at run time (2026-12-26) so each record is labelled
                 # with its source and GBIF records are dropped where the curated data has the species.
                 data_file = "data/butterfl-curated/combinedCuratedOccur_cleaned_taxaFixed.csv",
                 secondary_data_file = "data/butterflies/0078048-260226173443078_cleaned_taxaFixed.csv",
                 
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.55,
                 min_occurrences=5,
                 min_richness=200,
                 max_richness=2000,
                 
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" )
)
print("=== Completed run_animal_model: butterfl-curated ===")


# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# --- Beetles (GBIF) ---
check_status("beetles")
run_animal_model("beetles", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.35,
                 min_occurrences=5,
                 min_richness=100,
                 
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 
                 data_file = "data/beetle data/0011381-250402121839773_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: beetles ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- DungBeetles (GBIF) ---
check_status("DungBeetles")
run_animal_model("DungBeetles", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.65,
                 min_occurrences=5,
                 min_richness=20, # 2026-12-27: was 30, set for all scarabs; only ~8 cells pass at 30 now that the file is dung beetles only
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb/0065336-260226173443078_cleaned_taxaFixed_dungBeetlesOnly.csv")
print("=== Completed run_animal_model: DungBeetles ===")



# --- DungBeetles (combined) ---
check_status("dungb_combined")
run_animal_model("dungb_combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.75,
                 min_occurrences=20,
                 min_richness=20,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_combined.csv")
print("=== Completed run_animal_model: DungBeetles COMBINED ===")


# --- DungBeetles (curated only) ---
check_status("dungb_curated")
run_animal_model("dungb_curated", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.65,
                 min_occurrences=20,
                 min_richness=20,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_curated_morphotypes.csv")
print("=== Completed run_animal_model: DungBeetles curated with morphotypes ===")

# --- DungBeetles (curated only - no morphotypes) ---
check_status("dungb_curated2")
run_animal_model("dungb_curated2", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.35,
                 min_occurrences=20,
                 min_richness=10,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_curated_no_morphotypes.csv")
print("=== Completed run_animal_model: DungBeetles curated with morphotypes ===")

# --- Hymenoptera (GBIF) ---
check_status("hymenoptera")
run_animal_model("hymenoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1, ACE",
                 min_completeness = 0.3,
                 min_occurrences=100,
                 min_richness=100,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/hymenoptera/0060837-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: hymenoptera ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Hymenoptera (GBIF-noBees) ---
check_status("other_hymenoptera")
run_animal_model("other_hymenoptera", clean = FALSE, redo = FALSE, 
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.15,
                 min_occurrences=30,
                 min_richness=60,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/hymenoptera/0060837-260226173443078_noAntsNoBees_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: hymenoptera ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# --- Bees (GBIF) ---
check_status("bees")
run_animal_model("bees", clean = FALSE, redo = FALSE,
                 fill_plants = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.55,
                 min_occurrences=40,
                 min_richness=25,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/bees/0059409-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: bees ===")



# --- Flies (GBIF, zip) ---
# ###NOTE: these parameters result in a severe underestimate of diptera richness
# check_status("flies")
# run_animal_model("flies", clean = FALSE, redo = FALSE,
#                   = "balanced",
#                  completenessMethod ="Chao1",
#                  min_completeness = 0.0,
#                  min_richness = 1,
#                  
#                  fill_plants = FALSE,
#                  useSamplingExtension=TRUE,
#                  gammaErrorType = "narrow",
#                  fill_animals = FALSE,
#                  fix_taxon_names = FALSE,
#                  simulateNCores=coresNow,
#                  disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
#                  fit_params = c("amplitude", "meanlog","sdlog" ),
#                  data_file = "data/flies/0060830-260226173443078_cleaned_taxaFixed.csv")
# print("=== Completed run_animal_model: flies ===")


check_status("flies")
run_animal_model("flies", clean = FALSE, redo = FALSE, 
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.15,
                 min_occurrences=5,
                 min_richness=30,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/flies/0060830-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: flies ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- termites (GBIF, zip) ---
check_status("termites")
run_animal_model("termites", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.5,
                 min_occurrences = 20,
                 min_richness = 10,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/termites/0008738-260921141020460_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: termites ===")

# --- MANTODEA (GBIF, zip) ---
check_status("Mantodea")
run_animal_model("Mantodea", clean = FALSE, redo = FALSE,
                 animalFilterType = "strict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.25,
                 min_occurrences = 11,
                 min_richness = 5,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE, # names are already fixed in the _taxaFixed file
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/Mantodea/0006411-260928105237408_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: mantodea ===")


# --- MIRIDAE (GBIF, zip) --- <<This data is too sparse to be meaningful. I am skipping it.
# check_status("Miridae")
# run_animal_model("Miridae", clean = TRUE, redo = FALSE,
#                  animalFilterType = "balanced",
#                  completenessMethod ="Chao1",
#                  min_completeness = 0.4,
#                  fill_plants = TRUE,
#                  useSamplingExtension=TRUE,
#                  gammaErrorType = "narrow",
#                  fill_animals = FALSE,
#                  fix_taxon_names = TRUE,
#                  simulateNCores=coresNow,
#                  disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
#                  fit_params = c("amplitude", "meanlog","sdlog" ),
#                  data_file = "data/Miridae/0008207-260928105237408.zip")
# print("=== Completed run_animal_model: miridae ===")

# --- Arachnids (GBIF, zip) --- 
check_status("arachnids")
run_animal_model("arachnids", clean = FALSE, redo = FALSE,
                 animalFilterType = "balanced",
                 completenessMethod ="Chao1",
                 min_completeness = 0.55,
                 min_richness = 50,
                 min_occurrences = 100,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/arachnids/0030585-261214114630708_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: Arachnids ===")

# --- Orthoptera (GBIF, zip) --- 
check_status("Orthoptera")
run_animal_model("Orthoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.5,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/Orthoptera/0013192-261118162104854_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: Orthoptera ===")

# # --- Ants curated (GBIF, zip) ---
# check_status("ants_curated")
# run_animal_model("ants_curated", clean = FALSE, redo = FALSE,
#                  animalFilterType = "extraStrict",
#                  completenessMethod ="Chao1",
#                  min_completeness = 0.6,
#                  min_occurrences = 50,
#                  min_richness = 80,
#                  fill_plants = TRUE,
#                  useSamplingExtension=TRUE,
#                  gammaErrorType = "narrow",
#                  fill_animals = FALSE,
#                  fix_taxon_names = FALSE,
#                  simulateNCores=coresNow,
#                  disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
#                  fit_params = c("amplitude", "meanlog","sdlog" ),
#                  data_file = "data/ants_curated/dbFG_JeromeOrivel.csv")
# print("=== Completed run_animal_model: ants ===")

### TODO (2026-11-25): RERUN ants_combined and bees_combined.
### The GBIF TAXREF "ICOM" territory checklists (PatriNat/INPN) put every species
### reported for French Guiana on one point near Saul (3.92, -53.24): ~670 ant
### and ~225 bee species in a single grid cell (the ant richness outlier).
### data/ants_curated/curating data.R and data/bees_curated/curating data.R now pass
### their GBIF records through clean_gbif() (same filters as the other GBIF datasets;
### the 10 km uncertainty filter removes these). Both CSVs were regenerated 2026-11-25:
### GBIF ant records 234,560 -> 82,635 and bee records 340,754 -> 72,821, mostly from
### clean_gbif() removing exact species-location duplicates. Previous CSVs are in
### archive/ants_bees_pre_cleanGBIF_20261125/. Still to do:
###   1. Re-run run_animal_model() for ants_combined and bees_combined below.
###   2. Re-run run_extinction_model() and summarize_organism() for both.
# --- Ants combined (GBIF, zip) ---
check_status("ants_combined")
run_animal_model("ants_combined", clean = FALSE, redo = FALSE,
                 fill_plants = FALSE, # unfilled for all insects, filled for birds (2026-12-24)
                 animalFilterType = "extraStrict", # 2026-12-03: was "strict"; extraStrict applies the filter even if < 30 cells remain
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.7,
                 min_richness = 75, # 2026-12-03: was 80
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/ants_curated/ants_combined.csv")
print("=== Completed run_animal_model: ants ===")


# --- bees combined (GBIF, zip) ---
check_status("bees_combined")
run_animal_model("bees_combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 min_completeness = 0.55,
                 min_occurrences = 40,
                 min_richness = 25,
                 fill_plants = FALSE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter = TRUE, #I am going to shut this off for the diverse and under observed groups
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/bees_curated/bees_combined.csv")
print("=== Completed run_animal_model: ants ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Mammals (GBIF, zip) ---
check_status("mammals")
run_animal_model("mammals", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.8,
                 min_occurrences = 100,
                 
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 disable_outlier_filter=FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/mammals/0063424-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: mammals ===")

# --- Frogs (GBIF) ---
check_status("frogs")
run_animal_model("frogs", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.80,
                 min_occurrences = 100,
                 
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 disable_outlier_filter=FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/frogs/0059434-260226173443078_cleaned_taxaFixed.csv")

print("=== Completed run_animal_model: frogs ===")

# --- Tyrannidae (GBIF, zip) --- ##flycatchers
check_status("tyrannidae")
run_animal_model("tyrannidae", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.60,
                 min_occurrences = 45,
                 
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 disable_outlier_filter = FALSE,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/tyrannidae/0063441-260226173443078_cleaned_taxaFixed.csv")


print("=== Completed run_animal_model: tyrannidae ===")

# --- Antbirds (GBIF) ---
check_status("antbirds") 
###NOTE: The below parameters result in a 0.98 gamma expansion ratio, so the
###model almost perfectly predicts the actual ant bird richness. however, there
###are 199 cells in the model so i want to see what happens when we increase the
###completeness of the cells that contribute to the model.

# run_animal_model("antbirds", clean = TRUE, redo = FALSE,
#                  min_occurrences = "auto", min_completeness = "auto",
#                  min_richness = 1,
#                  filter_plant_completeness = 0.60,
#                  data_file = "data/antbirds/0000507-250424135625364.csv")

###NOTE: These parameters resulted in much higher estimates of ant-bird diversity
# run_animal_model("antbirds", clean = TRUE, redo = FALSE,
#                  min_occurrences = 300, min_completeness = 0.9,
#                  min_richness = 1,
#                  filter_plant_completeness = 0.80,
#                  data_file = "data/antbirds/0000507-250424135625364.csv")


run_animal_model("antbirds", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.65,
                 min_occurrences = 50,
                 
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/antbirds/0000507-250424135625364_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: antbirds ===")



# --- Finches (GBIF) ---
check_status("finches")
run_animal_model("finches", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0,
                 min_occurrences = 15,
                 min_richness = 5,
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 disable_outlier_filter=FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/finches/0011407-250402121839773_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: finches ===")


# --- All birds from range maps (BirdLife/HBW BOTW 2026.2) --- VALIDATION BENCHMARK
# Stand-in occurrences: one record per species per grid cell, placed at the cell
# centre (2-ModellingAnimals/data/allBirds_fromRanges/makeBirdRangeCSV.R, built from
# birdRangesToGrid.R output). Range maps are near-complete, so this run tests how
# well the model recovers a "known" bird fauna (~2,400 spp in the Amazon).
# Cleaning and cell filtering are OFF: every record is a single occurrence, so the
# completeness filters (Chao1/ACE, min_occurrences, outlier cutoff) are meaningless.
# min_occurrences = 0 disables cell filtering entirely.
# useSamplingExtension = FALSE: the extension corrects for incomplete sampling
# using per-cell completeness, which is undefined for one-record-per-cell data.
check_status("birds_ranges")
run_animal_model("birds_ranges", clean = FALSE, redo = FALSE,
                 min_occurrences = 0,
                 min_completeness = 0,
                 disable_outlier_filter = TRUE,
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 fill_animals = FALSE,
                 useSamplingExtension = FALSE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores = coresNow,
                 simulateParallel = TRUE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/allBirds_fromRanges/birdRange_standin_points.csv")
print("=== Completed run_animal_model: birds_ranges ===")

# --- Bird range-map subsets matching the GBIF bird runs --- VALIDATION BENCHMARKS
# Same stand-in data and settings as birds_ranges, split by taxon
# (data/allBirds_fromRanges/birdTaxonSubsets.R): family from the GBIF backbone,
# plus any species whose genus occurs in that group's GBIF download.
# Species are in GBIF backbone names (*_gbifNames.csv): BirdLife species that GBIF
# lumps are merged, so both sides of the comparison share one taxonomy.
#   antbirds_ranges   — Thamnophilidae: 172 spp (175 BirdLife)        vs "antbirds"
#   finches_ranges    — Fringillidae: 25 spp                          vs "finches"
#   tyrannidae_ranges — Tyrannidae + 5 Onychorhynchidae: 310 spp      vs "tyrannidae"
#                       (316 BirdLife; Myiobius, Onychorhynchus, Terenotriccus
#                       were downloaded from GBIF as Tyrannidae)
# Cross-check of names against the GBIF runs: output/bird_taxon_subsets_report.txt
for (bird_group in c("antbirds", "finches", "tyrannidae")) {
  organism_name <- paste0(bird_group, "_ranges")
  check_status(organism_name)
  run_animal_model(organism_name, clean = FALSE, redo = FALSE,
                   min_occurrences = 0,
                   disable_outlier_filter = TRUE,
                   fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                   fill_animals = FALSE,
                   useSamplingExtension = FALSE,
                   gammaErrorType = "narrow",
                   fix_taxon_names = FALSE,
                   simulateNCores = coresNow,
                   simulateParallel = TRUE,
                   simulate_ranges = "SkipUpper",
                   fit_params = c("amplitude", "meanlog","sdlog" ),
                   data_file = paste0("data/allBirds_fromRanges/birdRange_standin_points_", bird_group, "_gbifNames.csv"))
  print(paste0("=== Completed run_animal_model: ", organism_name, " ==="))
}



# --- Squamata (squamata) ---
check_status("squamata")
run_animal_model("squamata", clean = FALSE, redo = FALSE,
                 animalFilterType = "extraStrict",
                 completenessMethod ="Chao1",
                 min_completeness = 0.80,
                 min_occurrences = 100,
                 
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/squamates/0063428-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: squamata ===")



# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


###run_extinction_model for each organism####

run_extinction_model("cockroaches")
run_extinction_model("butterfl-curated")
run_extinction_model("odonata")
run_extinction_model("odonata-combined")
run_extinction_model("odonata-curated")
run_extinction_model("hemiptera")
run_extinction_model("birds_ranges")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

#run_extinction_model("lepidoptera")
#run_extinction_model("butterflies")
run_extinction_model("beetles")
run_extinction_model("DungBeetles")
run_extinction_model("other_hymenoptera")
run_extinction_model("bees")
run_extinction_model("moths")

run_extinction_model("termites")
run_extinction_model("Mantodea")
#run_extinction_model("Miridae")
#run_extinction_model("ants_curated")
run_extinction_model("ants_combined")
run_extinction_model("bees_combined")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

run_extinction_model("frogs")
run_extinction_model("tyrannidae")
run_extinction_model("antbirds")
run_extinction_model("finches")
run_extinction_model("mammals")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

run_extinction_model("squamata")
run_extinction_model("flies")

run_extinction_model("arachnids")
run_extinction_model("Orthoptera")
run_extinction_model("dungb_combined")
run_extinction_model("dungb_curated")
run_extinction_model("dungb_curated2")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# =============================================================================
# IUCN threat classification (based on range reduction from extinction model)
# =============================================================================
source("4-ExtModeller/scripts/utils/iucn_threat_classification.R")

extinction_model_organisms <- c(
  "butterfl-curated", "odonata", "odonata-combined", "odonata-curated",
  "hemiptera", "moths", "butterflies", "beetles", "DungBeetles",
  "hymenoptera", "bees_combined", "flies", "frogs", "tyrannidae", "antbirds",
  "finches", "mammals", "cockroaches", "squamata", "termites", "Mantodea",
  "arachnids", "Orthoptera",
  "dungb_combined", "dungb_curated", "dungb_curated2", "birds_ranges"
)

for (organism in extinction_model_organisms) {
  dirs <- organism_dirs(organism)
  thresholds_path <- file.path(dirs$extinction_model, "summary_range_reduction_thresholds.csv")

  if (!file.exists(thresholds_path)) {
    message("Skipping IUCN classification for '", organism, "' — file not found: ", thresholds_path)
    next
  }

  message("Classifying IUCN threat categories for: ", organism)
  iucn_result <- compute_iucn_category_counts(dirs$extinction_model)
  plot_iucn_threat(
    iucn_result,
    output_dir = dirs$extinction_model,
    filename_prefix = paste0(organism, "_iucn_threat_classification"),
    organism_label = organism
  )
}



# --- Plant verification ---
# Runs the full pipeline on plant data as a sanity check.
# Gamma richness should approximate the known plant richness.
# run_plant_model()
# 
#run_extinction_model("plants")

# =============================================================================
# Shape-shifted re-runs (fit_params examples)
# =============================================================================
# Re-run specific organisms with shape-shifting to compare against the
# default amplitude-only scaling. These estimate meanlog and/or sdlog from
# the animal MDD data (maximum likelihood) and redraw the plant range-size
# distribution from the shifted log-normal.
#
# Amplitude + location shift (range sizes shifted to match animal):
# run_animal_model("butterflies", clean = TRUE, redo = FALSE,
#                  min_occurrences = "auto", min_completeness = "auto",
#                  min_richness = 800, disable_outlier_filter = TRUE,
#                  filter_plant_completeness = 0.60,
#                  data_file = "data/butterflies/0059395-260226173443078.csv",
#                  fit_params = c("amplitude", "meanlog"))
#
# All three parameters (location + spread + amplitude):
# run_animal_model("beetles", clean = TRUE, redo = FALSE,
#                  min_occurrences = "auto", min_completeness = "auto",
#                  min_richness = 25, filter_plant_completeness = 0.60,
#                  data_file = "data/beetle data/0011381-250402121839773.csv",
#                  fit_params = c("amplitude", "meanlog", "sdlog"))


# =============================================================================
# Summaries
# =============================================================================
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
source("AmAni.summarize.R")


# 
# hyperdiverse group summaries
summarize_all(include = c("butterflies", "butterfl-curated", "lepidoptera", "beetles", "DungBeetles", "hymenoptera", "flies", "hemiptera"))

# mesodiverse insect  summaries
summarize_all(include = c("odonata","odonata-curated", "odonata-combined",  "cockroaches", "allRoaches", "bees"))

# verebrate  summaries
summarize_all(include = c("squamata","frogs", "mammals", "tyrannidae", "finches", "antbirds"))

# Individual organisms
summarize_organism("cockroaches")

summarize_organism("butterfl-curated")
summarize_organism("odonata")
summarize_organism("odonata-combined")
summarize_organism("odonata-curated")

summarize_organism("termites")
summarize_organism("Mantodea")
#
#summarize_organism("Miridae")
#summarize_organism("ants_curated")   # no ants_curated models are run, so there is nothing to summarize
summarize_organism("ants_combined")
summarize_organism("bees_combined")

summarize_organism("hemiptera")
summarize_organism("lepidoptera")
summarize_organism("moths")


summarize_organism("butterflies")
summarize_organism("beetles")
summarize_organism("DungBeetles")
#summarize_organism("hymenoptera")
summarize_organism("other_hymenoptera")

#summarize_organism("bees")
summarize_organism("flies")
summarize_organism("frogs")
summarize_organism("birds_ranges")
summarize_organism("tyrannidae")
summarize_organism("antbirds")
summarize_organism("finches")
summarize_organism("mammals")
summarize_organism("squamata")
summarize_organism("arachnids")
summarize_organism("Orthoptera")
summarize_organism("dungb_combined")
summarize_organism("dungb_curated")
summarize_organism("dungb_curated2")
# Publication figures (Figures 1-3): PDF + PNG (composite Figures 1 and 3 also SVG)
# in output/publication_figures/
make_publication_figures()
# make_publication_figures(figures = "fig3")   # just one figure

# Spatial extent overlap comparison (5 smallest animal extents)
 plot_spatial_extent_overlap()
# plot_spatial_extent_overlap(group = "insects")

 # Full cross-organism summary
 summarize_all()
 
 
 # Group summaries (insects only, vertebrates only, etc.)
 summarize_all(results_name = "insects", group = "insects")
 summarize_all(results_name = "vertebrates",group = "vertebrates")
 summarize_all(results_name = "comparisons",group = "comparisons")
 summarize_all(include = c("butterflies", "butterfl-curated", "odonata", "odonata-curated", "odonata-combined"))
 
 
# Workflow compilation diagram
# compile_workflow_diagram("butterflies")
# compile_workflow_diagram("cockroaches")


