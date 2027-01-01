# AmAni.run_All.R — DRAFT (2027-01-01): the AmAni.run.R workflow with all animal-cell filtering off
#
# Same organisms, data files and model settings as AmAni.run.R, except:
#   - animalFilterType = "NONE" in every run_animal_model() call: no completeness,
#     occurrence, richness or outlier filtering, so every cell and record is kept.
#     The min_* / max_richness / disable_outlier_filter arguments are dropped
#     because "NONE" ignores them.
#   - completenessStandIn = TRUE is kept where AmAni.run.R has it. Under "NONE" it
#     replaces no values; it only flags sites without abundance data so the
#     sampling extension model leaves them out of its completeness predictors.
#   - clean = FALSE and fix_taxon_names = FALSE everywhere (inputs are the
#     *_cleaned_taxaFixed / curated files, as in AmAni.run.R).
#   - customOutputFolderSuffix = "_All": results go to output/<organism>_All/.
#     The extinction model, IUCN classification and summaries below are called
#     with "<organism>_All", which is how they find the unfiltered results.
#   - redo = TRUE only on the first unfilled-plant run (cockroaches) and the first
#     filled-plant run (tyrannidae). redo rebuilds the plant richness cache and
#     the frontier weights, which are shared across organisms and stored
#     separately for filled and unfilled plants. Neither depends on the animal
#     filter, so every other run has redo = FALSE.
#
# Filtered results in output/<organism>/ are not touched.

source("AmAni.manager.R")
coresNow<-55


# =============================================================================
# Animal models (Stage 2), unfiltered
# =============================================================================

# --- Cockroaches (Madre de Dios) ---
# redo = TRUE: first unfilled-plant run, rebuilds the shared unfilled-plant caches
check_status("cockroaches_All")
run_animal_model("cockroaches", clean = FALSE, redo = TRUE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 fill_plants = FALSE,
                 fill_animals = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 data_file = "data/cockroaches_curated/cockroaches_curated.csv",
                 fix_taxon_names = FALSE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 skipRawEndemism = FALSE,
                 fit_params = c("amplitude", "meanlog","sdlog" ))
print("=== Completed run_animal_model: cockroaches_All ===")

# --- Odonata (GBIF) ---
check_status("odonata_All")
run_animal_model("odonata", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod = "Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 fix_taxon_names = FALSE,
                 simulate_ranges = "SkipUpper",
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 gammaErrorType = "narrow",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/odonata/0059398-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: odonata_All ===")

# --- Odonata (Curated) ---
check_status("odonata-curated_All")
run_animal_model("odonata-curated", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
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
print("=== Completed run_animal_model: odonata-curated_All ===")

# --- Odonata (COMBINED) ---
check_status("odonata-combined_All")
run_animal_model("odonata-combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE,
                 fill_animals = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 skipRawEndemism = FALSE,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 fix_taxon_names = FALSE,
                 # Curated + GBIF, combined at run time so each record is labelled with its
                 # source and GBIF records are dropped where the curated data has the species.
                 data_file = "data/odonata_curated/allCombined_CuratedOccurences_corrected.csv",
                 secondary_data_file = "data/odonata/0059398-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: odonata-combined_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Hemiptera (GBIF) ---
check_status("hemiptera_All")
run_animal_model("hemiptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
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
print("=== Completed run_animal_model: hemiptera_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Lepidoptera (GBIF) ---
check_status("lepidoptera_All")
run_animal_model("lepidoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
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
print("=== Completed run_animal_model: lepidoptera_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Lepidoptera combined no butterflies (GBIF+curated) ---
check_status("moths_All")
run_animal_model("moths", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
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
print("=== Completed run_animal_model: moths_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Butterflies (GBIF) ---
check_status("butterflies_All")
run_animal_model("butterflies", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 fit_params = c("amplitude","meanlog","sdlog"),  # all three: the sampling extension needs them
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 data_file = "data/butterflies/0078048-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: butterflies_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Butterflies (curated + GBIF) ---
check_status("butterfl-curated_All")
run_animal_model("butterfl-curated", clean = FALSE, redo = FALSE,
                 # Curated + GBIF, combined at run time so each record is labelled with its
                 # source and GBIF records are dropped where the curated data has the species.
                 data_file = "data/butterfl-curated/combinedCuratedOccur_cleaned_taxaFixed.csv",
                 secondary_data_file = "data/butterflies/0078048-260226173443078_cleaned_taxaFixed.csv",
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateParallel=TRUE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" )
)
print("=== Completed run_animal_model: butterfl-curated_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Beetles (GBIF) ---
check_status("beetles_All")
run_animal_model("beetles", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/beetle data/0011381-250402121839773_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: beetles_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- DungBeetles (GBIF) ---
check_status("DungBeetles_All")
run_animal_model("DungBeetles", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb/0065336-260226173443078_cleaned_taxaFixed_dungBeetlesOnly.csv")
print("=== Completed run_animal_model: DungBeetles_All ===")

# --- DungBeetles (combined) ---
check_status("dungb_combined_All")
run_animal_model("dungb_combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_combined.csv")
print("=== Completed run_animal_model: dungb_combined_All ===")

# --- DungBeetles (curated only) ---
check_status("dungb_curated_All")
run_animal_model("dungb_curated", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_curated_morphotypes.csv")
print("=== Completed run_animal_model: dungb_curated_All ===")

# --- DungBeetles (curated only - no morphotypes) ---
check_status("dungb_curated2_All")
run_animal_model("dungb_curated2", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/dungb_curated/dungb_curated_no_morphotypes.csv")
print("=== Completed run_animal_model: dungb_curated2_All ===")

# --- Hymenoptera (GBIF) ---
check_status("hymenoptera_All")
run_animal_model("hymenoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1, ACE",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/hymenoptera/0060837-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: hymenoptera_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Hymenoptera (GBIF-noBees) ---
check_status("other_hymenoptera_All")
run_animal_model("other_hymenoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/hymenoptera/0060837-260226173443078_noAntsNoBees_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: other_hymenoptera_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Bees (GBIF) ---
check_status("bees_All")
run_animal_model("bees", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 fill_plants = FALSE,
                 completenessMethod ="Chao1",
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/bees/0059409-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: bees_All ===")

# --- Flies (GBIF) ---
check_status("flies_All")
run_animal_model("flies", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/flies/0060830-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: flies_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Termites (GBIF) ---
check_status("termites_All")
run_animal_model("termites", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/termites/0008738-260921141020460_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: termites_All ===")

# --- Mantodea (GBIF) ---
check_status("Mantodea_All")
run_animal_model("Mantodea", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE, # names are already fixed in the _taxaFixed file
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/Mantodea/0006411-260928105237408_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: Mantodea_All ===")

# --- Arachnids (GBIF) ---
check_status("arachnids_All")
run_animal_model("arachnids", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/arachnids/0030585-261214114630708_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: arachnids_All ===")

# --- Orthoptera (GBIF) ---
check_status("Orthoptera_All")
run_animal_model("Orthoptera", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/Orthoptera/0013192-261118162104854_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: Orthoptera_All ===")

# --- Ants combined (GBIF + curated) ---
check_status("ants_combined_All")
run_animal_model("ants_combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 fill_plants = FALSE, # unfilled for all insects, filled for birds (2026-12-24)
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/ants_curated/ants_combined.csv")
print("=== Completed run_animal_model: ants_combined_All ===")

# --- Bees combined (GBIF + curated) ---
check_status("bees_combined_All")
run_animal_model("bees_combined", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 completenessStandIn = TRUE,
                 fill_plants = FALSE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/bees_curated/bees_combined.csv")
print("=== Completed run_animal_model: bees_combined_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# --- Mammals (GBIF) ---
check_status("mammals_All")
run_animal_model("mammals", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/mammals/0063424-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: mammals_All ===")

# --- Frogs (GBIF) ---
check_status("frogs_All")
run_animal_model("frogs", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/frogs/0059434-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: frogs_All ===")

# --- Tyrannidae (GBIF) --- ##flycatchers
# redo = TRUE: first filled-plant run, rebuilds the shared filled-plant caches
check_status("tyrannidae_All")
run_animal_model("tyrannidae", clean = FALSE, redo = TRUE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulateParallel=TRUE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/tyrannidae/0063441-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: tyrannidae_All ===")

# --- Antbirds (GBIF) ---
check_status("antbirds_All")
run_animal_model("antbirds", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulateNCores=coresNow,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/antbirds/0000507-250424135625364_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: antbirds_All ===")

# --- Finches (GBIF) ---
check_status("finches_All")
run_animal_model("finches", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = TRUE, # unfilled for all insects, filled for birds (2026-12-24)
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/finches/0011407-250402121839773_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: finches_All ===")

# --- All birds from range maps (BirdLife/HBW BOTW 2026.2) --- VALIDATION BENCHMARK
# Already unfiltered in AmAni.run.R (min_occurrences = 0), so this repeats that run
# under the _All name; it is here so the _All set is complete.
check_status("birds_ranges_All")
run_animal_model("birds_ranges", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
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
print("=== Completed run_animal_model: birds_ranges_All ===")

# --- Bird range-map subsets matching the GBIF bird runs --- VALIDATION BENCHMARKS
# Also already unfiltered in AmAni.run.R.
for (bird_group in c("antbirds", "finches", "tyrannidae")) {
  organism_name <- paste0(bird_group, "_ranges")
  check_status(paste0(organism_name, "_All"))
  run_animal_model(organism_name, clean = FALSE, redo = FALSE,
                   animalFilterType = "NONE",
                   customOutputFolderSuffix = "_All",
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
  print(paste0("=== Completed run_animal_model: ", organism_name, "_All ==="))
}

# --- Squamata (GBIF) ---
check_status("squamata_All")
run_animal_model("squamata", clean = FALSE, redo = FALSE,
                 animalFilterType = "NONE",
                 customOutputFolderSuffix = "_All",
                 completenessMethod ="Chao1",
                 fill_plants = FALSE,
                 useSamplingExtension=TRUE,
                 gammaErrorType = "narrow",
                 fill_animals = FALSE,
                 fix_taxon_names = FALSE,
                 simulate_ranges = "SkipUpper",
                 fit_params = c("amplitude", "meanlog","sdlog" ),
                 data_file = "data/squamates/0063428-260226173443078_cleaned_taxaFixed.csv")
print("=== Completed run_animal_model: squamata_All ===")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)


# =============================================================================
# Extinction models (Stage 4), reading output/<organism>_All/animal_model/
# =============================================================================
# Same organisms as AmAni.run.R (lepidoptera, butterflies and hymenoptera are not
# run there either).

run_extinction_model("cockroaches_All")
run_extinction_model("butterfl-curated_All")
run_extinction_model("odonata_All")
run_extinction_model("odonata-combined_All")
run_extinction_model("odonata-curated_All")
run_extinction_model("hemiptera_All")
run_extinction_model("birds_ranges_All")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

#run_extinction_model("lepidoptera_All")
#run_extinction_model("butterflies_All")
run_extinction_model("beetles_All")
run_extinction_model("DungBeetles_All")
run_extinction_model("other_hymenoptera_All")
run_extinction_model("bees_All")
run_extinction_model("moths_All")

run_extinction_model("termites_All")
run_extinction_model("Mantodea_All")
run_extinction_model("ants_combined_All")
run_extinction_model("bees_combined_All")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

run_extinction_model("frogs_All")
run_extinction_model("tyrannidae_All")
run_extinction_model("antbirds_All")
run_extinction_model("finches_All")
run_extinction_model("mammals_All")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

run_extinction_model("squamata_All")
run_extinction_model("flies_All")

run_extinction_model("arachnids_All")
run_extinction_model("Orthoptera_All")
run_extinction_model("dungb_combined_All")
run_extinction_model("dungb_curated_All")
run_extinction_model("dungb_curated2_All")

# --- Free memory between organisms ---
rm(list = ls())          # wipes the global env, incl. run_animal_model and coresNow
gc(full = TRUE)          # return the memory to the OS
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
coresNow <- 55           # re-set the core count (rm removed it too)

# =============================================================================
# IUCN threat classification (based on range reduction from extinction model)
# =============================================================================
source("4-ExtModeller/scripts/utils/iucn_threat_classification.R")

extinction_model_organisms <- paste0(c(
  "butterfl-curated", "odonata", "odonata-combined", "odonata-curated",
  "hemiptera", "moths", "butterflies", "beetles", "DungBeetles",
  "hymenoptera", "bees_combined", "flies", "frogs", "tyrannidae", "antbirds",
  "finches", "mammals", "cockroaches", "squamata", "termites", "Mantodea",
  "arachnids", "Orthoptera",
  "dungb_combined", "dungb_curated", "dungb_curated2", "birds_ranges"
), "_All")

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


# =============================================================================
# Summaries of the unfiltered results
# =============================================================================
source("AmAni.manager.R")  # reload the pipeline functions (rm removed them)
source("AmAni.summarize.R")

# Cross-organism summaries. ORGANISM_GROUPS and group = "..." hold the filtered
# folder names, so the _All names are passed through include. Each summary has
# its own results_name, so output/cross_organism_summary/ (the filtered summary)
# is not archived and replaced.
all_names <- function(x) paste0(x, "_All")

# hyperdiverse group summaries
summarize_all(results_name = "hyperdiverse_All",
              include = all_names(c("butterflies", "butterfl-curated", "lepidoptera", "beetles", "DungBeetles", "hymenoptera", "flies", "hemiptera")))

# mesodiverse insect summaries
summarize_all(results_name = "mesodiverse_All",
              include = all_names(c("odonata","odonata-curated", "odonata-combined",  "cockroaches", "bees")))

# vertebrate summaries
summarize_all(results_name = "vertebrates_All",
              include = all_names(ORGANISM_GROUPS$vertebrates))

# insects, comparisons, and everything unfiltered
summarize_all(results_name = "insects_All", include = all_names(ORGANISM_GROUPS$insects))
summarize_all(results_name = "comparisons_All", include = all_names(ORGANISM_GROUPS$comparisons))
summarize_all(results_name = "cross_organism_summary_All",
              include = grep("_All$", list.dirs(file.path(project_root, "output"), full.names = FALSE, recursive = FALSE), value = TRUE))

# Individual organisms
summarize_organism("cockroaches_All")

summarize_organism("butterfl-curated_All")
summarize_organism("odonata_All")
summarize_organism("odonata-combined_All")
summarize_organism("odonata-curated_All")

summarize_organism("termites_All")
summarize_organism("Mantodea_All")
summarize_organism("ants_combined_All")
summarize_organism("bees_combined_All")

summarize_organism("hemiptera_All")
summarize_organism("lepidoptera_All")
summarize_organism("moths_All")

summarize_organism("butterflies_All")
summarize_organism("beetles_All")
summarize_organism("DungBeetles_All")
#summarize_organism("hymenoptera_All")
summarize_organism("other_hymenoptera_All")

#summarize_organism("bees_All")
summarize_organism("flies_All")
summarize_organism("frogs_All")
summarize_organism("birds_ranges_All")
summarize_organism("tyrannidae_All")
summarize_organism("antbirds_All")
summarize_organism("finches_All")
summarize_organism("mammals_All")
summarize_organism("squamata_All")
summarize_organism("arachnids_All")
summarize_organism("Orthoptera_All")
summarize_organism("dungb_combined_All")
summarize_organism("dungb_curated_All")
summarize_organism("dungb_curated2_All")

# NOT RUN for the unfiltered results:
#   make_publication_figures()      picks datasets, silhouettes and the Hymenoptera
#                                   split by folder label (e.g. "Ants_combined",
#                                   "Odonata-curated"), which the _All names do not match.
#   plot_spatial_extent_overlap()   always writes to output/cross_organism_summary/.
# Both need changes in utils/ before they can be pointed at the _All folders.
