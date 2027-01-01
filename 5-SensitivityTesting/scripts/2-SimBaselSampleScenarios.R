{
  library(knitr)
  library(rstudioapi)
  
  if (exists(".amani_wd")) {
    setwd(.amani_wd)
  } else {
    # 1. Get the directory of the currently active script
    script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
    
    # 2. Define the parent directory using a relative path ("..")
    parent_dir <- file.path(script_dir, "../..")
    
    # 3. Set the directory for knitr (Markdown chunks) and the current R session
    knitr::opts_knit$set(root.dir = parent_dir)
    setwd(parent_dir)
  }
  
  # Abundance-based samples (with n_records) go to their own folder so they never
  # mix with the 2026-06 species-level samples in output/sampleDatasets/.
  output_folder <- "./5-SensitivityTesting/output/sampleDatasets_abund/"
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(sf)
  library(purrr)
  library(ggplot2)
  library(fitdistrplus)
  library(MASS)
  library(e1071)
  source("./5-SensitivityTesting/scripts/utils/helpers.R")
  source("./5-SensitivityTesting/scripts/utils/samplingFunctions.R")
  source("./5-SensitivityTesting/scripts/utils/outputSample.R")
  
  # Base RNG seed for this script. Each section starts with
  # start_seed_section(k, base = sim_seed_base) and every sample_Sites() call
  # takes seed = next_sim_seed() (see samplingFunctions.R). Run a section from
  # its start_seed_section() line to regenerate that section's samples exactly.
  # Replicate of the whole sample set. Seeds are fixed, so re-running this script
  # unchanged regenerates IDENTICAL samples. Add to sim_replicates to draw a new,
  # independent sample of every design (output files differ by timestamp).
  #
  # Replicates drawn by this script: sections 1-10 below run once per entry of
  # sim_replicates, each time with its own seed base, giving one independent
  # sample of every design per replicate.
  # Why 4 (pilot of 2026-12-17: 5 independent draws of the 27 few-cell and
  # roach-like designs, count-only animal model): the surrogate's signed
  # proportional error differs between draws of the SAME design with an SD of
  # 0.16 (fill_plants = TRUE; 0.08 unfilled), about as much as it differs between
  # designs (SD 0.14; 0.11 unfilled). The reliability of a design's mean error is
  # 0.46 / 0.63 / 0.72 / 0.78 / 0.81 for 1-5 replicates (filled; 0.67 / 0.80 /
  # 0.86 / 0.89 / 0.91 unfilled), so the gain per extra replicate is small after 4.
  # The designs with 300-2000 cells were not in the pilot.
  # NOTE for the analysis: replicates of one design are NOT independent rows
  # (same design, correlated errors); validation should hold out whole designs.
  sim_replicates <- 1:4
  # Replicates already in output_folder are skipped, so the script can be
  # sourced again after an interruption without writing the same samples twice
  # (see sim_replicate_n_drawn()). TRUE = draw them again regardless.
  sim_redraw_existing <- FALSE
  # Sections 1-5 (lowtoHighSpeciesSampling, lowtoHighSiteSampling,
  # lowtoHighSiteEnd, lowtoHighSiteRichness, variedSiteClustering: 54 samples per
  # replicate) are not run through the parameter grid of AmAni.testParamsSim.R
  # (sim_test_pattern there), so they are skipped. TRUE = draw them as well.
  # Every section restarts its own seed sequence, so skipping them does not
  # change the samples of sections 6-10.
  sim_draw_unused_sets <- FALSE
  # Samples in one complete replicate (used in the messages below)
  sim_samples_per_replicate <- if (sim_draw_unused_sets) 94L else 40L

  #' Seed base of one replicate
  #' @param replicate Integer replicate number (1, 2, ...).
  #' @return Integer seed base; replicate r owns seeds base .. base + 99999.
  sim_seed_base_for <- function(replicate) 4318L + 100000L * (as.integer(replicate) - 1L)

  #' How many samples of a replicate are already in the output folder?
  #'
  #' Every set-level summary CSV written by output_sample_results() records the
  #' seed of each sample. A sample belongs to replicate r if its seed lies in
  #' that replicate's range (redraws made by AmAni.testParamsSim.R, which add
  #' 20000 + attempt to the original seed, stay inside it).
  #'
  #' @param replicate Integer replicate number.
  #' @param output_folder Folder the samples are written to.
  #' @param ignore_pattern Set-level summary files to leave out (the sets of
  #'   3-SimBioSampleScenarios.R use other seed bases; evennessFloor, section 11,
  #'   has its own check).
  #' @return Number of samples found, with attribute "files" naming the summary
  #'   files that hold them.
  sim_replicate_n_drawn <- function(replicate, output_folder,
                                    ignore_pattern = "^(vari(Endem|Rich)Sampling|evennessFloor)") {
    seed_lo <- sim_seed_base_for(replicate)
    seed_hi <- seed_lo + 99999L
    # (no trailing slash: list.files() can return nothing for "folder/" on Windows)
    summary_files <- list.files(sub("[/\\\\]+$", "", output_folder),
                                pattern = "\\.summary_[0-9]{8}_[0-9]{6}\\.csv$",
                                full.names = TRUE)
    summary_files <- summary_files[!grepl(ignore_pattern, basename(summary_files))]
    n_in_file <- vapply(summary_files, function(f) {
      summary_info <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
      if (is.null(summary_info)) return(0)
      # Samples of the truth organisms (3-SimBioSampleScenarios.R, scenario
      # "Endemism.<level>" / "Richness.<level>") share set names with this
      # script since 2026-12-23 (organism-like designs on the richness truths)
      # and their seeds fall in replicate 1's range: they are not this script's.
      from_truth_organism <- grepl("^(Endemism|Richness)\\.", summary_info$scenario)
      seeds <- summary_info$seed[!from_truth_organism]
      sum(seeds >= seed_lo & seeds <= seed_hi, na.rm = TRUE)
    }, numeric(1))
    n_drawn <- sum(n_in_file)
    attr(n_drawn, "files") <- basename(summary_files[n_in_file > 0])
    n_drawn
  }

  # Current replicate and its seed base. The loop over sim_replicates sets both;
  # they are defined here so a single section can still be run by hand.
  sim_replicate <- sim_replicates[1]
  sim_seed_base <- sim_seed_base_for(sim_replicate)
  # The latent abundances belong to the truth, so their seed does not change
  # with sim_replicate.
  sim_abundance_seed <- 4318L
  
  # Detection mode for every sample_Sites() call below.
  #   "rel_abund" = abundance-based detection: species are detected through
  #                 Poisson record counts, so samples carry n_records and Chao1
  #                 is meaningful (see samplingFunctions.R).
  #   NULL        = the original species-level sampling (one record per species
  #                 per cell); also set output_folder back if you use this.
  sim_abundance_col <- "rel_abund"
  
  
}

#Here is a list of different sampling conditions we can assess

#Sampling conditions:
 #DONE #Number of species - sampling species based on occurrence, we are unlikely to sampling 100% of all taxa. Locally common species will be sampled first, and locally rare species will be sampled last.
 
 #DONE #Proportion of sites - even GBIF data are unlikely to have all sites sampled. Accessible sites, or ones with infrastructure are more likely to be sampled. Parameter site sampling probability based on GBIF data
#DONE #Endemicity of sites - certain sites are likely to have more endemic species than others.
#DONE #Richness of sites - certain sites will be more diverse than others
#DONE  #Number of sites - Curated datasets are unlikely to have many sites sampled. This is different from "Proportion of sites" because it will rely on 3-20 sites only .
 #DONE #Clustering of sites - again, curated datasets are likely to have spatially clustered sites.
  #DONE #Sampling evenness - any datasets are unlikely to be sampled totally evenly (some sites a higher % of species are sampled, others, a lower %)

######Import datasets######

#Import some testing datasets (will eventually import other datasets)
load("./5-SensitivityTesting/data/rawData/animal_grid_data.RData")
sampleGBIF_animal_occ_data<-animal_grid
load("./5-SensitivityTesting/data/rawData/animal_grid_endemism.RData")
sampleGBIF_gridRichness<-animal_endemism
animal_occ_Samples<-sampleGBIF_animal_occ_data
rm(animal_grid)
rm(animal_endemism)

load("./5-SensitivityTesting/data/simFromPlant/animal_grid_data.RData")
load("./5-SensitivityTesting/data/simFromPlant/animal_grid_endemism.RData")
true_animal_occ_data<-animal_grid
true_gridRichness<-animal_endemism
true_animal_occ_data$species<-true_animal_occ_data$scientificName

# Latent relative abundance of every species x cell in the truth, drawn (seeded)
# from the empirical records-per-species-per-cell distribution of the GBIF data.
# Not saved: it is regenerated identically from sim_abundance_seed on every run.
if (!is.null(sim_abundance_col)) {
  empirical_counts <- empirical_record_counts(sampleGBIF_animal_occ_data)
  true_animal_occ_data <- assign_latent_abundance(true_animal_occ_data, empirical_counts,
                                                  abundance_col = sim_abundance_col,
                                                  seed = sim_abundance_seed)
}


rm(animal_grid)
rm(animal_endemism)

#testing sample function
start_seed_section(0, base = sim_seed_base)
#richness_sites: Options: low, medium, high; Default: NULL
#endemicity_sites: Options: low, medium, high; Default: NULL
##clustering: Options: low, medium, high, GBIF; Default: NULL
##sampling_evenness: Options: even (Default),veryLow, low
##
{
test<-sample_Sites(true_animal_occ_data, prop_species = 1,
             prop_sites = NULL, 
             n_sites = 20,
             endemicity_sites = NULL , 
             richness_sites = NULL, 
             clustering = "medium", 
             animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
             sampling_evenness = "low")
  summary(test)
  str(test)
  attr(test, "min_weight")
  testData<-test$occurenceData
  # Use data.table for speed: drop geometry column, compute in two passes
  occ_dt <- as.data.table(st_drop_geometry(testData))
  occ_dt[, range_size   := .N, by = species]
  occ_dt[, species_weight := 1 / range_size]
  animal_weighted_endemism <- occ_dt[, .(
    weighted_endemism = sum(species_weight),
    species_richness  = .N
  ), by = grid_id]
  
  testPlotData<-left_join(animal_weighted_endemism, testData, by = "grid_id")
  
  testPlotData
length(unique(testPlotData$grid_id))

all_coords <- st_coordinates(st_centroid(testPlotData$geometry))

plot_df <- as.data.frame(all_coords) |>
  mutate(
    grid_id = testPlotData$grid_id,
    richness = testPlotData$species_richness,
    endemism = testPlotData$weighted_endemism  
    
    ) |>
  distinct(grid_id, .keep_all = TRUE) |>
  st_as_sf(coords = c("X", "Y"), crs = st_crs(testPlotData)) |>
  st_buffer(dist = 21180, nQuadSegs = 1)

#plot 1
ggplot() +
  geom_sf(data = plot_df, aes(fill = richness), color = NA) +
  scale_fill_viridis_c(option = "magma", name = "weight") +
  labs(
    title = paste0("sampled sites"),
    x = NULL, y = NULL
  ) +
  theme_minimal()
}

{
  #plot 2
ggplot() +
  geom_sf(data = plot_df, aes(fill = endemism), color = NA) +
  scale_fill_viridis_c(option = "magma", name = "weight") +
  labs(
    title = paste0("sampled sites"),
    x = NULL, y = NULL
  ) +
  theme_minimal()
}


# ===== One pass of sections 1-10 per replicate ====================================
# Everything from here to the end of the script is inside this loop (closed after
# section 10). To run one section by hand, set sim_replicate, run the line that
# sets sim_seed_base, then run the section from its start_seed_section() line.
for (sim_replicate in sim_replicates) {
sim_seed_base <- sim_seed_base_for(sim_replicate)
n_already_drawn <- sim_replicate_n_drawn(sim_replicate, output_folder)
if (n_already_drawn > 0 && !sim_redraw_existing) {
  message("Replicate ", sim_replicate, ": ", n_already_drawn, " samples with this replicate's seeds are ",
          "already in ", output_folder, " - skipping it. A complete replicate is ", sim_samples_per_replicate, " samples ",
          "(sim_draw_unused_sets = ", sim_draw_unused_sets, "); if this one is incomplete, delete its files (summaries: ",
          paste(attr(n_already_drawn, "files"), collapse = ", "), ") and run again.")
  next
}
message("===== Drawing replicate ", sim_replicate, " of ", length(sim_replicates),
        " (seed base ", sim_seed_base, ") =====")

#1. Assessing sampling of baseline data############################

#First, we want to assess how the different sampling parameters affect the accuracy of the model. After that, we want to assess how a realistic but effective combination of sampling parameters perform on datasets with different biological features (endemism, richness, etc)
#
#In this section, we will create sample replicates of a baseline dataset: the full true occurence data
#
# Sections 1-5 are not used by the simulation batch: drawn only on request
# (sim_draw_unused_sets). The block closes just before section 6.
if (sim_draw_unused_sets) {
##Sampling scenarios 1: Low to high total sampling (% of species) training datasets#######
start_seed_section(1, base = sim_seed_base)


scenario_levels <- c("min", "quarter", "half", "high", "higher", "highest")

samplingFracs <- c(
  0.1,0.25, 0.5, 0.75, 0.85, 0.95
)

# Loop over sampling fractions and create labeled results
sampling_results <- list()

for (i in seq_along(samplingFracs)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = samplingFracs[i],
    prop_sites = 1, 
    n_sites = NULL,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[scenario_levels[i]]] <- result
}

sampling_results

####Combine results, summarize, and export
#debug(output_sample_results)
results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingFracs,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "lowtoHighSpeciesSampling"
)

##Sampling scenarios 2: Low to high site sampling (N sites) of training datasets#######
start_seed_section(2, base = sim_seed_base)
#In this sampling regime, I am going to thin the data by site, instead of by taxon. This will create sampled datasets.


samplingLevels <- c(
   10,10,10,10,10, 20,20,20,20,20,20, 40,40,40, 80,80,80, 160,160, 320, 640, 1280)
scenario_levels <- lapply(as.character(  samplingLevels), function(x) paste0(x,"_", seq_along(samplingLevels)))
# Convert list to a matrix
mat <- do.call(rbind, scenario_levels)
scenario_Names <- diag(mat)

length(unique(sampleGBIF_animal_occ_data$grid_id))

# Loop over sampling fractions and create labeled results
sampling_results <- list()

for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = samplingLevels[i],
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[scenario_Names[i]]] <- result
}

length(sampling_results)
length(samplingLevels)

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_Names,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "lowtoHighSiteSampling"
)

##Sampling scenarios 3: Sampling from a range of site endemicities in training datasets#######
start_seed_section(3, base = sim_seed_base)
#What if the sites we sample at don't represent the full range of endemicity? What if they are all very high, or very low endemicity?

#scenario_levels <- c("low", "medium", "high")
scenario_levels <- c("low", "low", "medium", "medium",  "high", "high")
samplingNames <- c("low1", "low2", "medium1", "medium2", "high1", "high2")
#endemicity_sites: Options: low, medium, high; Default: NULL

samplingLevels <- scenario_levels

# Loop over sampling fractions and create labeled results
sampling_results <- list()

for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = 200,
    endemicity_sites = samplingLevels[i], 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[samplingNames[i]]] <- result
}

sampling_results

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "lowtoHighSiteEnd"
)

##Sampling scenarios 4:  Sampling from a range of site richness in training datasets#######
#What if the sites we sample at don't represent the full range of richness? What if they are all very high, or very low richness?
start_seed_section(4, base = sim_seed_base)

scenario_levels <- c("low", "low", "medium", "medium",  "high", "high")
samplingNames <- c("low1", "low2", "medium1", "medium2", "high1", "high2")
#endemicity_sites: Options: low, medium, high; Default: NULL

samplingLevels <- scenario_levels

# Loop over sampling fractions and create labeled results
sampling_results <- list()

for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = 200,
    endemicity_sites = NULL, 
    richness_sites = samplingLevels[i], 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[samplingNames[i]]] <- result
}

sampling_results

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "lowtoHighSiteRichness"
)



##Sampling scenarios 5:  Clustering of sites sampled in training datasets#######
#What if the sites we sample are clustered together, rather than randomly distributed across the amazon?
start_seed_section(5, base = sim_seed_base)
#I am going to run this multiple times at different levels to see how much they vary
scenario_levels <- c("low", "low", "low","low", "medium", "medium", "medium","medium", "high","high","high","high","high", "GBIF")
samplingNames <- c("low1", "low2", "low3","low4", "medium1", "medium2", "medium3","medium4", "high1","high2", "high3", "high4", "high5","GBIF")

samplingLevels <- scenario_levels

# Loop over sampling fractions and create labeled results
sampling_results <- list()

  for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = 200,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = samplingLevels[i], 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[[samplingNames[i]]] <- result
  }

length(sampling_results)

####Combine results, summarize, and export
scenario_names <- c("low", "medium", "high", "GBIF")

samplingLevels <- c("low1", "low2", "low3","low4", "medium1", "medium2", "medium3","medium4", "high1","high2", "high3", "high4", "high5","GBIF")

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "variedSiteClustering"
)


} else {
  message("Sections 1-5 skipped (sim_draw_unused_sets = FALSE): their sets are not used by the simulation batch.")
}  # end if (sim_draw_unused_sets): sections 1-5

##Sampling scenarios 6: Sampling evenness by site in training datasets#######
start_seed_section(6, base = sim_seed_base)
#What if the sites we sample aren't sampled evenly? Some sites have a high proportion of species sampled, and other sites have a low propotion of species sampled.
#This one I am going to this twice, once with 10 sites sampled, and again with 1000 sites sampled. This is because I expect the sample size of sites to affect the impact of evenness

##sampling_evenness: Options: even (Default),veryLow, low

scenario_levels <- c("even", "veryLow", "low")
scenario_names <- c("even1", "veryLow1", "low1", "even2", "veryLow2", "low2")

samplingLevels <- scenario_levels

# Loop over sampling fractions and create labeled results
sampling_results <- list()

for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = 50,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = samplingLevels[i]
  )
  
  sampling_results[[scenario_names[i]]] <- result
}


for (i in seq_along(samplingLevels)) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 1,
    prop_sites = 1, 
    n_sites = 1000,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = NULL, 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = samplingLevels[i]
  )
  
  sampling_results[[scenario_names[i+length(samplingLevels)]]] <- result
}


length(sampling_results)

####Combine results, summarize, and export

scenario_levels <- c("even", "veryLow", "low", "even", "veryLow", "low")



results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = scenario_names,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "variedSiteEvenness"
)



##Sampling scenarios 7: cockroach MDD  training datasets#######
#Here I am going to replicate something similar to the sampling qualities of the MDD cockroach data
start_seed_section(7, base = sim_seed_base)


scenario_levels<-c("blatt")
samplingLevels<-scenario_levels
sampling_results <- list()
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = 0.7,
    prop_sites = 1, 
    n_sites = 20,
    endemicity_sites = NULL, 
    richness_sites = NULL, 
    clustering = "high", 
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
    sampling_evenness = "even"
  )
  
  sampling_results[["blatt"]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "roachLike"
)

scenario_levels<-c("blatt")
samplingLevels<-scenario_levels
sampling_results <- list()
result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.8,
  prop_sites = 1, 
  n_sites = 20,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "high", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "low"
)

sampling_results[["blatt"]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "roachLike2"
)


scenario_levels<-c("blatt")
samplingLevels<-scenario_levels
sampling_results <- list()
result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.6,
  prop_sites = 1, 
  n_sites = 20,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "medium", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "low"
)

sampling_results[["blatt"]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "roachLike3"
)

##Sampling scenarios 8: BEETLE GBIF  training datasets#######
start_seed_section(8, base = sim_seed_base)
#Here I am going to replicate something similar to the sampling qualities of the GBIF beetle data

scenario_levels<-c("coleo")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.6,
  prop_sites = 1, 
  n_sites = 1400,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "low", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "veryLow"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "beetleLike"
)


scenario_levels<-c("coleo")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.4,
  prop_sites = 1, 
  n_sites = 1000,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "low", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "veryLow"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "beetleLike2"
)

scenario_levels<-c("coleo")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.3,
  prop_sites = 1, 
  n_sites = 2000,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "low", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "veryLow"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "beetleLike3"
)

##Sampling scenarios 8: Butterfly GBIF  training datasets#######
start_seed_section(9, base = sim_seed_base)
#Here I am going to replicate something similar to the sampling qualities of the GBIF beetle data

scenario_levels<-c("butter")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.80,
  prop_sites = 1, 
  n_sites = 2000,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "low", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "veryLow"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "butterflyLike"
)

scenario_levels<-c("butter")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.60,
  prop_sites = 1, 
  n_sites = 30,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "medium", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "low"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "butterflyLike2"
)

scenario_levels<-c("butter")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.50,
  prop_sites = 1, 
  n_sites = 300,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "medium", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "low"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "butterflyLike3"
)


scenario_levels<-c("butter")
samplingLevels<-scenario_levels
sampling_results <- list()

result <- sample_Sites(
  true_animal_occ_data,
  prop_species = 0.80,
  prop_sites = 1, 
  n_sites = 20,
  endemicity_sites = NULL, 
  richness_sites = NULL, 
  clustering = "high", 
  animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col, 
  sampling_evenness = "even"
)

sampling_results[[scenario_levels[1]]] <- result

####Combine results, summarize, and export

results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = scenario_levels,
  sampling_levels   = samplingLevels,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "butterflyLike4"
)


##Sampling scenarios 10: blocked few-cell designs based on the empirical runs#######
# Most empirical AmAni runs use few cells: 26 of 30 organisms have fewer than 50
# cells after filtering (10th percentile 7, median 17, 75th percentile 23; from
# the sampling-extension reports of 2026-12). The organism-like scenarios above
# use 20 cells at the fewest, so this section adds a 4 x 6 block in that region:
# every n_sites level is crossed with every completeness profile, and site
# clustering (medium / high) alternates in a checkerboard, so each level occurs
# equally often per n_sites level and per profile. Unclustered and weakly clustered
# few-cell samples were tried and dropped: their cells share almost no species
# (Chao2 completeness 0.01-0.10, against 0.25-0.85 in the empirical few-cell runs).
#   n_sites: 5, 10, 20, 40
#   completeness profile (prop_species = upper end of the per-cell target):
#     a  0.90, even     per-cell mean ~0.90, little spread
#                       (empirical: squamata, frogs, mammals 0.88-0.90)
#     b  0.90, low      per-cell mean ~0.68
#                       (empirical: odonata, termites, cockroaches 0.67-0.70)
#     c  0.70, low      per-cell mean ~0.53
#                       (empirical: hemiptera, moths, hymenoptera 0.51-0.57)
#     d  0.50, veryLow  per-cell mean ~0.28, wide spread
#                       (empirical: other_hymenoptera 0.32, spread 0.59)
#     e  0.25, low      per-cell mean ~0.19
#     f  0.10, low      per-cell mean ~0.08
#   Profiles e and f cover hyperdiverse groups (other Hymenoptera, Diptera,
#   beetles) whose true completeness is probably far below the Chao1 figure.
#   Chao1 saturates at low completeness: in these simulations a true per-cell
#   completeness of 0.08-0.20 still reads as 0.25-0.33, so an empirical Chao1
#   value near 0.3 is compatible with any of d, e or f.
start_seed_section(10, base = sim_seed_base)

block_n_sites    <- c(5, 10, 20, 40)
block_profiles   <- data.frame(profile           = c("a", "b", "c", "d", "e", "f"),
                               prop_species      = c(0.90, 0.90, 0.70, 0.50, 0.25, 0.10),
                               sampling_evenness = c("even", "low", "low", "veryLow", "low", "low"),
                               stringsAsFactors  = FALSE)
block_clustering <- c("medium", "high")

block_design <- expand.grid(site_level    = seq_along(block_n_sites),
                            profile_level = seq_len(nrow(block_profiles)))
block_design$n_sites           <- block_n_sites[block_design$site_level]
block_design$profile           <- block_profiles$profile[block_design$profile_level]
block_design$prop_species      <- block_profiles$prop_species[block_design$profile_level]
block_design$sampling_evenness <- block_profiles$sampling_evenness[block_design$profile_level]
# Checkerboard over the n_sites x profile grid
block_design$clustering <- block_clustering[
  (block_design$site_level + block_design$profile_level - 2) %% length(block_clustering) + 1
]
# Scenario names must not contain "_" or "." (file names are parsed on them)
block_design$scenario <- sprintf("n%02d%s", block_design$n_sites, block_design$profile)
# Balance check: every clustering level equally often per n_sites level and per profile
stopifnot(length(unique(as.vector(table(block_design$n_sites, block_design$clustering)))) == 1,
          length(unique(as.vector(table(block_design$profile, block_design$clustering)))) == 1,
          !anyDuplicated(block_design$scenario))
print(block_design[, c("scenario", "n_sites", "prop_species", "sampling_evenness", "clustering")])

sampling_results <- list()
for (i in seq_len(nrow(block_design))) {
  result <- sample_Sites(
    true_animal_occ_data,
    prop_species = block_design$prop_species[i],
    prop_sites = 1,
    n_sites = block_design$n_sites[i],
    endemicity_sites = NULL,
    richness_sites = NULL,
    clustering = if (block_design$clustering[i] == "none") NULL else block_design$clustering[i],
    animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col,
    sampling_evenness = block_design$sampling_evenness[i]
  )
  sampling_results[[block_design$scenario[i]]] <- result
}

####Combine results, summarize, and export
results <- output_sample_results(
  sampling_results = sampling_results,
  scenario_levels  = block_design$scenario,
  sampling_levels   = block_design$scenario,
  true_occ_data    = true_animal_occ_data,
  output_folder    = output_folder,
  output_prefix    = "fewCellBlocks")

message("===== Replicate ", sim_replicate, " done =====")
}  # end for (sim_replicate in sim_replicates)


##Sampling scenarios 11: sampling unevenness for the completeness-filter test (evennessFloor)#######
# Controlled samples for the test "does a Chao1 completeness floor help when cells
# are sampled unevenly?" (evenness x floor block of AmAni.testParamsSim.R). Only
# the unevenness differs between the three designs: same truth, 1000 random cells,
# and the same MEAN target completeness.
#
# The settings are those of section 6 (even, low, veryLow). There, with
# prop_species = 1, they also change the mean target completeness (1, 0.75, 0.55),
# which mixes unevenness with incompleteness. sample_Sites() draws each cell's
# target from
#   even     prop_species in every cell             mean = prop_species
#   low      runif(prop_species / 2,  prop_species) mean = 0.75 * prop_species
#   veryLow  runif(prop_species / 10, prop_species) mean = 0.55 * prop_species
# so prop_species = mean target / (1, 0.75, 0.55) gives all three the same mean:
#   even 0.50 everywhere; low 0.33-0.67; veryLow 0.09-0.91.
# Each sample draws its own random cells.
#
# Outside the replicate loop above, with its own "already drawn" check, because
# that loop skips replicates whose sections 1-10 exist. Set name "evennessFloor"
# does not match sim_test_pattern of AmAni.testParamsSim.R, so these samples stay
# out of the parameter grid and of the training table of the extension model.
evenness_floor_mean_target <- 0.5
evenness_floor_n_sites     <- 1000
evenness_floor_design <- data.frame(
  scenario     = c("even", "low", "veryLow"),
  mean_of_prop = c(1, 0.75, 0.55),        # mean target completeness / prop_species
  stringsAsFactors = FALSE)
evenness_floor_design$prop_species <- evenness_floor_mean_target / evenness_floor_design$mean_of_prop
stopifnot(all(evenness_floor_design$prop_species <= 1))
print(evenness_floor_design)

#' How many evennessFloor samples of a replicate are already in the output folder?
#'
#' @param replicate Integer replicate number.
#' @param output_folder Folder the samples are written to.
#' @return Number of samples whose recorded seed is one of section 11 of this replicate.
evenness_floor_n_drawn <- function(replicate, output_folder) {
  seed_lo <- sim_seed_base_for(replicate) + 11000L
  summary_files <- list.files(sub("[/\\\\]+$", "", output_folder), full.names = TRUE,
                              pattern = "^evennessFloor\\.summary_[0-9]{8}_[0-9]{6}\\.csv$")
  sum(vapply(summary_files, function(f) {
    seeds <- utils::read.csv(f, stringsAsFactors = FALSE)$seed
    sum(seeds > seed_lo & seeds < seed_lo + 1000L, na.rm = TRUE)
  }, numeric(1)))
}

for (sim_replicate in sim_replicates) {
  n_already_drawn <- evenness_floor_n_drawn(sim_replicate, output_folder)
  if (n_already_drawn > 0 && !sim_redraw_existing) {
    message("evennessFloor, replicate ", sim_replicate, ": ", n_already_drawn, " of ",
            nrow(evenness_floor_design), " samples already in ", output_folder, " - skipping it.")
    next
  }
  start_seed_section(11, base = sim_seed_base_for(sim_replicate))
  sampling_results <- list()
  for (i in seq_len(nrow(evenness_floor_design))) {
    sampling_results[[evenness_floor_design$scenario[i]]] <- sample_Sites(
      true_animal_occ_data,
      prop_species = evenness_floor_design$prop_species[i],
      prop_sites = 1,
      n_sites = evenness_floor_n_sites,
      endemicity_sites = NULL,
      richness_sites = NULL,
      clustering = NULL,
      animal_occ_Samples = sampleGBIF_animal_occ_data, seed = next_sim_seed(), abundance_col = sim_abundance_col,
      sampling_evenness = evenness_floor_design$scenario[i]
    )
  }
  Sys.sleep(1.1)   # file names carry a timestamp to the second
  results <- output_sample_results(
    sampling_results = sampling_results,
    scenario_levels  = evenness_floor_design$scenario,
    sampling_levels  = evenness_floor_design$scenario,
    true_occ_data    = true_animal_occ_data,
    output_folder    = output_folder,
    output_prefix    = "evennessFloor",
    plot             = FALSE)
  message("===== evennessFloor, replicate ", sim_replicate, " done =====")
}

message("Sample generation finished. Replicates requested: ", paste(sim_replicates, collapse = ", "),
        ". Samples now in ", output_folder, " per replicate: ",
        paste(vapply(sim_replicates, function(r) sim_replicate_n_drawn(r, output_folder), numeric(1)), collapse = ", ")
)

















