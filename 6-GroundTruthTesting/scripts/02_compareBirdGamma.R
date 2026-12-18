# 02_compareBirdGamma.R — Stage 6, ground-truth test 1: compare bird gamma estimates
#
# Reads the gamma reports of 01_runBirdGroups.R and compares each estimate with
# the TRUE Amazon gamma of the group: the number of species in its range-map
# subset (GBIF backbone names, all Amazon grid cells).
#
# For every group x dataset it reports
#   truth_species         species in the range-map subset (true Amazon gamma)
#   observed_species      species the model saw: input records falling in the
#                         Stage 1 grid cells (the cells the model joins to)
#   observed_cells        Stage 1 cells with >= 1 record
#   surrogate_estimate    plant-surrogate gamma, before the observed-richness floor
#   surrogate_reported    surrogate gamma as reported (after the floor, if hit)
#   total_estimate        surrogate + sampling extension (gbif runs only; for
#                         ranges the extension is off and this equals the reported
#                         surrogate)
#   *_error               (estimate - truth) / truth
#
# Output (6-GroundTruthTesting/output/):
#   bird_gamma_comparison.csv
#   bird_gamma_comparison.pdf
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/02_compareBirdGamma.R

suppressMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
})

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
gt_root  <- gt_project_root()
out_dir  <- file.path(gt_root, "6-GroundTruthTesting", "output")
runs_dir <- file.path(out_dir, "runs")
animals  <- file.path(gt_root, "2-ModellingAnimals")
runs     <- as.data.table(gt_bird_runs())

# ── Observed species in the Stage 1 grid (the cells the model joins to) ────────
sf_use_s2(FALSE)
s1 <- readRDS(file.path(gt_root, "1-FilteringPlantData", "output", "FINAL_allEndemism_FullyFiltered.rds"))
grid_sf <- s1[!duplicated(s1$grid_id), "grid_id"]
observed_in_grid <- function(file) {
  d <- fread(file, select = c("species", "decimalLatitude", "decimalLongitude"))
  d <- d[!is.na(species) & species != "" & !is.na(decimalLatitude) & !is.na(decimalLongitude)]
  u <- unique(d)
  p <- st_transform(st_as_sf(u, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326), st_crs(grid_sf))
  hit <- st_intersects(p, grid_sf)
  u[, grid_id := grid_sf$grid_id[vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))]]
  list(total_species = uniqueN(d$species),
       species = uniqueN(u[!is.na(grid_id), species]),
       cells   = uniqueN(u[!is.na(grid_id), grid_id]))
}

# ── Assemble ────────────────────────────────────────────────────────────────────
rows <- lapply(seq_len(nrow(runs)), function(i) {
  r <- runs[i]
  truth <- uniqueN(fread(file.path(animals, r$truth_file), select = "species")$species)
  in_file <- file.path(animals, r$data_file)
  obs <- if (file.exists(in_file)) observed_in_grid(in_file) else list(total_species = NA, species = NA, cells = NA)
  rep <- as.data.table(gt_read_gamma_report(file.path(runs_dir, r$organism, "animal_model")))
  cbind(r[, .(group, taxon, dataset, organism, data_file)],
        data.table(truth_species = truth, input_species = obs$total_species,
                   observed_species = obs$species, observed_cells = obs$cells),
        rep)
})
res <- rbindlist(rows)
res[, `:=`(observed_completeness = observed_species / truth_species,
           surrogate_error       = (surrogate_estimate - truth_species) / truth_species,
           total_error           = (total_estimate - truth_species) / truth_species)]

fwrite(res, file.path(out_dir, "bird_gamma_comparison.csv"))
print(res[, .(group, dataset, truth_species, observed_species, observed_cells,
              surrogate_estimate = round(surrogate_estimate), floor_triggered,
              total_estimate = round(total_estimate),
              surrogate_error = round(surrogate_error, 3), total_error = round(total_error, 3))])

# ── Figure ──────────────────────────────────────────────────────────────────────
long <- rbind(
  res[, .(group, dataset, what = "observed (in grid)", value = observed_species)],
  res[, .(group, dataset, what = "surrogate estimate", value = surrogate_estimate)],
  res[dataset == "gbif", .(group, dataset, what = "surrogate + extension", value = total_estimate)]
)[!is.na(value)]
long[, what := factor(what, levels = c("observed (in grid)", "surrogate estimate", "surrogate + extension"))]
truth <- unique(res[, .(group, truth_species)])

p <- ggplot(long, aes(x = dataset, y = value, colour = what, shape = what)) +
  geom_hline(data = truth, aes(yintercept = truth_species), linetype = "dashed", colour = "grey30") +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  facet_wrap(~ group, scales = "free_y") +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = NULL, y = "Amazon species (gamma)", colour = NULL, shape = NULL,
       title = "AmAni gamma richness vs range-map truth (dashed line)",
       subtitle = "No cell filtering or outlier cutoff; plant range filling on; count-only runs") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "bird_gamma_comparison.pdf"), p, width = 9, height = 4.5)
message("Wrote ", file.path(out_dir, "bird_gamma_comparison.csv"), " and .pdf")
