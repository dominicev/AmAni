# 03_buildBirdTestInputs.R — Stage 6, ground-truth test 2: build the GBIF test inputs
#
# Builds the input file of every filtering / sampling test of the GBIF bird
# datasets (antbirds, finches, tyrannidae and the three pooled) and the design
# table that 04_runBirdTests.R runs. Nothing is modelled here.
#
# All selection (filtering cells, sampling cells, sampling species) is done HERE,
# on the GBIF records that fall in the Stage 1 grid (the only records the model
# uses). Every test is then run with the model's own filters OFF, so each input
# file is exactly what the model sees. The truth is the range-map gamma of the
# test's species set (the groups are taken as perfectly known).
#
# Every test runs with plant range filling OFF and ON (gt_fill_plants_sets), so
# fill_plants is balanced in every family, as in the step 5 simulations.
#
# ── MAIN set: tests with a step 5 simulation counterpart ────────────────────────
# Mirrors the panels of 5-SensitivityTesting/scripts/8-PlotSignificantEffects.R
# and 9-PlotParameterEffects.R (sim test name in brackets).
#  richness      true species richness (variRichSampling, "Rich"): each group's
#                full GBIF data (truth 25 - 310 species) and the three groups
#                pooled ("pooled", all species ranked by range size, 507).
#  truth_endemism  true endemism (variEndemSampling, "End"): the pooled species
#                ranked by Amazon range size (range-map cells) and split into
#                quarters (Q1 = smallest ranges). One test per quarter; truth =
#                the range species of the quarter, x = their mean range size.
#                GBIF names are resolved to current GBIF backbone names (as in
#                the range data); GBIF species with no range data are left out.
#  cells         number of cells sampled and spatial clustering (fewCellBlocks,
#                "S.Cell.Number" / "S.Cell.Clustering"): gt_cells_n_sites cells
#                (5, 10, 20, 40) drawn from the group's GBIF cells, with the
#                step 5 site sampler (sample_Sites() + clusterWeights(): weights
#                = distance-decay cluster weight x record count + a constant).
#                Clustering medium / high alternates by replicate and number of
#                cells (a checkerboard, as fewCellBlocks), gt_cells_reps
#                replicates per number of cells. The share of species sampled and
#                sampling evenness of fewCellBlocks are NOT mimicked: the GBIF
#                records are used as they are (no species thinning).
#  completeness  completeness floor (completeness sweep of AmAni.testParamsSim.R,
#                "Filtering by animal completeness"): keep cells with Chao1
#                completeness >= floor, floor in gt_completeness_floors (0.3,
#                0.5, 0.7, 0.9, as the sim), on every richness and
#                truth_endemism dataset (the sim sweep skips fewCellBlocks).
#                Cells also need >= min_occurrences records and >= min_richness
#                species (gt_other_thresholds). n_cells_filtered = cells removed.
#  fit_params    log-normal fit parameters (sim fit_params axis): every richness,
#                truth_endemism and cells dataset is also run with
#                gt_fit_variants (amplitude; amplitude + meanlog; amplitude +
#                sdlog). The baseline rows of every family use all three.
#                (Animal range filling is not tested.)
#
# ── EXTRA set: bird-only tests (no simulation counterpart; own figure) ──────────
#  band          "insect-like" sampling: keep cells with gt_band_floor <=
#                completeness < cap, cap in gt_band_caps (same minimums).
#  endemism_blocks  blocks of gt_block_size cells ranked by range-data weighted
#                endemism (high to low), gt_n_blocks blocks spaced evenly from the
#                top block to the block centred on the median cell.
#  clustering    gt_cluster_n_sites cells drawn random / low / medium / high
#                clustered (as cells, above), gt_cluster_reps replicates.
#
# Output:
#   2-ModellingAnimals/data/groundTruth/<input_id>.csv  one input per data set
#     (species, scientificName, decimalLatitude, decimalLongitude,
#      occurrenceStatus, grid_id)
#   6-GroundTruthTesting/output/bird_test_design.csv    one row per model run
#   6-GroundTruthTesting/output/bird_test_cells.csv     cells of every input
#   6-GroundTruthTesting/output/bird_gbif_cell_stats.csv per-cell completeness
#   6-GroundTruthTesting/output/bird_species_range_quarters.csv
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/03_buildBirdTestInputs.R

# ── Settings (kept if already set before this file is sourced) ──────────────────
if (!exists("gt_fill_plants_sets"))    gt_fill_plants_sets    <- c(FALSE, TRUE)
if (!exists("gt_fit_all"))             gt_fit_all             <- "amplitude, meanlog, sdlog"
if (!exists("gt_fit_variants"))        gt_fit_variants        <- c(fitA = "amplitude", fitAM = "amplitude, meanlog",
                                                                   fitAS = "amplitude, sdlog")
if (!exists("gt_completeness_floors")) gt_completeness_floors <- c(0.3, 0.5, 0.7, 0.9)
if (!exists("gt_other_thresholds"))    gt_other_thresholds    <- list(   # cell minimums for completeness / band tests
  antbirds   = c(min_occurrences = 20, min_richness = 6),
  finches    = c(min_occurrences = 5,  min_richness = 3),   # fewer species per cell
  tyrannidae = c(min_occurrences = 20, min_richness = 6),
  pooled     = c(min_occurrences = 20, min_richness = 6))
if (!exists("gt_min_cells"))           gt_min_cells           <- 3      # a filtered input needs at least this many cells
if (!exists("gt_cells_n_sites"))       gt_cells_n_sites       <- c(5, 10, 20, 40)
if (!exists("gt_cells_clustering"))    gt_cells_clustering    <- c("medium", "high")
if (!exists("gt_cells_reps"))          gt_cells_reps          <- 6
if (!exists("gt_band_caps"))           gt_band_caps           <- c(0.85, 0.75, 0.65, 0.55, 0.45, 0.35)
if (!exists("gt_band_floor"))          gt_band_floor          <- 0.15
if (!exists("gt_block_size"))          gt_block_size          <- 30
if (!exists("gt_n_blocks"))            gt_n_blocks            <- 6
if (!exists("gt_cluster_levels"))      gt_cluster_levels      <- c("random", "low", "medium", "high")
if (!exists("gt_cluster_reps"))        gt_cluster_reps        <- 5
if (!exists("gt_cluster_n_sites"))     gt_cluster_n_sites     <- 30
if (!exists("gt_seed_base"))           gt_seed_base           <- 60000

suppressMessages({
  library(data.table)
  library(sf)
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
animals  <- file.path(gt_root, "2-ModellingAnimals")
in_dir   <- file.path(animals, "data", "groundTruth")
out_dir  <- file.path(gt_root, "6-GroundTruthTesting", "output")
dir.create(in_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(animals, "scripts", "utils", "computeCellStats.R"))
source(file.path(gt_root, "5-SensitivityTesting", "scripts", "utils", "samplingFunctions.R"))  # clusterWeights()

sf_use_s2(FALSE)
grid_sf  <- gt_stage1_grid(gt_root)
grid_xy  <- data.table(grid_id = grid_sf$grid_id, st_coordinates(st_centroid(st_geometry(grid_sf))))
runs     <- as.data.table(gt_bird_runs())
groups   <- unique(runs[, .(group, taxon)])
gbif_of  <- runs[dataset == "gbif", setNames(data_file, group)]
range_of <- runs[dataset == "ranges", setNames(data_file, group)]
truth_of <- sapply(groups$group, function(g)
  uniqueN(fread(file.path(animals, range_of[[g]]), select = "species")$species))

# Old inputs of this stage are removed first, so the folder holds only this design
old <- list.files(in_dir, pattern = "^gt_.*\\.csv$", full.names = TRUE)
if (length(old)) { message("Removing ", length(old), " old input files"); invisible(file.remove(old)) }

design <- list(); cells_log <- list(); stats_log <- list()

#' Write one input file and return its summary
#' @param input_id Character. File stem.
#' @param recs data.table of records (species, decimalLatitude, decimalLongitude, grid_id).
#' @return list(data_file, n_cells, n_records, n_species).
write_input <- function(input_id, recs) {
  f <- file.path(in_dir, paste0(input_id, ".csv"))
  fwrite(recs[, .(species, scientificName = species, decimalLatitude, decimalLongitude,
                  occurrenceStatus = "PRESENT", grid_id)], f)
  cells_log[[input_id]] <<- data.table(input_id = input_id, grid_id = sort(unique(recs$grid_id)))
  list(data_file = file.path("data", "groundTruth", paste0(input_id, ".csv")),
       n_cells = uniqueN(recs$grid_id), n_records = nrow(recs), n_species = uniqueN(recs$species))
}

#' Add design rows for one input: one per fill_plants level (and fit variant)
#'
#' @param set "main" or "extra".
#' @param family Test family.
#' @param group Bird group ("pooled" for the pooled data).
#' @param input_id,info Input id and write_input() summary.
#' @param truth True gamma of the test's species set.
#' @param fit_variants Logical. Also add the gt_fit_variants rows.
#' @param ... Family-specific columns.
add_design <- function(set, family, group, input_id, info, truth, fit_variants = FALSE, ...) {
  fits <- c(all = gt_fit_all, if (fit_variants) gt_fit_variants)
  for (k in names(fits)) for (fp in gt_fill_plants_sets) {
    design[[length(design) + 1]] <<- data.table(
      test_id = paste0(input_id, if (k == "all") "" else paste0("_", k), if (fp) "_fillT" else "_fillF"),
      set = set, family = family, group = group, fill_plants = fp, fit_params = fits[[k]],
      input_id = input_id, data_file = info$data_file, truth_species = truth,
      n_cells = info$n_cells, n_records = info$n_records, n_species = info$n_species, ...)
  }
}
fmt <- function(x) sprintf("%03d", round(100 * x))

#' Per-cell Chao1 completeness, as the pipeline computes it (Morphotype = species)
cell_stats <- function(recs) {
  as.data.table(compute_cell_stats(as.data.frame(recs[, .(grid_id, Morphotype = species)]),
                                   method = "Chao1", verbose = FALSE)$cell_stats)
}

#' Completeness-floor tests of one source dataset (main set)
#' @param src_id Input id of the source dataset (floors are added to it).
#' @param group,truth,recs As add_design() / write_input().
#' @param thr Named minimums (min_occurrences, min_richness).
#' @param ... Columns carried from the source (e.g. quarter).
add_completeness_floors <- function(src_id, group, truth, recs, thr, ...) {
  cs <- cell_stats(recs)
  stats_log[[src_id]] <<- cbind(input_id = src_id, cs)
  base_ok <- cs[n_occurrences >= thr[["min_occurrences"]] & n_species >= thr[["min_richness"]], grid_id]
  for (floor_c in gt_completeness_floors) {
    keep <- intersect(cs[completeness >= floor_c, grid_id], base_ok)
    id   <- paste0(src_id, "_comp", fmt(floor_c))
    if (length(keep) < gt_min_cells) { message("  ", id, ": ", length(keep), " cells pass, skipped"); next }
    add_design("main", "completeness", group, id, write_input(id, recs[grid_id %in% keep]), truth,
               source_input = src_id, completeness_floor = floor_c,
               n_cells_filtered = uniqueN(recs$grid_id) - length(keep),
               min_occurrences = thr[["min_occurrences"]], min_richness = thr[["min_richness"]], ...)
  }
  cs
}

#' Draw n cells with the step 5 site sampler (sample_Sites() + clusterWeights())
#'
#' @param baseProb data.table(grid_id, n) of the group's GBIF cells and records.
#' @param all_coords Matrix of cell centroids (rows as baseProb).
#' @param lvl "random", "low", "medium" or "high".
#' @param n Number of cells.
#' @param seed RNG seed.
#' @return Character / integer vector of grid_id.
draw_cells <- function(baseProb, all_coords, lvl, n, seed) {
  lvl_par <- list(low    = list(diffusion = 250000, start = 50, add = 0.1),
                  medium = list(diffusion = 200000, start = 2,  add = 0.05),
                  high   = list(diffusion = 100000, start = 1,  add = 0.01))
  set.seed(seed)
  w <- if (lvl == "random") rep(1, nrow(baseProb)) else {
    p  <- lvl_par[[lvl]]
    cw <- clusterWeights(baseProb, diffusion = p$diffusion, numberStartSites = p$start,
                         all_coords = all_coords, unique_grid_ids = baseProb$grid_id)
    cw <- cw[match(baseProb$grid_id, cw$grid_id)]
    cw$cluster_weight * baseProb$n + p$add
  }
  sample(baseProb$grid_id, size = min(n, nrow(baseProb)), prob = w)
}

# ═════════════════════════════════════════════════════════════════════════════
# Per group: richness (+ floors), cells, and the extra tests
# ═════════════════════════════════════════════════════════════════════════════
for (g in groups$group) {
  message("== ", g)
  gi   <- match(g, groups$group)
  thr  <- gt_other_thresholds[[g]]
  recs <- gt_records_in_grid(file.path(animals, gbif_of[[g]]), grid_sf)
  message("  GBIF records in the Stage 1 grid: ", nrow(recs), " (", uniqueN(recs$species),
          " species, ", uniqueN(recs$grid_id), " cells)")

  # richness (the group's full data) and its completeness floors
  id <- paste0("gt_", g, "_baseline")
  add_design("main", "richness", g, id, write_input(id, recs), truth_of[[g]], fit_variants = TRUE)
  cs <- add_completeness_floors(id, g, truth_of[[g]], recs, thr)
  base_ok <- cs[n_occurrences >= thr[["min_occurrences"]] & n_species >= thr[["min_richness"]], grid_id]

  # cells: 5 / 10 / 20 / 40 cells, medium / high clustering as a checkerboard
  baseProb   <- recs[, .(n = .N), by = grid_id][order(grid_id)]
  all_coords <- as.matrix(grid_xy[match(baseProb$grid_id, grid_id), .(X, Y)])
  for (si in seq_along(gt_cells_n_sites)) for (r in seq_len(gt_cells_reps)) {
    n_s  <- gt_cells_n_sites[si]
    lvl  <- gt_cells_clustering[(si + r - 2) %% length(gt_cells_clustering) + 1]
    seed <- gt_seed_base + 20000 + 1000 * gi + 100 * si + r
    sel  <- draw_cells(baseProb, all_coords, lvl, n_s, seed)
    id   <- sprintf("gt_%s_cells%02d_r%d", g, n_s, r)
    add_design("main", "cells", g, id, write_input(id, recs[grid_id %in% sel]), truth_of[[g]],
               fit_variants = TRUE, n_sites_design = n_s, clustering = lvl, rep = r, seed = seed)
  }

  # extra: band (no well-sampled and no extremely under-sampled cells)
  for (cap in gt_band_caps[gt_band_caps > gt_band_floor]) {
    keep <- intersect(cs[completeness >= gt_band_floor & completeness < cap, grid_id], base_ok)
    id   <- paste0("gt_", g, "_band", fmt(gt_band_floor), "to", fmt(cap))
    if (length(keep) < gt_min_cells) { message("  ", id, ": ", length(keep), " cells pass, skipped"); next }
    add_design("extra", "band", g, id, write_input(id, recs[grid_id %in% keep]), truth_of[[g]],
               band_floor = gt_band_floor, band_cap = cap,
               min_occurrences = thr[["min_occurrences"]], min_richness = thr[["min_richness"]])
  }

  # extra: endemism blocks (range-data weighted endemism of the cells with GBIF records)
  rng <- unique(fread(file.path(animals, range_of[[g]]), select = c("species", "grid_id")))
  rng[, w := 1 / .N, by = species]
  we  <- rng[, .(weighted_endemism = sum(w)), by = grid_id]
  ranked <- we[grid_id %in% unique(recs$grid_id)][order(-weighted_endemism, grid_id)]
  ranked[, rank := .I]
  last_start <- max(1, ceiling(nrow(ranked) / 2) - floor(gt_block_size / 2))
  starts <- unique(round(seq(1, last_start, length.out = gt_n_blocks)))
  for (b in seq_along(starts)) {
    blk <- ranked[rank >= starts[b] & rank < starts[b] + gt_block_size]
    id  <- sprintf("gt_%s_endem%d_rank%04d", g, b, starts[b])
    add_design("extra", "endemism_blocks", g, id, write_input(id, recs[grid_id %in% blk$grid_id]), truth_of[[g]],
               block = b, rank_from = starts[b], rank_to = max(blk$rank),
               endemism_max = max(blk$weighted_endemism), endemism_min = min(blk$weighted_endemism))
  }

  # extra: clustering (30 cells, random / low / medium / high)
  for (li in seq_along(gt_cluster_levels)) for (r in seq_len(gt_cluster_reps)) {
    lvl  <- gt_cluster_levels[li]
    seed <- gt_seed_base + 1000 * gi + 100 * li + r
    sel  <- draw_cells(baseProb, all_coords, lvl, gt_cluster_n_sites, seed)
    id   <- sprintf("gt_%s_clust_%s_r%d", g, lvl, r)
    add_design("extra", "clustering", g, id, write_input(id, recs[grid_id %in% sel]), truth_of[[g]],
               clustering = lvl, rep = r, seed = seed)
  }
}

# ═════════════════════════════════════════════════════════════════════════════
# Pooled groups: richness ("pooled", all ranked species) and truth_endemism
# ═════════════════════════════════════════════════════════════════════════════
message("== pooled")
rng_all <- rbindlist(lapply(groups$group, function(g)
  unique(fread(file.path(animals, range_of[[g]]), select = c("species", "grid_id")))))
range_size <- rng_all[, .(range_cells = uniqueN(grid_id)), by = species][order(range_cells, species)]
range_size[, quarter := paste0("Q", ceiling(4 * .I / .N))]

# GBIF names -> current GBIF backbone names (cache from birdTaxonSubsets.R, extended here)
pool <- rbindlist(lapply(groups$group, function(g) {
  recs <- gt_records_in_grid(file.path(animals, gbif_of[[g]]), grid_sf)
  cache_f <- file.path(animals, "data", "allBirds_fromRanges", "output",
                       sprintf("gbif_%s_names_current_backbone.csv", g))
  cur <- if (file.exists(cache_f)) fread(cache_f) else data.table(name = character(), accepted = character())
  todo <- setdiff(unique(recs$species), cur$name)
  if (length(todo) && requireNamespace("rgbif", quietly = TRUE)) {
    m <- tryCatch(as.data.table(rgbif::name_backbone_checklist(
      data.frame(name = todo, kingdom = "Animalia", class = "Aves", stringsAsFactors = FALSE),
      checklistKey = "7ddf754f-d193-4cc9-b351-99906754a03b")),   # Catalogue of Life, as in the saved table
      error = function(e) NULL)
    if (!is.null(m)) {
      if (!"species" %in% names(m)) m[, species := NA_character_]
      cur <- rbind(cur, data.table(name = todo, accepted = m$species)); fwrite(cur, cache_f)
    }
  }
  recs[, species := { a <- cur$accepted[match(species, cur$name)]; fifelse(is.na(a), species, a) }]
  recs[, group := g]
}))
n_unranked <- uniqueN(pool[!species %in% range_size$species, species])
message("  pooled GBIF species: ", uniqueN(pool$species), " (", n_unranked,
        " not in the range data, left out of the pooled tests)")
pool <- pool[species %in% range_size$species]

for (q in c("all", "Q1", "Q2", "Q3", "Q4")) {
  spp  <- if (q == "all") range_size$species else range_size[quarter == q, species]
  id   <- if (q == "all") "gt_pooled_baseline" else paste0("gt_pooled_species_", q)
  fam  <- if (q == "all") "richness" else "truth_endemism"
  recs <- pool[species %in% spp]
  add_design("main", fam, "pooled", id, write_input(id, recs), length(spp), fit_variants = TRUE,
             quarter = q, truth_mean_range_cells = mean(range_size[species %in% spp, range_cells]),
             range_cells_min = min(range_size[species %in% spp, range_cells]),
             range_cells_max = max(range_size[species %in% spp, range_cells]))
  add_completeness_floors(id, "pooled", length(spp), recs, gt_other_thresholds$pooled, quarter = q)
}
fwrite(range_size, file.path(out_dir, "bird_species_range_quarters.csv"))

# ── Write the design ─────────────────────────────────────────────────────────────
design <- rbindlist(design, fill = TRUE)
stopifnot(!anyDuplicated(design$test_id))
fwrite(design, file.path(out_dir, "bird_test_design.csv"))
fwrite(rbindlist(cells_log), file.path(out_dir, "bird_test_cells.csv"))
fwrite(rbindlist(stats_log), file.path(out_dir, "bird_gbif_cell_stats.csv"))
message("Design: ", nrow(design), " model runs (", uniqueN(design$input_id), " input files) -> ",
        file.path(out_dir, "bird_test_design.csv"))
print(design[, .(runs = .N, inputs = uniqueN(input_id), fill_F = sum(!fill_plants), fill_T = sum(fill_plants),
                 cells_min = min(n_cells), cells_max = max(n_cells)), by = .(set, family)])
