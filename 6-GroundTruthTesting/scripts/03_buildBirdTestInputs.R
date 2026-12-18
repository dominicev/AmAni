# 03_buildBirdTestInputs.R — Stage 6, ground-truth test 2: build the GBIF test inputs
#
# Builds the input file of every filtering / sampling test of the three GBIF bird
# datasets (antbirds, finches, tyrannidae) and the design table that
# 04_runBirdTests.R runs and 05_compareBirdTests.R evaluates. Nothing is modelled
# here.
#
# All selection (filtering cells, sampling cells, sampling species) is done HERE,
# on the GBIF records that fall in the Stage 1 grid (the only records the model
# uses). Every test is then run with the model's own filters OFF, so each input
# file is exactly what the model sees.
#
# Test families (one row per test in the design table; truth = range-map gamma):
#
#  baseline      no filtering                                    x fill_plants T/F
#  completeness  keep cells with Chao1 completeness >= c,        x fill_plants T/F
#                c in gt_min_completeness. Same rule as Track A of the Stage 2
#                filter (animalFilterType "extraStrict"): completeness >= c AND
#                records >= min_occurrences AND species >= min_richness
#                (gt_other_thresholds: 20 records and 6 species; finches 5 and 3).
#                Completeness from compute_cell_stats()
#                (2-ModellingAnimals/scripts/utils/computeCellStats.R), as in
#                the pipeline.
#  band          "insect-like" sampling: no well-sampled cells and no extremely
#                under-sampled cells. Keep cells with gt_band_floor <= completeness
#                < cap, cap in gt_band_caps (same min_occurrences / min_richness).
#                                                                x fill_plants T/F
#  endemism      blocks of gt_block_size cells ranked by weighted endemism (high
#                to low), gt_n_blocks blocks spaced evenly from the top block to
#                the block centred on the median cell. Weighted endemism of a cell
#                = sum of 1 / range size (cells) of the group's species there,
#                from the RANGE data (the "true" community, as step 5 computes it
#                from its truth datasets). Ranked: cells with GBIF records.
#  species       the three groups POOLED; species ranked by Amazon range size
#                (cells occupied in the range data) and split into quarters
#                (Q1 = smallest ranges = most endemic). One test per quarter plus
#                one with all ranked species. GBIF names are resolved to current
#                GBIF backbone names (as in the range data) so both sides use
#                one taxonomy; GBIF species with no range data cannot be ranked
#                and are left out. Truth = range species in the set.
#  clustering    gt_cluster_n_sites cells drawn from the cells with GBIF records,
#                as in step 5 (5-SensitivityTesting/scripts/utils/samplingFunctions.R,
#                sample_Sites() + clusterWeights()): "random" = equal weights;
#                "low" / "medium" / "high" = distance-decay weights around 50 / 2 /
#                1 start cells (diffusion 250 / 200 / 100 km) times the cell's
#                record count, plus 0.1 / 0.05 / 0.01. gt_cluster_reps
#                replicates per level, fixed seeds.
#
# Families other than baseline / completeness / band use fill_plants = TRUE.
#
# Output:
#   2-ModellingAnimals/data/groundTruth/<input_id>.csv  one input per data set
#     (species, scientificName, decimalLatitude, decimalLongitude,
#      occurrenceStatus, grid_id)
#   6-GroundTruthTesting/output/bird_test_design.csv    one row per model run
#   6-GroundTruthTesting/output/bird_test_cells.csv     cells of every input
#   6-GroundTruthTesting/output/bird_gbif_cell_stats.csv per-cell completeness
#
# Usage: from RStudio (source the file) or
#   Rscript 6-GroundTruthTesting/scripts/03_buildBirdTestInputs.R

# ── Settings (kept if already set before this file is sourced) ──────────────────
if (!exists("gt_min_completeness")) gt_min_completeness <- c(0.85, 0.75, 0.65, 0.55, 0.45, 0.35)
if (!exists("gt_band_caps"))        gt_band_caps        <- c(0.85, 0.75, 0.65, 0.55, 0.45, 0.35)
if (!exists("gt_band_floor"))       gt_band_floor       <- 0.15
if (!exists("gt_other_thresholds")) gt_other_thresholds <- list(   # cell minimums for completeness and band tests
  antbirds   = c(min_occurrences = 20, min_richness = 6),
  finches    = c(min_occurrences = 5,  min_richness = 3),   # fewer species per cell
  tyrannidae = c(min_occurrences = 20, min_richness = 6))
if (!exists("gt_fill_plants_sets")) gt_fill_plants_sets <- c(TRUE, FALSE)
if (!exists("gt_block_size"))       gt_block_size       <- 30
if (!exists("gt_n_blocks"))         gt_n_blocks         <- 6
if (!exists("gt_cluster_levels"))   gt_cluster_levels   <- c("random", "low", "medium", "high")
if (!exists("gt_cluster_reps"))     gt_cluster_reps     <- 5
if (!exists("gt_cluster_n_sites"))  gt_cluster_n_sites  <- 30
if (!exists("gt_seed_base"))        gt_seed_base        <- 60000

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

design <- list(); cells_log <- list(); stats_log <- list()

# Write one input file; return its summary
write_input <- function(input_id, recs) {
  f <- file.path(in_dir, paste0(input_id, ".csv"))
  fwrite(recs[, .(species, scientificName = species, decimalLatitude, decimalLongitude,
                  occurrenceStatus = "PRESENT", grid_id)], f)
  cells_log[[input_id]] <<- data.table(input_id = input_id, grid_id = sort(unique(recs$grid_id)))
  list(data_file = file.path("data", "groundTruth", paste0(input_id, ".csv")),
       n_cells = uniqueN(recs$grid_id), n_records = nrow(recs), n_species = uniqueN(recs$species))
}
add_design <- function(family, group, input_id, info, truth, fills = TRUE, ...) {
  for (fp in fills) {
    design[[length(design) + 1]] <<- data.table(
      test_id = paste0(input_id, if (fp) "_fillT" else "_fillF"), family = family, group = group,
      fill_plants = fp, input_id = input_id, data_file = info$data_file, truth_species = truth,
      n_cells = info$n_cells, n_records = info$n_records, n_species = info$n_species, ...)
  }
}
fmt <- function(x) sprintf("%03d", round(100 * x))

for (g in groups$group) {
  message("== ", g)
  thr  <- gt_other_thresholds[[g]]
  recs <- gt_records_in_grid(file.path(animals, gbif_of[[g]]), grid_sf)
  message("  GBIF records in the Stage 1 grid: ", nrow(recs), " (", uniqueN(recs$species),
          " species, ", uniqueN(recs$grid_id), " cells)")

  # Per-cell completeness, as in the pipeline (Morphotype = species)
  cs <- as.data.table(compute_cell_stats(as.data.frame(recs[, .(grid_id, Morphotype = species)]),
                                         method = "Chao1", verbose = FALSE)$cell_stats)
  stats_log[[g]] <- cbind(group = g, cs)
  base_ok <- cs[n_occurrences >= thr[["min_occurrences"]] & n_species >= thr[["min_richness"]], grid_id]

  # baseline
  info <- write_input(paste0("gt_", g, "_baseline"), recs)
  add_design("baseline", g, paste0("gt_", g, "_baseline"), info, truth_of[[g]], fills = gt_fill_plants_sets)

  # completeness
  for (cmin in gt_min_completeness) {
    keep <- intersect(cs[completeness >= cmin, grid_id], base_ok)
    id   <- paste0("gt_", g, "_comp", fmt(cmin))
    if (!length(keep)) { message("  ", id, ": no cells pass, skipped"); next }
    add_design("completeness", g, id, write_input(id, recs[grid_id %in% keep]), truth_of[[g]],
               fills = gt_fill_plants_sets, min_completeness = cmin,
               min_occurrences = thr[["min_occurrences"]], min_richness = thr[["min_richness"]])
  }

  # band (no well-sampled and no extremely under-sampled cells)
  for (cap in gt_band_caps[gt_band_caps > gt_band_floor]) {
    keep <- intersect(cs[completeness >= gt_band_floor & completeness < cap, grid_id], base_ok)
    id   <- paste0("gt_", g, "_band", fmt(gt_band_floor), "to", fmt(cap))
    if (!length(keep)) { message("  ", id, ": no cells pass, skipped"); next }
    add_design("band", g, id, write_input(id, recs[grid_id %in% keep]), truth_of[[g]],
               fills = gt_fill_plants_sets, band_floor = gt_band_floor, band_cap = cap,
               min_occurrences = thr[["min_occurrences"]], min_richness = thr[["min_richness"]])
  }

  # endemism blocks (range-data weighted endemism of the cells with GBIF records)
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
    add_design("endemism", g, id, write_input(id, recs[grid_id %in% blk$grid_id]), truth_of[[g]],
               block = b, rank_from = starts[b], rank_to = max(blk$rank),
               endemism_max = max(blk$weighted_endemism), endemism_min = min(blk$weighted_endemism))
  }

  # clustering (step 5 sample_Sites() / clusterWeights())
  baseProb <- recs[, .(n = .N), by = grid_id][order(grid_id)]
  xy <- grid_xy[match(baseProb$grid_id, grid_id)]
  all_coords <- as.matrix(xy[, .(X, Y)])
  lvl_par <- list(low    = list(diffusion = 250000, start = 50, add = 0.1),
                  medium = list(diffusion = 200000, start = 2,  add = 0.05),
                  high   = list(diffusion = 100000, start = 1,  add = 0.01))
  for (li in seq_along(gt_cluster_levels)) {
    lvl <- gt_cluster_levels[li]
    for (r in seq_len(gt_cluster_reps)) {
      seed <- gt_seed_base + 1000 * match(g, groups$group) + 100 * li + r
      set.seed(seed)
      if (lvl == "random") {
        w <- rep(1, nrow(baseProb))
      } else {
        p  <- lvl_par[[lvl]]
        cw <- clusterWeights(baseProb, diffusion = p$diffusion, numberStartSites = p$start,
                             all_coords = all_coords, unique_grid_ids = baseProb$grid_id)
        cw <- cw[match(baseProb$grid_id, cw$grid_id)]
        w  <- cw$cluster_weight * baseProb$n + p$add
      }
      n_s <- min(gt_cluster_n_sites, nrow(baseProb))
      sel <- sample(baseProb$grid_id, size = n_s, prob = w)
      sel_xy <- all_coords[match(sel, baseProb$grid_id), , drop = FALSE]
      id <- sprintf("gt_%s_clust_%s_r%d", g, lvl, r)
      add_design("clustering", g, id, write_input(id, recs[grid_id %in% sel]), truth_of[[g]],
                 clustering = lvl, rep = r, seed = seed,
                 mean_nn_km = mean(apply(as.matrix(dist(sel_xy)) + diag(Inf, n_s), 1, min)) / 1000)
    }
  }
}

# ── Species quarters (three groups pooled) ───────────────────────────────────────
message("== species quarters (pooled)")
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
      data.frame(name = todo, kingdom = "Animalia", class = "Aves", stringsAsFactors = FALSE))),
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
        " not in the range data, left out of the species tests)")
pool <- pool[species %in% range_size$species]

for (q in c("all", "Q1", "Q2", "Q3", "Q4")) {
  spp <- if (q == "all") range_size$species else range_size[quarter == q, species]
  id  <- paste0("gt_pooled_species_", q)
  add_design("species", "pooled", id, write_input(id, pool[species %in% spp]), length(spp),
             quarter = q, range_cells_min = min(range_size[species %in% spp, range_cells]),
             range_cells_max = max(range_size[species %in% spp, range_cells]))
}
fwrite(range_size, file.path(out_dir, "bird_species_range_quarters.csv"))

# ── Write the design ─────────────────────────────────────────────────────────────
design <- rbindlist(design, fill = TRUE)
fwrite(design, file.path(out_dir, "bird_test_design.csv"))
fwrite(rbindlist(cells_log), file.path(out_dir, "bird_test_cells.csv"))
fwrite(rbindlist(stats_log), file.path(out_dir, "bird_gbif_cell_stats.csv"))
message("Design: ", nrow(design), " model runs (", uniqueN(design$input_id), " input files) -> ",
        file.path(out_dir, "bird_test_design.csv"))
print(design[, .(runs = .N, inputs = uniqueN(input_id), cells_min = min(n_cells), cells_max = max(n_cells)),
             by = .(family, group)])
