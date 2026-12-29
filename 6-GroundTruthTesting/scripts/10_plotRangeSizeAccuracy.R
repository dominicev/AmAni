# 10_plotRangeSizeAccuracy.R — Stage 6: reconstructed vs true range sizes of the birds
#
# Bird counterpart of the range-size accuracy figure of
# 5-SensitivityTesting/scripts/9-PlotParameterEffects.R, with the same
# reconstruction, descriptors and panels (5-SensitivityTesting/scripts/utils/
# rangeSizeAccuracy.R). For every run of the four fit_params variants (richness,
# truth_endemism and cells tests of the main set) the range-size distribution given
# to the animals is rebuilt from the fitted delta_meanlog and ratio_sdlog in its
# gamma report, and compared with the range-map sizes of the test's true species.
#
# The truth is independent of the plant data, unlike in the simulations. Range maps
# are filled outlines, so filled plant ranges are the like-for-like comparison.
# True sizes are counted in the Stage 1 grid cells, the cells plant ranges are
# counted in (a bird's range outside them cannot be reconstructed).
#
# Runs whose requested shape could not be fitted keep the plant shape, as in the
# model, and stay in. (08_plotParameterEffects.R leaves them out.) Every input is
# drawn at both fill levels and all four fit settings. The tests share species:
# there are only eight true distributions (three groups, pooled, four quarters).
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_range_size_accuracy.png / .pdf / .svg
#   bird_range_size_accuracy_stats.csv   medians per family x setting x descriptor
#   bird_range_size_accuracy_data.csv    one row per run
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/10_plotRangeSizeAccuracy.R

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
  source(file.path(here, "utils", "gt_plot_helpers.R"), local = globalenv())
})
gt_root <- gt_project_root()
source(file.path(gt_root, "5-SensitivityTesting", "scripts", "utils", "rangeSizeAccuracy.R"))
out_dir   <- file.path(gt_root, "6-GroundTruthTesting", "output")
acc_dir   <- file.path(out_dir, "accuracy")
animals   <- file.path(gt_root, "2-ModellingAnimals")
data_file <- file.path(acc_dir, "bird_accuracy_data.csv")

# ── Runs ────────────────────────────────────────────────────────────────────────
d <- fread(data_file, na.strings = c("", "NA"))
d <- d[!is.na(report) & set == "main" & family %in% c("richness", "truth_endemism", "cells")]
d[, `:=`(fill_plants = as.character(fill_plants), x = fit_params)]
message("Pairing fill_plants levels and fit settings:")
d <- gt_pair_samples(d, by_x = TRUE)

# bird_accuracy_data.csv holds the shape shift of the all-three runs only (it comes
# from the extension report), so it is read from every run's gamma report
shifts <- vapply(seq_len(nrow(d)), function(i) {
  x <- readLines(file.path(out_dir, "tests", d$test_id[i], "animal_model", d$report[i]), warn = FALSE)
  c(gt_num_after(x, "^delta_meanlog:"), gt_num_after(x, "^ratio_sdlog:"))
}, numeric(2))
stopifnot(d[, all(is.na(delta_meanlog) | abs(delta_meanlog - shifts[1, ]) < 1e-4)])
d[, `:=`(delta_meanlog = shifts[1, ], ratio_sdlog = shifts[2, ])]

# ── Truth: range-map sizes of each test's species set ───────────────────────────
# Date of the oldest run, from its report name (gamma_richnessfromSPRICH.YYYYMMDD_HHMMSS.txt)
oldest_run <- min(as.POSIXct(sub("^.*\\.(\\d{8}_\\d{6})\\.txt$", "\\1", d$report), format = "%Y%m%d_%H%M%S"))
plant_list <- lapply(c("FALSE" = "FALSE", "TRUE" = "TRUE"), function(fp)
  load_plant_ranges(fp, data_file, file.path(gt_root, "1-FilteringPlantData", "output"), runs_since = oldest_run))
runs     <- as.data.table(gt_bird_runs())[dataset == "ranges"]
ranges   <- rbindlist(lapply(seq_len(nrow(runs)), function(k)
  unique(fread(file.path(animals, runs$data_file[k]), select = c("species", "grid_id")))[, group := runs$group[k]]))
ranges   <- ranges[grid_id %in% plant_list[["TRUE"]]$grid_ids, .(num_grid_cells = .N), by = .(group, species)]
quarters <- fread(file.path(out_dir, "bird_species_range_quarters.csv"))

#' True range-size distribution of a test (species sets as truth_of() in 06)
#' @param truth_name "<group>" or "pooled.<all or quarter>".
#' @return list: x (ascending range sizes) and n (species).
truth_ranges <- function(truth_name) {
  parts <- strsplit(truth_name, ".", fixed = TRUE)[[1]]
  sizes <- if (parts[1] != "pooled") ranges[group == parts[1], num_grid_cells] else
    ranges[species %in% (if (parts[2] == "all") quarters$species else quarters[quarter == parts[2], species]), num_grid_cells]
  tab <- table(sizes)
  list(x = as.integer(names(tab)), n = as.integer(tab))
}
d[, truth := fifelse(group == "pooled", paste0("pooled.", fifelse(is.na(quarter), "all", quarter)), group)]
truth_list <- sapply(unique(d$truth), truth_ranges, simplify = FALSE)
n_true <- vapply(truth_list, function(tr) sum(tr$n), 1)
if (any(n_true[d$truth] != d$truth_species)) stop("A test's truth species count differs from its range-map species set.")
message("True species per distribution: ", paste(names(n_true), n_true, sep = " = ", collapse = ", "))

# ── Accuracy, figure and tables ─────────────────────────────────────────────────
range_acc <- add_range_accuracy(d[, .(test_id, input_id, family, group, quarter, truth, fit_params, fill_plants,
                                      animal_fit_stage, delta_meanlog, ratio_sdlog)], truth_list, plant_list)
rf <- range_figure(range_acc, paste0("n = ", uniqueN(d$input_id), " GBIF bird samples, each run with every setting;\n",
                                     length(truth_list), " true distributions, from range maps. Range maps are\n",
                                     "filled outlines, so filled plant ranges are the\nlike-for-like comparison."))
gt_save_figure(rf$fig, file.path(acc_dir, "bird_range_size_accuracy"), rf$w, rf$h)

range_stats <- rbind(summarise_range_accuracy(copy(range_acc$runs)[, family := "all"], c("family", "fill_plants", "fit_params")),
                     summarise_range_accuracy(range_acc$runs, c("family", "fill_plants", "fit_params")))
fwrite(range_stats, file.path(acc_dir, "bird_range_size_accuracy_stats.csv"))
fwrite(range_acc$runs, file.path(acc_dir, "bird_range_size_accuracy_data.csv"))
print(dcast(range_stats, family + fill_plants + fit_params ~ factor(measure, levels = names(range_measures)),
            value.var = "median")[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
print(range_acc$runs[, .(runs_over_grid = round(mean(share_over > 0), 2), max_share_over = round(max(share_over), 2)), by = .(fill_plants, fit_params)])
