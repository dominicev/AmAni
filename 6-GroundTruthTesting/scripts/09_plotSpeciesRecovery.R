# 09_plotSpeciesRecovery.R — Stage 6: recovery of total expected species, birds
#
# Bird counterpart of total_expected_species_recovery.svg from
# 5-SensitivityTesting/scripts/7-PredictiveModel.R: the predicted total
# (surrogate + sampling extension) of each run with its 95% prediction
# interval, against the median Chao1 cell completeness of the sample (jittered),
# one facet per fill_plants level. As the organisms' true richness differs, y
# is the proportional error (estimate / truth - 1; dashed line at 0), on an
# axis linear from -1 to 1 and logarithmic above. Points are coloured by
# organism (antbirds, finches, tyrannidae, all birds) instead of comp_spread;
# the legend gives each organism's true richness and endemism (mean range
# size, in grid cells of the whole range map). "All birds" holds the pooled
# runs and, as triangles, the sum of the three organisms' runs that share the
# same settings (see below).
#
# Runs: every test with all three fit parameters (the extension needs them)
# and a total estimate, main and extra sets. Runs whose truth is not the whole
# organism (the truth_endemism range-size quarters, and completeness tests
# drawn from them) are left out, as the step 5 figure keeps only runs at the
# baseline truth.
#
# Output (6-GroundTruthTesting/output/accuracy/):
#   bird_total_expected_species_recovery.svg / .png
#
# Usage: after 06_analyseBirdTestAccuracy.R
#   Rscript 6-GroundTruthTesting/scripts/09_plotSpeciesRecovery.R

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
      dirname(rstudioapi::getSourceEditorContext()$path) else
      file.path(getwd(), "6-GroundTruthTesting", "scripts")
  source(file.path(here, "utils", "gt_helpers.R"), local = globalenv())
})
suppressMessages({
  library(data.table)
  library(ggplot2)
})
gt_root <- gt_project_root()
out_dir <- file.path(gt_root, "6-GroundTruthTesting", "output")
acc_dir <- file.path(out_dir, "accuracy")
animals <- file.path(gt_root, "2-ModellingAnimals")

# ── Organisms: true richness and endemism from the range maps ───────────────────
# As 06_analyseBirdTestAccuracy.R: range size = cells of the whole range map;
# the truth set = species with range in the Stage 1 grid (pooled = the species
# of bird_species_range_quarters.csv).
runs     <- as.data.table(gt_bird_runs())
range_of <- runs[dataset == "ranges", setNames(data_file, group)]
grid_ids <- gt_stage1_grid(gt_root)$grid_id
rng <- rbindlist(lapply(names(range_of), function(g)
  unique(fread(file.path(animals, range_of[[g]]), select = c("species", "grid_id")))[, group := g]))
range_cells <- rng[, .(range_cells = uniqueN(grid_id)), by = species]
truth_spp <- unique(rng[grid_id %in% grid_ids, .(group, species)])
quarters  <- fread(file.path(out_dir, "bird_species_range_quarters.csv"))
truth_spp <- rbind(truth_spp, data.table(group = "pooled", species = unique(quarters$species)))
truth_spp[range_cells, range_cells := i.range_cells, on = "species"]
org <- truth_spp[, .(truth = uniqueN(species), mean_range = mean(range_cells)), by = group]

org_levels <- c("antbirds", "finches", "tyrannidae", "pooled")
org_labels <- c(antbirds = "Antbirds", finches = "Finches", tyrannidae = "Tyrannidae", pooled = "All birds (pooled)")
org_cols   <- c(antbirds = "#E69F00", finches = "#009E73", tyrannidae = "#0072B2", pooled = "#CC79A7")  # Okabe-Ito
org <- org[match(org_levels, group)]
print(org)

# ── Runs ────────────────────────────────────────────────────────────────────────
d <- fread(file.path(acc_dir, "bird_accuracy_data.csv"), na.strings = c("", "NA"))
d <- d[!is.na(report) & fit_params == "amplitude, meanlog, sdlog" & is.finite(total_estimate) &
         is.finite(chao1_comp_median)]
d[org, org_truth := i.truth, on = "group"]
n_other <- d[truth_species != org_truth, .N]
d <- d[truth_species == org_truth]
message("Recovery plot: ", nrow(d), " runs; ", n_other, " runs with a partial truth (range-size quarters) excluded.")
if (d[truth_species != org_truth | is.na(org_truth), .N]) stop("Truth of the runs does not match the range maps.")

# ── All birds: the three organisms run with the same settings, combined ─────────
# For every test run on antbirds, finches and tyrannidae with the same settings
# (test_id without the group name; endemism blocks matched by block number, as
# each organism's blocks start at its own rank), the three totals and their PI
# bounds are summed and compared with the pooled truth (172 + 25 + 310 = 507
# species). x = mean of the three samples' median Chao1 completeness. These
# combined cases are added to the pooled runs; they repeat the organisms' own
# runs, so they are not independent of them.
d[, match_key := gsub("_rank[0-9]+", "", mapply(function(id, g) sub(g, "", id, fixed = TRUE), test_id, group))]
three <- setdiff(org_levels, "pooled")
comb <- d[group %in% three, if (uniqueN(group) == length(three) && .N == length(three))
  .(total_estimate = sum(total_estimate), total_lower = sum(total_lower), total_upper = sum(total_upper),
    chao1_comp_median = mean(chao1_comp_median)), by = .(match_key, fill_plants)]
comb[, `:=`(group = "pooled", truth_species = org[group == "pooled", truth], case = "Sum of the three organisms")]
message("Combined three-organism cases added to the pooled group: ", nrow(comb))
d[, case := "Single run"]
d <- rbind(d[, .(group, fill_plants, truth_species, total_estimate, total_lower, total_upper, chao1_comp_median, case)],
           comb[, .(group, fill_plants, truth_species, total_estimate, total_lower, total_upper, chao1_comp_median, case)])

# ── Proportional error (estimate / truth - 1) ───────────────────────────────────
d[, `:=`(err = total_estimate / truth_species - 1, err_lwr = total_lower / truth_species - 1,
         err_upr = total_upper / truth_species - 1)]
org_lab <- sprintf("%s\n%s species, mean range\n%s cells", c(org_labels[three], "All birds (pooled runs +\nsums of the three)"),
                   org$truth, format(round(org$mean_range), big.mark = ",", trim = TRUE))
names(org_lab) <- org$group
d[, organism := factor(group, levels = org_levels, labels = org_lab[org_levels])]
d[, case := factor(case, levels = c("Single run", "Sum of the three organisms"))]
d[, fill_plants := factor(fill_plants, levels = c(FALSE, TRUE))]
set.seed(4172)
d[, comp_median_j := chao1_comp_median + runif(.N, -0.02, 0.02)]

# PI coverage per organism and fill level (printed)
cov <- d[is.finite(err_lwr), .(n = .N, median_error = median(err),
                               pct_true_in_PI = 100 * mean(err_lwr <= 0 & fifelse(is.finite(err_upr), err_upr, Inf) >= 0)),
         by = .(fill_plants, group, case)][order(fill_plants, group, case)]
print(cov)

# Y axis as the other bird figures: linear from -1 to 1, log above 1
y_trans <- scales::trans_new("lin_log", transform = function(y) ifelse(y > 1, 1 + log(pmax(y, 1)), y),
                             inverse = function(t) ifelse(t > 1, exp(t - 1), t))
y_breaks <- c(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20, 50, 100)

cols <- setNames(org_cols[org_levels], org_lab[org_levels])
p <- ggplot(d, aes(comp_median_j, err, color = organism, shape = case)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_linerange(aes(ymin = err_lwr, ymax = err_upr), alpha = 0.3) +
  geom_point(size = 1.5, alpha = 0.5) +
  facet_wrap(~ fill_plants, labeller = label_both) +
  scale_y_continuous(trans = y_trans, breaks = y_breaks, labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE)) +
  scale_color_manual(values = cols) +
  scale_shape_manual(values = c("Single run" = 16, "Sum of the three organisms" = 17)) +
  guides(color = guide_legend(order = 1, keyheight = unit(1.1, "cm"), override.aes = list(alpha = 1, size = 2.5)),
         shape = guide_legend(order = 2, override.aes = list(alpha = 1, size = 2.5))) +
  labs(x = "Median Chao1 cell completeness (jittered)",
       y = "Proportional error of the predicted total\n(estimate / true richness \u2212 1)",
       color = "Organism (true richness,\nendemism)", shape = NULL,
       title = "Recovery of total expected species, birds (surrogate + sampling extension)",
       subtitle = paste0("Lines = 95% PI (lower \u2265 observed richness; upper capped at max(6\u00d7 partial gamma, total)); ",
                         "dashed = true richness.\nGBIF samples, all three fit parameters; runs with a range-size-quarter ",
                         "truth excluded. Axis linear from \u22121 to 1, logarithmic above.")) +
  theme_minimal(base_size = 11) +
  theme(plot.subtitle = element_text(size = 9.5))

for (ext in c("svg", "png")) {
  f <- file.path(acc_dir, paste0("bird_total_expected_species_recovery.", ext))
  tryCatch(ggsave(f, p, width = 10.5, height = 6, dpi = 150),
           error = function(e) warning("could not write ", f, " (open in another program?): ", conditionMessage(e),
                                       call. = FALSE))
}
message("Wrote ", file.path(acc_dir, "bird_total_expected_species_recovery.svg / .png"))
