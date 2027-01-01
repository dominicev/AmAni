
source("scripts/utils/helpers.R")
source("scripts/utils/computeCellStats.R")

fillingScriptDir <- paste0(dirname(getwd()), "/1-FilteringPlantData/scripts")
source(paste0(fillingScriptDir, "/computeCompleteness.R"))
source(paste0(fillingScriptDir, "/fillingRanges.R"))

modelAnimal<-function(
    animal_occurrenceData,
    fill_animals = FALSE,
    alphaRichnessMethod = "empirical",
  diagnostic =FALSE, #Set to TRUE if you want animalAnalysis to check that it's working
  spatial = "explicit", #If set to NULL, species will be simulated in any grid cell. The default option prefers grid cells where there are a lot of plant data
  redoeverything = FALSE, #if TRUE it will recalculate raw endemism and plant_richness. The latter takes a while
  customScale = NULL, #Alternatively, set to a numeric value between 0 and 1. This will skip calculation of upper and lower bounds and should only be used for troubleshooting. The default value will calculate the scaling factor for you (which is the crux of the analysis)
  fit_params = c("amplitude"), #Which log-normal parameters to estimate from the animal data.
  # Subset of c("amplitude", "meanlog", "sdlog"):
  #   "amplitude" — scale total species count (always included; existing behaviour)
  #   "meanlog"   — shift the distribution's location (range sizes)
  #   "sdlog"     — rescale the distribution's spread (endemic-vs-widespread ratio)
  # Parameters not listed are inherited from the plant fit.
  # Examples:
  #   c("amplitude")                   — current default (amplitude only)
  #   c("amplitude", "meanlog")        — amplitude + location shift
  #   c("amplitude", "meanlog", "sdlog") — fit all three parameters
  estimateBounds = .amani_estimateBounds #TRUE or FALSE...FALSE speeds up everything 3-fold but then no error ranges will be estimated
  
){
  # Clear stale objects from previous organisms so nothing carries over
  # plant_richness is NOT cleared here — it's organism-independent and expensive
  # to compute. It IS plant-data-type dependent (filled vs unfilled), so
  # compute_plant_richness() guards reuse with .plant_richness_fill_state and
  # reloads/recomputes from the correct cache when fill_plants changes.
  stale <- c("scaled_results", "animal_endemism_filtered", "overlap_bbox",
             "animal_endemism_grid", "animal_endemism",
             "combined_endemism", "scaling_factors", "ratio_median",
             "fit_pred_shifted", "lognorm_fit_animal",
             ".amani_delta_meanlog", ".amani_ratio_sdlog", ".amani_plant_mdd_meanlog",
             ".amani_filled_species", ".amani_amazon_n_cells",
             # Set conditionally (or via <<-) and later tested with exists():
             # a leftover would be silently mistaken for the current run's.
             ".amani_filter_summary", ".amani_standin_cells", "gammaRichnessFromSamplingModel",
             "gammaRichnessFromSamplingModel_best", "simulated_occurrence_dt",
             "endemism_r2", "scaled_endemism_median", "scaled_endemism_ci")
  for (v in stale) if (exists(v, envir = .GlobalEnv)) rm(list = v, envir = .GlobalEnv)

  # Push parameters to global env so sourced scripts can see them
  animal_grid_data <<- animal_occurrenceData
  diagnostic <<- diagnostic
  spatial <<- spatial
  redoeverything <<- redoeverything
  customScale <<- customScale
  .amani_fit_params <<- fit_params
  .amani_estimateBounds <<- estimateBounds

  # ── Combined cell filter ─────────────────────────────────────────────
  #
  # Two tracks of cells are kept:
  #
  # Track A — "Well-sampled": cells with adequate sampling completeness.
  #   Requires: Chao1 completeness >= min_completeness,
  #             occurrences      >= min_occurrences,
  #             observed species >= min_richness,
  #             AND richness     <= outlier cutoff (see max_richness below).
  #
  # Track B — "Super-diverse": cells with very high richness that may be
  #   under-sampled but are too important to discard.
  #   Requires: richness > 97th percentile AND <= outlier cutoff.
  #   Cells above the outlier cutoff are treated as true outliers
  #   (likely data artefacts) and dropped.
  #
  # Filter parameters:
  #   min_completeness  Sampling completeness (0–1). Set to "auto" to estimate
  #                     from the data, or a numeric value to override.
  #                     Default "auto". Interpretation depends on the
  #                     completeness method (see .amani_completenessMethod).
  #
  # Global parameter .amani_completenessMethod controls which completeness
  # estimator is used:
  #   "Chao1"      (default) S_obs / S_Chao1. Uses singletons & doubletons.
  #   "ACE"        Abundance-based Coverage Estimator. Uses rare species
  #                (abundance <= 10) for a more stable estimate.
  #   "Coverage"   Bias-corrected Good-Turing sample coverage (Chao & Jost
  #                2012). Measures probability a new individual belongs to
  #                an already-observed species. Only applied to cells whose
  #                observed richness >= min_richness. Note: auto-estimation
  #                of min_completeness via relative gap is not available with
  #                this method (falls back to default threshold).
  #   "Chao1, ACE" Cells are well-sampled if they pass the completeness
  #                threshold under EITHER Chao1 OR ACE (union — more
  #                inclusive than either method alone).
  #   "all"        Cells are well-sampled if they pass the completeness
  #                threshold under Chao1, ACE, OR Coverage (union). Coverage
  #                is only evaluated for cells with richness >= min_richness.
  #   min_occurrences   Minimum occurrences per cell. Set to "auto" to
  #                     estimate from the discovery rate curve, or numeric to
  #                     override. Default "auto".
  #   min_richness      Minimum observed species. This should be set manually
  #                     as a very conservative estimate of the minimum species
  #                     count one would expect in the least diverse region of
  #                     the Amazon, including deforested areas. Default 20.
  #   max_richness      Maximum plausible species richness per grid cell.
  #                     If NULL (default), the 99.9th percentile of observed
  #                     richness is used. If a positive number, that value is
  #                     used directly as the outlier cutoff — any cell with
  #                     more species is dropped. This is useful when you have
  #                     a domain-informed upper bound on how many species
  #                     could realistically occur in a single grid cell.
  #
  # Global parameter .amani_animalFilterType controls which filtering tracks
  # are applied:
  #   "balanced"    (default) Track A + Track B, with 30-cell safety guard.
  #   "strict"      Track A only (no super-diverse rescue), 30-cell guard.
  #   "extraStrict" Track A only, AND the 30-cell minimum is ignored.
  #   "NONE"        No cell filtering (the manager sets min_occurrences = 0).
  #                 With completenessStandIn = TRUE, sites without abundance
  #                 data are still flagged for the sampling extension model.
  # ─────────────────────────────────────────────────────────────────────
  run_filter <- if (exists(".amani_min_occurrences", envir = .GlobalEnv)) {
    # "auto" or a positive number both trigger filtering
    val <- .amani_min_occurrences
    !is.null(val) && (identical(val, "auto") || (is.numeric(val) && val > 0))
  } else {
    FALSE
  }

  if (run_filter && exists("animal_grid", envir = .GlobalEnv)) {

    # --- Per-cell statistics (computed first; needed by auto-estimation) ---
    # Delegated to compute_cell_stats() (scripts/utils/computeCellStats.R).
    # Returns spp_abund (long: site × species abundance) and cell_stats
    # (wide: richness estimate and completeness per site).
    .amani_completeness_method <- if (exists(".amani_completenessMethod", envir = .GlobalEnv)) .amani_completenessMethod else "Chao1"

    # Determine which individual estimators to run. Accepts a single string
    # ("Chao1", "ACE", "Coverage", "all"), or a character vector of methods
    # (e.g. c("Chao1", "ACE")).
    .methods_to_run <- if (length(.amani_completeness_method) > 1) {
      unique(.amani_completeness_method)
    } else {
      switch(.amani_completeness_method,
        "Chao1"        = "Chao1",
        "ACE"          = "ACE",
        "Coverage"     = "Coverage",
        "Chao1, ACE"   = c("Chao1", "ACE"),
        "all"          = c("Chao1", "ACE", "Coverage"),
        stop("Unknown completeness method: ", .amani_completeness_method)
      )
    }
    .valid_methods <- c("Chao1", "ACE", "Coverage")
    if (!all(.methods_to_run %in% .valid_methods)) {
      stop("Unknown completeness method(s): ",
           paste(setdiff(.methods_to_run, .valid_methods), collapse = ", "))
    }

    # Compute cell stats for each method
    .cs_results <- lapply(.methods_to_run, function(m) {
      compute_cell_stats(animal_grid, method = m, verbose = TRUE)
    })
    names(.cs_results) <- .methods_to_run

    # Curated sites without abundance data borrow completeness from similar
    # sites (see apply_completeness_standin()). The sites are remembered so the
    # sampling extension model can leave them out of its completeness predictors.
    if (isTRUE(get0(".amani_completenessStandIn", envir = .GlobalEnv, ifnotfound = FALSE))) {
      .standins <- lapply(.cs_results, function(r) apply_completeness_standin(animal_grid, r$cell_stats))
      for (m in .methods_to_run) .cs_results[[m]]$cell_stats <- .standins[[m]]$cell_stats
      .standin_table <- .standins[[1]]$standins
      if (!is.null(.standin_table)) {
        .amani_standin_cells <<- .standin_table$grid_id
        utils::write.csv(.standin_table, row.names = FALSE,
                         file = file.path(.amani_output_dir, paste0("completeness_standins_",
                                          format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")))
      }
      rm(.standins, .standin_table)
    }

    # Primary cell_stats (used for richness fences, reporting, etc.)
    spp_abund  <- .cs_results[[1]]$spp_abund
    cell_stats <- .cs_results[[1]]$cell_stats

    n_before <- nrow(cell_stats)

    # --- Resolve thresholds (auto or manual) ---
    raw_occ  <- if (exists(".amani_min_occurrences",  envir = .GlobalEnv)) .amani_min_occurrences  else "auto"
    raw_comp <- if (exists(".amani_min_completeness", envir = .GlobalEnv)) .amani_min_completeness else "auto"

    if (identical(raw_occ, "auto") || identical(raw_comp, "auto")) {
      auto <- estimate_filter_thresholds(cell_stats)
    }

    min_occurrences  <- if (identical(raw_occ, "auto"))  auto$min_occurrences  else as.numeric(raw_occ)
    min_completeness <- if (identical(raw_comp, "auto")) auto$min_completeness else as.numeric(raw_comp)
    min_richness     <- if (exists(".amani_min_richness", envir = .GlobalEnv)) .amani_min_richness else 20
    filter_type     <- if (exists(".amani_animalFilterType", envir = .GlobalEnv)) .amani_animalFilterType else "balanced"

    # --- Richness fences ---
    credible_for_fence <- cell_stats |> dplyr::filter(n_species >= 3)
    upper_fence_97 <- quantile(credible_for_fence$n_species, 0.97)

    # Outlier cutoff: disabled, user-supplied max_richness, or 99.9th percentile
    disable_outlier <- isTRUE(
      if (exists(".amani_disable_outlier_filter", envir = .GlobalEnv))
        .amani_disable_outlier_filter else FALSE
    )
    raw_max_rich <- if (exists(".amani_max_richness", envir = .GlobalEnv)) .amani_max_richness else NULL
    if (disable_outlier) {
      outlier_cutoff <- Inf
      outlier_source <- "DISABLED"
      message("Outlier site filter disabled")
    } else if (!is.null(raw_max_rich) && is.numeric(raw_max_rich) && raw_max_rich > 0) {
      outlier_cutoff <- raw_max_rich
      outlier_source <- paste0("user-specified (", outlier_cutoff, " spp)")
    } else {
      outlier_cutoff <- quantile(credible_for_fence$n_species, 0.999)
      outlier_source <- paste0("99.9th percentile (", round(outlier_cutoff), " spp)")
    }

    # --- Track A: well-sampled cells ---
    # For each method, find cells passing its completeness threshold.
    # Coverage is only evaluated for cells with richness >= min_richness.
    # When multiple methods are used, a cell is kept if it passes ANY of
    # them (union) — combining methods is meant to be more inclusive, not
    # stricter, since each estimator has different blind spots.
    .well_sampled_per_method <- lapply(.methods_to_run, function(m) {
      cs_m <- .cs_results[[m]]$cell_stats
      if (m == "Coverage") {
        # Coverage only acts on cells with richness >= min_richness.
        # Cells below min_richness are automatically excluded.
        cs_m$grid_id[
          cs_m$n_species       >= min_richness     &
          cs_m$completeness    >= min_completeness &
          cs_m$n_occurrences   >= min_occurrences  &
          cs_m$n_species       <= outlier_cutoff
        ]
      } else {
        cs_m$grid_id[
          cs_m$completeness    >= min_completeness &
          cs_m$n_occurrences   >= min_occurrences  &
          cs_m$n_species       >= min_richness     &
          cs_m$n_species       <= outlier_cutoff
        ]
      }
    })
    well_sampled_ids <- Reduce(union, .well_sampled_per_method)
    rm(.cs_results, .well_sampled_per_method)

    # --- Track B: super-diverse cells (above 97th, below outlier cutoff) ---
    super_diverse_ids <- cell_stats$grid_id[
      cell_stats$n_species > upper_fence_97 &
      cell_stats$n_species <= outlier_cutoff
    ]

    # --- True outliers (above outlier cutoff) — dropped ---
    true_outlier_ids <- cell_stats$grid_id[
      cell_stats$n_species > outlier_cutoff
    ]

    keep_cells <- if (filter_type == "balanced") union(well_sampled_ids, super_diverse_ids) else well_sampled_ids

    # --- Save pre-filter stats for the downstream report ---
    kept_stats <- cell_stats |> dplyr::filter(grid_id %in% keep_cells)
    .amani_filter_summary <<- list(
      pre_filter = list(
        n_cells       = n_before,
        n_records     = sum(cell_stats$n_occurrences),
        n_species     = length(unique(spp_abund$Morphotype)),
        richness_summary  = summary(cell_stats$n_species),
        occ_summary       = summary(cell_stats$n_occurrences),
        comp_summary      = summary(cell_stats$completeness)
      ),
      post_filter = list(
        n_cells       = length(keep_cells),
        n_well_sampled = length(well_sampled_ids),
        n_super_diverse = length(super_diverse_ids),
        n_outliers    = length(true_outlier_ids),
        n_records     = sum(kept_stats$n_occurrences),
        n_species     = length(unique(spp_abund$Morphotype[spp_abund$grid_id %in% keep_cells])),
        richness_summary  = summary(kept_stats$n_species),
        occ_summary       = summary(kept_stats$n_occurrences),
        comp_summary      = summary(kept_stats$completeness)
      ),
      thresholds = list(
        min_occurrences  = min_occurrences,
        min_completeness = min_completeness,
        min_richness     = min_richness,
        outlier_cutoff   = outlier_cutoff,
        outlier_source   = outlier_source,
        upper_fence_97   = upper_fence_97,
        filter_type      = filter_type,
        completeness_method = .amani_completeness_method,
        methods_used     = .methods_to_run
      ),
      filter_applied = TRUE
    )

    # Per-cell table (all pre-filter cells) for the cell filter report maps
    # in 02_animalAnalysis.R. Chao1/primary-method completeness only.
    .cell_geom <- animal_grid[!duplicated(animal_grid$grid_id), "grid_id"]
    .amani_filter_summary$cell_table <<- cell_stats |>
      dplyr::transmute(
        grid_id,
        animal_richness     = n_species,
        animal_occurrences  = n_occurrences,
        animal_completeness = completeness,
        retained            = grid_id %in% keep_cells
      ) |>
      dplyr::left_join(.cell_geom, by = "grid_id") |>
      sf::st_as_sf()
    rm(.cell_geom)

    # Safety guard: if fewer than 30 cells would survive, skip the animal
    # filter entirely — not enough data to justify it.
    # Skipped when filter_type is "extraStrict".
    if (filter_type != "extraStrict" && length(keep_cells) < 30) {
      warning("  Animal cell filter would retain only ", length(keep_cells),
              " cells (< 30). Skipping filter to preserve data.",
              call. = FALSE)
      .amani_filter_summary$filter_applied <<- FALSE
    } else {
      animal_grid <<- animal_grid[animal_grid$grid_id %in% keep_cells, ]
      animal_grid_data <<- animal_grid_data[animal_grid_data$grid_id %in% keep_cells, ]
    }

    message("  Combined cell filter (type: ", filter_type,
            ", completeness: ", .amani_completeness_method, "):")
    message("    Outlier cutoff: ", outlier_source)
    message("    Well-sampled (completeness >= ", round(min_completeness, 2),
            ", occ >= ", min_occurrences, ", spp >= ", min_richness,
            ", spp <= ", round(outlier_cutoff), "): ",
            length(well_sampled_ids), " cells")
    message("    Super-diverse (spp ", round(upper_fence_97), "–",
            round(outlier_cutoff), "): ", length(super_diverse_ids), " cells")
    message("    True outliers dropped (spp > ", round(outlier_cutoff),
            "): ", length(true_outlier_ids), " cells")
    if (filter_type != "extraStrict" && length(keep_cells) < 30) {
      message("    *** FILTER SKIPPED — only ", length(keep_cells),
              " cells would remain (minimum 30 required) ***")
      message("    Grid cells: ", n_before, " (unchanged)")
    } else {
      message("    Grid cells: ", n_before, " -> ", length(keep_cells))
    }
    message("    Records: ", nrow(animal_grid))
  } else if (identical(get0(".amani_animalFilterType", envir = .GlobalEnv, ifnotfound = "balanced"), "NONE") &&
             isTRUE(get0(".amani_completenessStandIn", envir = .GlobalEnv, ifnotfound = FALSE)) &&
             exists("animal_grid", envir = .GlobalEnv)) {
    # animalFilterType = "NONE": no cell is filtered and no completeness value is
    # replaced, but curated sites without abundance data are still flagged so the
    # sampling extension model leaves them out of its completeness predictors
    # (SimulateScaledRichness.R). Same estimator as that step uses.
    .flag_method <- get0(".amani_completenessMethod", envir = .GlobalEnv, ifnotfound = "Chao1")
    if (length(.flag_method) != 1 || !.flag_method %in% c("Chao1", "ACE", "Coverage")) .flag_method <- "Chao1"
    .flag_stats <- compute_cell_stats(animal_grid, method = .flag_method, verbose = FALSE)$cell_stats
    # Messages and warnings of apply_completeness_standin() describe replaced
    # values, which do not apply here.
    .flagged <- suppressWarnings(suppressMessages(
      apply_completeness_standin(animal_grid, .flag_stats)$standins
    ))
    if (is.null(.flagged)) {
      message("  animalFilterType = 'NONE': no sites flagged as lacking abundance data ",
              "(none found, or fewer than 3 sites with abundance data to compare with).")
    } else {
      .amani_standin_cells <<- .flagged$grid_id
      utils::write.csv(.flagged[, c("grid_id", "n_species", "repeat_share", "own_completeness")],
                       row.names = FALSE,
                       file = file.path(.amani_output_dir, paste0("checklist_sites_flagged_",
                                        format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")))
      message("  animalFilterType = 'NONE': ", nrow(.flagged), " site(s) without abundance data are kept ",
              "but left out of the extension model's completeness predictors.")
    }
    rm(.flag_method, .flag_stats, .flagged)
  }

  if(exists("scaled_results", envir = .GlobalEnv) && !redoeverything){
    NULL}else{
      if(.amani_skipRawEndemism){
        # rawEndemismCalculator.R is skipped here, but 02_animalAnalysis.R
        # (sourced below, in the global env) still consumes a few objects that
        # only that script produces. Recreate just those so the skip path stays
        # self-consistent:
        #   grid_sf_clipped          -> available_grid_ids (02:736)
        #   overlap_bbox             -> plant cropping (02:359, 375, 380, 385, 436)
        #   animal_endemism_filtered -> endemism correlation (02:434, 1975+)

        # Grid geometry — preserve Stage 0 grid_ids from the endemism data.
        grid_sf <- rename_grid_id(endemismData)

        # Amazon boundary, used to clip the grid to cells inside the basin.
        # Count-only runs (simulation study): the boundary and the clipped grid
        # are the same for every run of a plant-data type, so they come from a
        # cache (scripts/utils/plantSideCache.R) instead of being recomputed.
        amazon_shp_file <- paste0(dirname(getwd()),
                                  "/0-CuratingPlantData/data/amazon_shapefile/amazon_sensulatissimo_gmm_v1.shp")
        use_clip_cache <- isTRUE(get0(".amani_countOnly", envir = .GlobalEnv, ifnotfound = FALSE)) &&
          exists("get_amazon_clip_cache", mode = "function")
        amazon_shp <- if (use_clip_cache) NULL else sf::st_read(
          paste0(dirname(getwd()),
                 "/0-CuratingPlantData/data/amazon_shapefile/amazon_sensulatissimo_gmm_v1.shp"),
          quiet = TRUE
        ) |> sf::st_transform(sf::st_crs(grid_sf))
        if (use_clip_cache) {
          clip_cache <- get_amazon_clip_cache(
            grid_sf,
            fill_plants = isTRUE(get0(".amani_fill_plants", envir = .GlobalEnv, ifnotfound = FALSE)),
            dataDir     = paste0(dirname(getwd()), "/1-FilteringPlantData/output"),
            shapefile   = amazon_shp_file
          )
          amazon_shp      <- clip_cache$amazon_shp
          grid_sf_clipped <- clip_cache$grid_sf_clipped
        } else grid_sf_clipped <- sf::st_intersection(grid_sf, amazon_shp)

        # Single-cell animal endemism per grid cell (identical to the calculator).
        # Counts cells, not records: repeat specimens are kept since 2026-12-26.
        animal_grid <<- rename_grid_id(animal_grid)
        animal_endemism <- animal_grid %>%
          dplyr::group_by(Morphotype) %>%
          dplyr::filter(dplyr::n_distinct(grid_id) == 1) %>%
          dplyr::ungroup() %>%
          dplyr::group_by(grid_id) %>%
          dplyr::summarize(animal_endemism_count = dplyr::n_distinct(Morphotype), .groups = "drop")
        animal_endemism <- rename_grid_id(animal_endemism)

        animal_endemism_grid <- sf::st_join(
          grid_sf %>% dplyr::select(grid_id, geometry),
          animal_endemism %>% dplyr::select(-grid_id),
          join = sf::st_intersects
        ) %>%
          dplyr::mutate(animal_endemism_count = tidyr::replace_na(animal_endemism_count, 0))
        animal_endemism_grid <- rename_grid_id(animal_endemism_grid)

        # Cells with >= 1 single-cell endemic define the overlap extent. Fall
        # back to all occupied cells if there are none, so overlap_bbox and the
        # downstream cropping stay well-defined (mirrors the calculator's guard).
        animal_endemism_filtered <- animal_endemism_grid %>%
          dplyr::filter(animal_endemism_count > 0)
        if (nrow(animal_endemism_filtered) == 0) {
          animal_endemism_filtered <- animal_endemism_grid %>%
            dplyr::filter(grid_id %in% unique(animal_grid$grid_id))
        }
        overlap_bbox <- sf::st_bbox(animal_endemism_filtered)

        # Expose the downstream-consumed objects to the global env, matching
        # what rawEndemismCalculator.R would otherwise have left behind.
        grid_sf                  <<- grid_sf
        grid_sf_clipped          <<- grid_sf_clipped
        amazon_shp               <<- amazon_shp   # used by fill_grid_holes() in 02_animalAnalysis.R
        animal_endemism_filtered <<- animal_endemism_filtered
        overlap_bbox             <<- overlap_bbox
      } else source("scripts/utils/rawEndemismCalculator.R")
      
    }
  
  
  # if(alphaRichnessMethod == "extend"){
  # 
  #   # ── Species-list padding based on Chao1 sampling completeness ──────────
  #   #
  #   # For each grid cell, estimate the number of undetected species as
  #   #   n_pad = round(chao1) - Sobs
  #   # then generate that many synthetic names by sampling a base name from
  #   # the global species pool (with replacement) and appending a globally-
  #   # unique incrementing suffix ("_padN").  Padded rows inherit the cell
  #   # geometry and non-species metadata from a representative observed row
  #   # and are marked source_pad = "padded" so downstream code can flag them.
  #   # ─────────────────────────────────────────────────────────────────────────
  #   message("  Species-list padding (alphaRichnessMethod = 'extend'):")
  #   
  #   sp_col <- detect_species_col(sf::st_drop_geometry(animal_grid))
  # 
  #   # Per-cell abundance counts → Sobs, f1, f2, Chao1
  #   spp_abund_ext <- animal_grid |>
  #     sf::st_drop_geometry() |>
  #     dplyr::count(grid_id, .data[[sp_col]], name = "abundance")
  # 
  #   cell_est <- spp_abund_ext |>
  #     dplyr::group_by(grid_id) |>
  #     dplyr::summarise(
  #       Sobs = dplyr::n(),
  #       f1   = sum(abundance == 1L),
  #       f2   = sum(abundance == 2L),
  #       .groups = "drop"
  #     ) |>
  #     dplyr::mutate(
  #       chao1 = Sobs + dplyr::if_else(
  #         f2 > 0,
  #         f1^2 / (2 * f2),
  #         f1 * (f1 - 1) / 2
  #       ),
  #       n_pad = pmax(0L, round(chao1 - Sobs))
  #     )
  # 
  #   total_pads <- sum(cell_est$n_pad)
  # 
  #   if (total_pads > 0L) {
  #     # Global pool of base names to draw from (all observed morphotypes)
  #     sp_pool <- unique(sf::st_drop_geometry(animal_grid)[[sp_col]])
  # 
  #     # Sample one base name per padding slot (with replacement), then
  #     # attach a globally-unique suffix so no two padded names collide
  #     set.seed(SEEDnumber)
  #     base_names <- sample(sp_pool, total_pads, replace = TRUE)
  #     pad_names  <- paste0(base_names, "_pad", seq_len(total_pads))
  # 
  #     # namePadList: named vector mapping padded name -> base species,
  #     # useful for tracing the origin of padded rows later
  #     namePadList <<- stats::setNames(base_names, pad_names)
  # 
  #     # One template row per grid cell (carries geometry + metadata)
  #     cell_template <- animal_grid |>
  #       dplyr::group_by(grid_id) |>
  #       dplyr::slice(1L) |>
  #       dplyr::ungroup()
  # 
  #     # Repeat template rows to match padding slots, then overwrite species col
  #     pad_grid_ids <- rep(cell_est$grid_id, times = cell_est$n_pad)
  #     template_idx <- match(pad_grid_ids, cell_template$grid_id)
  # 
  #     pad_rows <- cell_template[template_idx, ] |>
  #       dplyr::mutate(
  #         !!sp_col   := pad_names,
  #         source_pad  = "padded"
  #       )
  # 
  #     animal_grid <<- dplyr::bind_rows(animal_grid, pad_rows)
  # 
  #     message("    Cells with padding:   ", sum(cell_est$n_pad > 0),
  #             " of ", nrow(cell_est))
  #     message("    Padded rows added:    ", total_pads)
  #     message("    Global pool size:     ", length(sp_pool))
  #   } else {
  #     namePadList <<- character(0)
  #     message("    No padding required — all cells estimated as fully sampled.")
  #   }
  # }
  
  if(fill_animals){
    # Species already range-filled by the pre-extension block above (if it ran).
    # Anything in this set is skipped here so no species is filled twice.
    already_filled <- if (exists(".amani_filled_species", envir = .GlobalEnv)) {
      .amani_filled_species
    } else {
      character(0)
    }

    # animal_grid still has its pre-fill columns (species/Morphotype) here,
    # not `scientificName` — detect the actual species column.
    pre_fill_species_col <- detect_species_col(sf::st_drop_geometry(animal_grid))
    all_species    <- unique(animal_grid[[pre_fill_species_col]])
    species_to_fill <- setdiff(all_species, already_filled)

    if (length(species_to_fill) == 0) {
      message("  Range filling (post-extension): all ", length(all_species),
              " species already filled; skipping.")
    } else {
      message("  Range filling (post-extension): ", length(species_to_fill),
              " of ", length(all_species), " species need filling (",
              length(intersect(all_species, already_filled)),
              " already filled, skipped).")

      # Rows for already-filled species pass through unchanged; only the
      # unfilled (e.g. newly padded) species go through the filling algorithm.
      keep_rows   <- animal_grid[animal_grid[[pre_fill_species_col]] %in% already_filled, ]
      # The filling algorithm works on grid CELLS: it needs cell polygons to find
      # neighbouring cells and to build hulls from cell corners. animal_grid holds
      # one POINT per record, which left every cell without neighbours and
      # scrambled the corner list, so species that reached the hull step errored
      # and were silently dropped. Use the cell polygons for the filling step.
      cell_match <- match(animal_grid$grid_id, grid_sf$grid_id)
      if (anyNA(cell_match)) stop("Range filling: some animal grid_ids are not in grid_sf.")
      animal_grid_cells <- sf::st_set_geometry(animal_grid, sf::st_geometry(grid_sf)[cell_match])
      tofill_rows <- animal_grid_cells[animal_grid_cells[[pre_fill_species_col]] %in% species_to_fill, ]

      # Build covariates from the full grid so every cell is represented,
      # regardless of which species are being filled.
      # Elevation comes from the full-grid cache built in stage 1. The default path
      # ("output/grid_elevation_cache.RData", relative to 2-ModellingAnimals/) is a
      # cache written by whichever dataset ran first: it holds only that dataset's
      # cells, so for any other dataset almost no cell had an elevation and nothing
      # was filled.
      elevation_cache_full <- paste0(dirname(getwd()),
                                     "/1-FilteringPlantData/output/grid_elevation_cache.RData")
      if (!file.exists(elevation_cache_full)) {
        stop("Range filling needs the full-grid elevation cache: ", elevation_cache_full,
             " (written by the plant range-filling step of stage 1).")
      }
      grid_covariates <- build_grid_cell_covariates(animal_grid_cells, completeness = "compute",
                                                    elevation_cache_file = elevation_cache_full)
      n_species_to_fill <- length(species_to_fill)
      newly_filled <- fill_all_species_ranges(
        tofill_rows, grid_covariates$grid_unique_cells,
        parallel = if(length(unique(tofill_rows$grid_id))>10 && n_species_to_fill>200){ TRUE }else{ FALSE },
        n_cores = max(1L, parallel::detectCores() - 1L),
        verbose = FALSE)

      # fill_all_species_ranges() always names its output column `scientificName`
      # (see fillingRanges.R); restore `Morphotype` so downstream code in
      # 02_animalAnalysis.R that still expects it keeps working.
      newly_filled <- newly_filled |> dplyr::mutate(Morphotype = scientificName)

      # No species may be lost: a species the filling step returned nothing for
      # keeps its observed cells.
      lost_species <- setdiff(species_to_fill, unique(newly_filled$scientificName))
      if (length(lost_species) > 0) {
        warning("Range filling returned nothing for ", length(lost_species),
                " species; their observed cells are kept unchanged.", call. = FALSE)
        lost_rows <- tofill_rows[tofill_rows[[pre_fill_species_col]] %in% lost_species, ]
        lost_rows <- lost_rows[!duplicated(data.frame(lost_rows[[pre_fill_species_col]], lost_rows$grid_id)), ]
        lost_rows$scientificName <- lost_rows[[pre_fill_species_col]]
        lost_rows$Morphotype     <- lost_rows[[pre_fill_species_col]]
        lost_rows$is_observed    <- TRUE
        lost_rows$source         <- "observed"
        newly_filled <- dplyr::bind_rows(newly_filled, lost_rows)
      }
      message("  Range filling: ", sum(newly_filled$source == "filled"),
              " species x cell combinations added for ",
              length(unique(newly_filled$scientificName[newly_filled$source == "filled"])),
              " of ", length(species_to_fill), " species.")

      # The rest of the pipeline expects one POINT per row lying inside its cell,
      # so go back from cell polygons to cell centroids.
      newly_filled <- sf::st_set_geometry(
        newly_filled, suppressWarnings(sf::st_centroid(sf::st_geometry(newly_filled))))

      # Combine untouched (already-filled) species with the freshly filled ones.
      animal_grid <<- dplyr::bind_rows(keep_rows, newly_filled)
    }

    # Update the tracker so it reflects every species now filled.
    .amani_filled_species <<- unique(animal_grid[[detect_species_col(sf::st_drop_geometry(animal_grid))]])
  }
  
#if fill_animals = TRUE, then run the range filling algorithm.

 
  
  source("scripts/02_animalAnalysis.R")
  
}


