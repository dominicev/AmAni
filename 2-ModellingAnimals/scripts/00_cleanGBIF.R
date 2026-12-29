# 00_cleanGBIF.R — Pre-processing filters for standard GBIF occurrence CSVs
#
# Reads a raw GBIF download CSV file, applies quality filters, and writes
# a cleaned CSV to the same directory. The cleaned file can then be passed
# to run_animal_model() as the data_file.
#
# Usage (from AmAni.run.R or interactively):
#   source("2-ModellingAnimals/scripts/00_cleanGBIF.R")
#   clean_gbif("2-ModellingAnimals/data/beetle data/0011381-250402121839773.csv")
#
#   # Clean only some families of a larger download (used by the ant and bee
#   # curation scripts on the Hymenoptera download); output_file is required
#   clean_gbif("data/hymenoptera/0060837-260226173443078.csv",
#              output_file = "data/hymenoptera/0060837-260226173443078_Formicidae_cleaned.csv",
#              families = "Formicidae")
#
# Before the filters (since 2026-12-27; recover_names = FALSE to skip): records without a
# species in GBIF, but with a clear species name in verbatimScientificName, get that name
# in `species`. scientificName is never changed. GBIF's genus must be the same, or, when
# GBIF gives only a family or higher, the genus must belong to that group. The names go
# through the GBIF backbone check (utils/CleanTaxonNames.R) and then through every filter
# below. All of them are listed in <output>_recoveredNames.csv, which also saves looking
# them up again; delete it to repeat the check. New names need the internet.
#
# Filters applied:
#   0.  Remove fossils, humans, domestic and introduced animals (since 2026-12-27):
#         * basisOfRecord FOSSIL_SPECIMEN
#         * extinct species in `extinct_species` (end of this file). Many fossils are
#           entered as literature citations, so basisOfRecord alone misses them.
#         * species in `domestic_species`. GBIF files dogs under Canis lupus and
#           feral horses under Equus ferus; neither wild species lives in South America.
#           Wild guanacos are kept: GBIF calls them Lama glama too, but their
#           scientificName says guanicoe.
#         * species in `introduced_species`: not native anywhere in mainland South America.
#         01_GBIFAnalysis.R applies the same lists to every file it reads, so curated
#         data are covered too.
#   1.  Remove records without species-level identification. Records identified to
#         subspecies, variety or form are kept under their species: "Genus species
#         subspecies" becomes "Genus species" (since 2026-12-27; before, they were
#         lost).
#   2.  Remove records with blank or NA species names, or with only a genus
#   3.  Remove species names that look like undetermined IDs (e.g. "sp.", "cf.", "aff.",
#         "agg.", "sensu lato", "s.l.", "group", "complex", "?", "×").
#         Trailing numeric morphotype suffixes (e.g. "Aus bus 1") are intentionally kept.
#   4.  Remove records missing coordinates
#   5.  Remove records with coordinate uncertainty > max_uncertainty_m (default 10 km)
#   5b. Remove records within centroid_buffer_m (default 1 km) of a country or
#         province/state centroid (CoordinateCleaner::cc_cen). These records are
#         georeferenced only to "country X" or "state Y"; many have no
#         coordinateUncertaintyInMeters, so filter 5 keeps them. Needs the
#         CoordinateCleaner package; set remove_centroids = FALSE to skip.
#   5c. Remove records within midpoint_buffer_m (default 1 km) of a midpoint in
#         `region_midpoints` (end of this file). These are the midpoints publishers
#         really use, e.g. -4, -53 for Para; 5b misses nearly all of them. Works on its
#         own: set remove_region_midpoints = FALSE to skip. 01_GBIFAnalysis.R applies
#         the same list to every file it reads.
#   6.  Remove ABSENT records
#   7.  Remove records flagged with high-impact GBIF issues
#   8.  Remove cultivated / introduced / managed records (establishmentMeans)
#   9.  Remove records with implausible collection years (< min_year or > current year)
#   10. Standardize species names (trim whitespace, collapse internal spaces)
#   11. Remove identical records: rows that match in EVERY available column about
#         the specimen (species, coordinates, date, collector, catalogue number,
#         ...). Only GBIF's record IDs and publishing details (dataset, licence,
#         rights holder, issue flags, media) are ignored, because the same
#         specimen is often published in two datasets. Every other record is kept, so
#         several specimens of a species from one place stay as several rows and
#         Chao1 sees specimen counts. (Until 2026-12-26 one record was kept per
#         species x coordinate.)
#   12. Remove copies published in a second dataset: same species, coordinates and
#         catalogue number in more than one GBIF dataset. The other details of such
#         copies are often written differently, so filter 11 misses them. Repeats
#         within one dataset are kept.

library(data.table)

# ---- Recover species names GBIF left blank (used by clean_gbif()) ----

# Folder of this script, to find utils/CleanTaxonNames.R whatever the working directory
.clean_gbif_folder <- tryCatch({
  sourced <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  dirname(normalizePath(sourced[[length(sourced)]], winslash = "/"))
}, error = function(e) "scripts")

# "Genus species" from a name as written by the publisher, or NA when it is not a clear
# species name: uncertain (cf., aff., sp., ?), a hybrid, a code or a genus only
species_from_verbatim <- function(x) {
  x <- gsub("\\s+", " ", trimws(gsub("[\"\u201c\u201d]", "", x)))
  pattern <- "^([A-Z][a-z]+) (\\([A-Z][a-z]+\\) )?([a-z][a-z-]+)(?![a-z0-9._-]).*$"
  name <- ifelse(grepl(pattern, x, perl = TRUE), sub(pattern, "\\1 \\3", x, perl = TRUE), NA_character_)
  uncertain <- paste0("(^|[ (])(sp|spp|spn|ssp|cf|aff|nr|near|gen|indet|undet|sensu|group|grupo|gr|complex|",
                      "complejo|agg|species|especie|new|nov|novo|nova|morph[a-z]*|morfo[a-z]*|",
                      "unidentified|undetermined|unknown|incertae|and|or|x)(\\.|[ )]|[0-9]|$)")
  # (the genus itself is not tested: "Morpho" is not a morphospecies)
  after_genus <- sub("^\\S+", "", x)
  name[grepl("[?\u00d7]", x) | grepl(uncertain, after_genus, ignore.case = TRUE)] <- NA
  name[grepl("^\\S+(idae|inae|oidea) ", name)] <- NA  # a family name in place of the genus
  epithet <- sub("^\\S+ ", "", name)
  not_epithets <- c("de", "da", "do", "dos", "du", "del", "van", "von", "der", "den", "di", "la", "le",
                    "in", "of", "to", "by", "not", "the", "prope", "environmental", "male", "female", "larva", "nymph", "juvenile")
  name[epithet %in% not_epithets] <- NA
  as.character(name)  # also when there are no names at all
}

# Accepted species of each name in the Catalogue of Life, looked up through GBIF. `saved` holds
# earlier answers. Returns name, species (NA when the list does not have the name), order, class.
catalogue_of_life_names <- function(names, saved = NULL, verbose = TRUE) {
  new <- setdiff(names, saved$name)
  if (length(new) == 0) return(saved)
  if (verbose) message("  Checking ", length(new), " names in the Catalogue of Life")
  answer <- NULL
  for (attempt in 1:3) {
    answer <- tryCatch(
      suppressMessages(rgbif::name_backbone_checklist(
        data.frame(name = new, kingdom = "Animalia"),
        checklistKey = "7ddf754f-d193-4cc9-b351-99906754a03b", bucket_size = 50, sleep = 1)),
      error = function(e) e)
    if (!inherits(answer, "error")) break
    Sys.sleep(10 * attempt)
  }
  if (inherits(answer, "error")) {
    stop("Catalogue of Life lookup failed: ", conditionMessage(answer),
         ". Try again, or use clean_gbif(..., check_catalogue_of_life = FALSE).", call. = FALSE)
  }
  answer <- as.data.table(answer)
  # A column that is empty for every name is left out of the answer
  for (column in setdiff(c("canonicalName", "species", "order", "class"), names(answer))) {
    answer[, (column) := NA_character_]
  }
  answer <- unique(answer, by = "verbatim_name")
  letters_changed <- stringdist::stringdist(answer$verbatim_name, answer$canonicalName, method = "osa")
  found <- grepl("^[A-Z][a-z]+ [a-z-]+$", answer$species) &
    (answer$matchType %in% "EXACT" | (answer$matchType %in% "VARIANT" & letters_changed %in% 0:2))
  answer <- answer[, .(name = verbatim_name, species = fifelse(found, species, NA_character_), order, class)]
  rbind(saved, answer)
}

# Fill the blank `species` of records whose verbatimScientificName is a species name.
# scientificName is never changed. Adds the column name_source ("GBIF" or
# "verbatimScientificName"). `list_file` receives every recovered name, the name used after the
# GBIF check, and the names not used with the reason. It is read again in the next run, so
# only new names are looked up at GBIF.
recover_species_names <- function(raw, list_file, verbose = TRUE, check_catalogue_of_life = TRUE) {
  raw[, name_source := "GBIF"]
  # A column that is empty throughout is read as logical (e.g. order in the reptiles)
  for (column in c("species", "scientificName", "verbatimScientificName", "genus",
                   "family", "order", "class", "phylum")) {
    if (!is.character(raw[[column]])) set(raw, j = column, value = as.character(raw[[column]]))
  }
  empty <- function(x) is.na(x) | trimws(x) == ""
  # UNRANKED are barcode clusters (BOLD codes)
  rows <- which(empty(raw$species) & !raw$taxonRank %in% c("UNRANKED", "SPECIES") &
                  !is.na(raw$decimalLatitude) & !is.na(raw$decimalLongitude))
  found <- species_from_verbatim(raw$verbatimScientificName[rows])
  rows <- rows[!is.na(found)]; found <- found[!is.na(found)]
  if (length(rows) == 0) return(raw)

  todo <- raw[rows, .(family, order, class, phylum, gbif_genus = genus, taxonRank, scientificName)]
  todo[, `:=`(row = rows, name = found, genus = sub(" .*", "", found))]
  known <- if (file.exists(list_file)) fread(list_file, colClasses = "character", na.strings = "") else NULL

  # GBIF gives a genus: it must be the same one, in both columns
  todo[, status := NA_character_]
  has_genus <- !empty(todo$gbif_genus)
  same <- todo$genus == todo$gbif_genus & todo$genus == sub(" .*", "", todo$scientificName)
  todo[has_genus, status := fifelse(same[has_genus], "use", "different genus")]

  # GBIF gives only a family or higher: the genus must fit in it. Looked up first in this
  # download, then at GBIF. Many of these genera are unknown to GBIF (e.g. the metalmark
  # Lasaia), which is why the name was lost. They are accepted when GBIF puts the record in
  # a family and the genus is not known from another family. With only an order or
  # higher, the genus must be known from that group.
  open <- which(!has_genus)
  if (length(open) > 0) {
    ref <- unique(raw[genus %in% todo$genus[open], .(genus, family, order, class, phylum)])
    earlier <- if (!is.null(known)) unique(known[status == "genus lookup", .(genus = name, family, order, class, phylum)])
    ref <- rbind(ref, earlier)
    ask <- unique(todo[open][!genus %in% ref$genus, .(genus, class, order, family)])
    if (nrow(ask) > 0) {
      if (verbose) message("  Looking up ", nrow(ask), " genera at GBIF")
      hint <- data.frame(name = ask$genus, kingdom = "Animalia", class = ask$class,
                         order = ask$order)
      hint[is.na(hint)] <- ""
      # checklistKey = the GBIF backbone. Always name it: rgbif 3.9.0 made the Catalogue of Life the default.
      answer <- as.data.table(suppressMessages(
        rgbif::name_backbone_checklist(hint, checklistKey = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c",
                                       bucket_size = 50, sleep = 1)))
      for (column in setdiff(c("family", "order", "class", "phylum"), names(answer))) {
        answer[, (column) := NA_character_]
      }
      answer <- answer[rank == "GENUS" & matchType == "EXACT",
                       .(genus = verbatim_name, family, order, class, phylum)]
      # Remember unknown genera too, so they are not looked up again
      answer <- rbind(answer, unique(ask[!genus %in% answer$genus, .(genus)]), fill = TRUE)
      ref <- rbind(ref, answer)
      earlier <- unique(rbind(earlier, answer))
    }
    # Compare at the lowest group GBIF gives for the record
    level <- fcase(!empty(todo$family), "family", !empty(todo$order), "order",
                   !empty(todo$class), "class", !empty(todo$phylum), "phylum", default = "none")
    for (g in c("family", "order", "class", "phylum")) {
      at <- open[level[open] == g]
      ok <- paste(todo$genus[at], todo[[g]][at]) %in% paste(ref$genus, ref[[g]])
      if (g == "family") ok <- ok | !todo$genus[at] %in% ref$genus[!empty(ref$family)]
      todo[at, status := fifelse(ok, "use", paste("genus belongs to another", g, "or is unknown"))]
    }
    todo[is.na(status), status := "no group to compare with"]
  } else earlier <- if (!is.null(known)) known[status == "genus lookup", .(genus = name, family, order, class, phylum)]

  # GBIF backbone check (spelling and synonyms), as for all other names. One query per
  # order, so a name cannot be replaced by one from another order.
  used <- unique(todo[status == "use", .(name, order = fifelse(empty(order), "", order),
                                         class = fifelse(empty(class), "", class))],
                 by = c("name", "order"))
  checked <- if (!is.null(known)) known[!is.na(species) & status != "Catalogue of Life lookup",
                                                .(name, order = fcoalesce(order, ""), class = fcoalesce(class, ""), species, gbif_check)]
  new <- if (is.null(checked)) used else used[!checked, on = c("name", "order")]
  if (nrow(new) > 0) {
    if (!exists("clean_taxon_names", mode = "function")) {
      source(file.path(.clean_gbif_folder, "utils/CleanTaxonNames.R"))
    }
    if (verbose) message("  Checking ", nrow(new), " recovered names at GBIF")
    answers <- lapply(split(new, by = c("order", "class")), function(d) {
      review_file <- tempfile(fileext = ".csv")
      fixed <- clean_taxon_names(data.frame(species = d$name), kingdom = "Animalia",
                                 expected_order = if (d$order[1] != "") d$order[1],
                                 expected_class = if (d$class[1] != "") d$class[1],
                                 max_spelling_distance = 2,
                                 review_file = review_file, verbose = FALSE)
      stopifnot(nrow(fixed) == nrow(d))
      review <- fread(review_file)
      d[, `:=`(species = fixed$species,
               gbif_check = fifelse(fixed$species != name, "corrected",
                                    fifelse(name %in% review$verbatim_name,
                                            "not matched by GBIF, kept as written", "known")))]
    })
    checked <- rbind(checked, rbindlist(answers))
  }
  # Names merged by the Catalogue of Life in an earlier run are worked out again below
  if (!is.null(checked)) checked[grepl("^not matched", gbif_check), species := name]
  if (!is.null(checked)) {
    todo[, order_key := fifelse(empty(order), "", order)]
    todo[checked, on = c("name", order_key = "order"), `:=`(species = i.species, gbif_check = i.gbif_check)]
  } else todo[, `:=`(species = NA_character_, gbif_check = NA_character_)]
  todo[status != "use", `:=`(species = NA_character_, gbif_check = NA_character_)]
  stopifnot(!anyNA(todo$species[todo$status == "use"]))
  # "Gastrotheca gastrotheca": the genus typed twice, unless GBIF knows the name
  todo[status == "use" & grepl("^not matched", gbif_check) & tolower(genus) == sub("^\\S+ ", "", name),
       `:=`(status = "genus name repeated", species = NA_character_, gbif_check = NA_character_)]
  # A plant written on an animal record, e.g. "Tapirira guianensis" (a tree) on a flycatcher:
  # left out only if GBIF knows this exact species outside the animals
  no_genus <- !has_genus & todo$status == "use" & grepl("^not matched", todo$gbif_check)
  ask <- unique(todo$name[no_genus])
  if (length(ask) > 0) {
    answer <- as.data.table(suppressMessages(
      rgbif::name_backbone_checklist(data.frame(name = ask),
                                     checklistKey = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c",
                                     bucket_size = 50, sleep = 1)))
    for (column in setdiff(c("matchType", "rank", "kingdom"), names(answer))) {
      answer[, (column) := NA_character_]
    }
    not_animal <- answer[matchType %in% "EXACT" & rank %in% "SPECIES" & !is.na(kingdom) &
                           kingdom != "Animalia", verbatim_name]
    todo[no_genus & name %in% not_animal,
         `:=`(status = "name of a plant or other non-animal", species = NA_character_, gbif_check = NA_character_)]
  }

  # Names GBIF does not know that may be a species already in this download:
  #   similar_to          one letter from a known name, probably a misspelling
  #   maybe_same_species  the epithet of a species of the same family in another genus,
  #                       possibly that species under its older or newer name
  todo[, `:=`(similar_to = NA_character_, maybe_same_species = NA_character_, col_check = NA_character_)]
  col_names <- if (!is.null(known)) known[status == "Catalogue of Life lookup", .(name, species, order, class)]
  unknown <- todo[status == "use" & grepl("^not matched", gbif_check), unique(name)]
  if (length(unknown) > 0) {
    gbif_names <- unique(raw$species[raw$name_source == "GBIF" & !empty(raw$species)])
    near <- stringdist::amatch(unknown, gbif_names, method = "osa", maxDist = 1)
    todo[data.table(name = unknown, near = gbif_names[near]), on = "name", similar_to := i.near]
    # Epithets without their gender ending (-us, -a, -um, -is, -e)
    stem <- function(x) sub("(us|um|a|is|e)$", "", sub("^\\S+ (\\S+).*$", "\\1", x))
    twins <- unique(raw[name_source == "GBIF" & !empty(species) & !empty(family), .(species, family)])
    twins[, stem := stem(species)]
    twins <- twins[, .(twin = paste(sort(unique(species)), collapse = " | ")), by = .(family, stem)]
    todo[, stem := stem(name)]
    todo[twins, on = c("family", "stem"), maybe_same_species := i.twin]
    todo[!name %in% unknown | status != "use", `:=`(similar_to = NA_character_, maybe_same_species = NA_character_)]
    todo[, stem := NULL]

    # Second synonym check: the Catalogue of Life has many names GBIF's backbone lacks. The
    # known look-alikes are looked up too, because the known name can be the outdated one
    # (Pristimantis megalops is now Serranobatrachus megalops). Names of one species get one
    # name, the one already in the GBIF data, and keep all their records.
    if (check_catalogue_of_life) {
      look_alikes <- unlist(strsplit(c(todo$similar_to, todo$maybe_same_species), " | ", fixed = TRUE))
      look_alikes <- unique(look_alikes[!is.na(look_alikes)])
      col_names <- catalogue_of_life_names(c(unknown, look_alikes), col_names, verbose)

      hit <- match(todo$name, col_names$name)
      accepted <- col_names$species[hit]
      # Only within the same order; without an order (GBIF's reptiles), the class must fit
      col_order <- col_names$order[hit]
      col_class <- col_names$class[hit]
      same_group <- fifelse(!empty(todo$order), todo$order == col_order,
                            todo$class == col_order | todo$class == col_class)
      accepted[!(same_group %in% TRUE) | !todo$name %in% unknown | todo$status != "use"] <- NA_character_

      outdated <- col_names[name %in% look_alikes & name %in% gbif_names & !is.na(species)]
      in_data <- outdated$name[match(accepted, outdated$species)]
      best <- fifelse(accepted %in% gbif_names, accepted, fcoalesce(in_data, accepted))
      settled <- which(!is.na(best))
      todo[name %in% unknown & status == "use", col_check := "not in the Catalogue of Life"]
      todo[settled, col_check := fcase(
        best[settled] == name, "species of its own",
        best[settled] %in% gbif_names, "same species as a known name",
        default = "synonym, accepted name used")]
      todo[settled, species := best[settled]]
    }

    # A record of such a name is left out when the known species has a record with the same
    # catalogue number, date and coordinates (blank matches blank): the same specimen under
    # both names. If any of the three differs, it is kept. Without a catalogue number, two
    # names in the same dataset are different specimens: an ant survey lists Pheidole urbana
    # and Pseudomyrmex urbanus from the same traps and days.
    flagged <- todo[!is.na(similar_to) | !is.na(maybe_same_species), .(row, similar_to, maybe_same_species)]
    if (nrow(flagged) > 0) {
      pairs <- flagged[, .(known = unlist(strsplit(c(similar_to, maybe_same_species), " | ", fixed = TRUE))),
                       by = row][!is.na(known)]
      specimen <- function(i) {
        text <- function(column) {
          x <- if (column %in% names(raw)) as.character(raw[[column]][i]) else rep("", length(i))
          fcoalesce(toupper(trimws(x)), "")
        }
        paste(text("catalogNumber"), substr(text("eventDate"), 1, 10),
              sprintf("%.5f", raw$decimalLatitude[i]), sprintf("%.5f", raw$decimalLongitude[i]), sep = "|")
      }
      known_rows <- which(raw$name_source == "GBIF" & raw$species %in% pairs$known)
      dataset <- function(i) if ("datasetKey" %in% names(raw)) raw$datasetKey[i] else rep(NA_character_, length(i))
      pairs[, `:=`(id = specimen(row), dataset = dataset(row))]
      known_specimens <- unique(data.table(known = raw$species[known_rows], id = specimen(known_rows),
                                           known_dataset = dataset(known_rows)))
      same <- merge(pairs, known_specimens, by = c("known", "id"), allow.cartesian = TRUE, sort = FALSE)
      same <- same[!startsWith(id, "|") | fcoalesce(dataset != known_dataset, TRUE)]
      todo[row %in% same$row, status := "same specimen as the known species"]
    }
  }

  fill <- todo[status == "use"]
  set(raw, i = fill$row, j = "species", value = fill$species)
  set(raw, i = fill$row, j = "taxonRank", value = "SPECIES")
  set(raw, i = fill$row, j = "name_source", value = "verbatimScientificName")
  if (verbose) {
    message("  Species names recovered from verbatimScientificName: ", nrow(fill), " records, ",
            uniqueN(fill$species), " species (", uniqueN(fill$name[fill$gbif_check == "corrected"]),
            " names corrected at GBIF, ", uniqueN(fill$name[grepl("^not", fill$gbif_check)]),
            " not matched); not used: ", sum(todo$status != "use"), " records, of which ",
            sum(todo$status == "same specimen as the known species"),
            " are specimens already present under a known name")
    message("  Catalogue of Life: ", uniqueN(fill$name[fill$col_check %in% "same species as a known name"]),
            " names joined to a known species, ",
            uniqueN(fill$name[fill$col_check %in% "synonym, accepted name used"]), " replaced by the accepted name, ",
            uniqueN(fill$name[fill$col_check %in% "species of its own"]), " confirmed as species")
  }
  listed <- todo[, .(records = .N, scientificName = scientificName[1]),
                 by = .(status = fifelse(status == "use", "used", status), name, species, gbif_check,
                        col_check, similar_to, maybe_same_species, family, order, class, phylum)]
  if (!is.null(earlier) && nrow(earlier) > 0) {
    listed <- rbind(listed, earlier[, .(status = "genus lookup", name = genus, family, order, class, phylum)],
                    fill = TRUE)
  }
  if (!is.null(col_names) && nrow(col_names) > 0) {
    listed <- rbind(listed, col_names[, .(status = "Catalogue of Life lookup", name, species, order, class)],
                    fill = TRUE)
  }
  setorder(listed, status, name)
  fwrite(listed, list_file)
  raw
}

clean_gbif <- function(
    input_file,
    output_file = NULL,
    max_uncertainty_m = 10000,
    min_year = 1800,
    verbose = TRUE,
    families = NULL,
    remove_centroids = TRUE,
    centroid_buffer_m = 1000,
    # filter 5c, independent of filter 5b
    remove_region_midpoints = TRUE,
    midpoint_buffer_m = 1000,
    # filter 0; the species lists are at the end of this file
    remove_domestic = TRUE,
    remove_introduced = TRUE,
    remove_extinct = TRUE,
    # species names GBIF left blank, taken from verbatimScientificName
    recover_names = TRUE,
    # second synonym check for recovered names GBIF's backbone does not know
    check_catalogue_of_life = TRUE,
    keep_name_columns = FALSE  # TRUE: also write scientificName and name_source
) {

  # Fail early (before reading a large file) if the centroid filter cannot run
  if (remove_centroids && !requireNamespace("CoordinateCleaner", quietly = TRUE)) {
    stop("The centroid filter needs the CoordinateCleaner package: ",
         "install.packages(\"CoordinateCleaner\"), or call clean_gbif(..., remove_centroids = FALSE).",
         call. = FALSE)
  }
  
  # A family subset must not overwrite the default "<input>_cleaned.csv",
  # which holds the cleaned version of the whole download
  if (!is.null(families) && is.null(output_file)) {
    stop("'output_file' must be given when 'families' is used.", call. = FALSE)
  }
  
  if (is.null(output_file)) {
    # For zip inputs, derive the output name from the CSV inside the archive
    if (tolower(tools::file_ext(input_file)) == "zip") {
      #csv_name <- grep("\\.csv$", unzip(input_file, list = TRUE)$Name, value = TRUE)[1] ##original, works
      csv_name <- grep("\\.(csv|tsv)$", unzip(input_file, list = TRUE)$Name, ignore.case = TRUE, value = TRUE) #fix to add TSV
      output_file <- file.path(dirname(input_file),
                               sub("\\.csv$", "_cleaned.csv", basename(csv_name)))
    } else {
      output_file <- sub("\\.csv$", "_cleaned.csv", input_file)
    }
  }
  
  if (verbose) message("Reading: ", input_file)
  
  # Support reading directly from zip archives
  fread_auto <- function(path, ...) {
    ext <- tolower(tools::file_ext(path))
    # GBIF .tsv downloads are unquoted; CSVs quote fields that contain commas.
    # GBIF "simple CSV" downloads are ALSO tab-delimited and unquoted despite the
    # .csv name, so sniff the header line: any tab => tab-delimited, unquoted.
    sniff_tab <- function(con) {
      first <- tryCatch(readLines(con, n = 1, warn = FALSE), finally = close(con))
      length(first) == 1 && grepl("\t", first, fixed = TRUE)
    }
    sep_for <- function(e, is_tab = FALSE) if (e == "tsv" || is_tab) "\t" else ","
    quote_for <- function(e, is_tab = FALSE) if (e == "tsv" || is_tab) "" else "\""

    if (ext == "zip") {
      csv_name <- grep("\\.(csv|tsv)$", unzip(path, list = TRUE)$Name, value = TRUE)
      if (length(csv_name) == 0) stop("No CSV found inside: ", path, call. = FALSE)
      if (length(csv_name) > 1) csv_name <- csv_name[1]
      
      # Check inner extension for zipped files
      inner_ext <- tolower(tools::file_ext(csv_name))
      
      is_tab <- sniff_tab(unz(path, csv_name))
      cmd <- sprintf('unzip -p "%s" "%s"', normalizePath(path, winslash = "/"), csv_name)
      data.table::fread(cmd = cmd, sep = sep_for(inner_ext, is_tab), quote = quote_for(inner_ext, is_tab), ...)
    } else {
      is_tab <- sniff_tab(file(path, "r"))
      data.table::fread(file = path, sep = sep_for(ext, is_tab), quote = quote_for(ext, is_tab), ...)
    }
  }
  
  #Peek at the first row of the file to see what headers actually exist
  file_headers <- names(fread_auto(input_file, nrows = 0))
  print(paste0("There are ", toString( length(file_headers)), " header columns in the raw data file."))
  
  
  # Read every column that describes the record: filter 11 compares them all.
  # Not read:
  #   * GBIF's own bookkeeping, which differs between copies of one record
  #   * columns fully determined by one that is read (higher taxonomy and taxon
  #     keys by the species, publisher by the dataset, day/month by eventDate)
  record_id_columns <- c("gbifID", "occurrenceID", "lastInterpreted")
  redundant_columns <- c("kingdom", "phylum", "class", "order", "genus",
                         "taxonKey", "speciesKey", "publishingOrgKey", "day", "month")
  if (is.null(families)) redundant_columns <- c(redundant_columns, "family")
  columns_to_keep <- setdiff(file_headers, c(record_id_columns, redundant_columns))
  
  #Read the file safely
  # (catalogue numbers as text, so that blanks stay blank and leading zeros count)
  text_columns <- intersect("catalogNumber", columns_to_keep)
  recovery_columns <- c("genus", "family", "order", "class", "phylum")
  can_recover <- recover_names &&
    all(c(recovery_columns, "species", "scientificName", "verbatimScientificName",
          "taxonRank") %in% file_headers)
  raw <- fread_auto(input_file,
                    select = union(columns_to_keep, if (can_recover) recovery_columns),
                    colClasses = if (length(text_columns)) list(character = text_columns))
  
  # Optional: restrict to the requested families before any other filter, so
  # the filter log below describes that subset only
  if (!is.null(families)) {
    if (!"family" %in% names(raw)) {
      stop("'families' was given but there is no 'family' column in: ", input_file, call. = FALSE)
    }
    keep_family <- raw$family %in% families
    if (verbose) message("  Restricting to families (", paste(families, collapse = ", "), "): ",
                         sum(keep_family), " of ", nrow(raw), " records")
    raw <- raw[keep_family]
  }
  
  if (can_recover) {
    raw <- recover_species_names(raw, sub("(\\.csv)?$", "_recoveredNames.csv", output_file), verbose,
                                 check_catalogue_of_life)
    raw[, (setdiff(recovery_columns, columns_to_keep)) := NULL]
  }

  # Records identified below species level: use the species name and treat them as
  # species records. GBIF's `species` column has no subspecies; where it is missing
  # or blank, the first two words of scientificName are used.
  below_species <- raw$taxonRank %in% c("SUBSPECIES", "VARIETY", "FORM")
  if (any(below_species)) {
    binomial <- if ("species" %in% names(raw)) raw$species[below_species] else rep("", sum(below_species))
    blank    <- is.na(binomial) | trimws(binomial) == ""
    if (any(blank) && "scientificName" %in% names(raw)) {
      binomial[blank] <- sub("^\\s*(\\S+)\\s+(\\([^)]*\\)\\s+)?(\\S+).*$", "\\1 \\3",
                             raw$scientificName[below_species][blank])
    }
    binomial <- gsub("\\s+", " ", trimws(binomial))
    keep <- !is.na(binomial) & grepl(" ", binomial, fixed = TRUE)
    rows <- which(below_species)[keep]
    name_column <- if ("species" %in% names(raw)) "species" else "scientificName"
    data.table::set(raw, i = rows, j = name_column, value = binomial[keep])
    data.table::set(raw, i = rows, j = "taxonRank", value = "SPECIES")
    if (verbose) message("  Identified below species level: ", length(keep), " records, ",
                         length(rows), " kept under their species")
  }
  
  # Fall back to scientificName when no species column is available
  if (!"species" %in% names(raw) && "scientificName" %in% names(raw)) {
    if (verbose) message("  'species' column not found; using scientificName as species")
    data.table::setnames(raw, "scientificName", "species")
  } else if ("species" %in% names(raw) && "scientificName" %in% names(raw)) {
    # Fill blank/NA species values from scientificName
    # Without the author in GBIF files ("Megachile moureana Silveira et al., 2002"); names of
    # higher groups are then dropped by filters 1 and 2
    blank <- which(is.na(raw$species) | raw$species == "")
    name <- raw$scientificName[blank]
    if ("taxonRank" %in% names(raw)) name <- fcoalesce(species_from_verbatim(name), as.character(name))
    if (length(blank) > 0) set(raw, i = blank, j = "species", value = name)
  }
  
  n_start <- nrow(raw)
  if (verbose) message("  Raw records: ", n_start)
  
  # --- Filter log helper ---
  filter_log <- function(dt, label) {
    n <- nrow(dt)
    if (verbose) message("  After ", label, ": ", n,
                         " (-", n_start - n, " cumulative)")
    n_start <<- n  # update for next delta (cumulative)
    dt
  }
  
  # 0. Fossils, humans and domestic animals
  if ("basisOfRecord" %in% names(raw)) {
    raw <- raw[!basisOfRecord %in% "FOSSIL_SPECIMEN"]
    raw <- filter_log(raw, "remove fossil specimens")
  }
  species_names <- gsub("\\s+", " ", trimws(raw$species))
  if (remove_extinct) {
    raw <- raw[!species_names %in% extinct_species]
    raw <- filter_log(raw, "remove extinct (fossil) species")
    species_names <- gsub("\\s+", " ", trimws(raw$species))
  }
  if (remove_domestic) {
    domestic <- species_names %in% domestic_species
    if ("scientificName" %in% names(raw)) {
      domestic <- domestic & !(species_names == "Lama glama" & grepl("guanicoe", raw$scientificName))
    }
    raw <- raw[!domestic]
    raw <- filter_log(raw, "remove humans and domestic animals")
  }
  if (remove_introduced) {
    raw <- raw[!gsub("\\s+", " ", trimws(species)) %in% introduced_species]
    raw <- filter_log(raw, "remove introduced species")
  }

  # 1. Species-level identification only
  dt <- raw[taxonRank == "SPECIES"]
  dt <- filter_log(dt, "taxonRank == SPECIES")
  
  # 2. Non-empty species name with a genus and an epithet. A few records of rank
  #    SPECIES give only a genus ("Myotis"), which would count as an extra species.
  dt <- dt[!is.na(species) & species != ""]
  dt <- filter_log(dt, "non-empty species name")
  dt <- dt[grepl("\\S\\s+\\S", species)]
  dt <- filter_log(dt, "remove names with only a genus")
  
  # 3. Remove undetermined / provisional IDs
  #    Covers: sp./spp./cf./aff./nr., bare trailing "sp", aggregates (agg.),
  #    sensu lato (sensu lato / s.l. / sl), informal group / complex designators,
  #    uncertain-ID markers (?) and hybrid markers (×).
  #    Trailing numeric morphotype suffixes like "Aus bus 1" are intentionally kept —
  #    none of these patterns match a trailing number.
  bad_pattern <- paste0(
    "\\b(sp|spp|cf|aff|nr)\\.",                  # undetermined epithets (no \\b after the period: it fails before a space)
    "|\\bsp$",                                    # bare "sp" at end of name
    "|\\bagg\\.?\\b",                             # aggregation (agg / agg.)
    "|\\bsensu\\s+lato\\b",                       # sensu lato (full form)
    "|\\bs\\.\\s*l\\.?\\b",                       # s.l. / s. l.
    "|\\bsl\\b",                                  # sl (abbreviated sensu lato)
    "|\\bgroup\\b",                               # informal species group
    "|\\bcomplex\\b",                             # informal species complex
    "|\\?",                                       # uncertain identification marker
    "|\u00d7"                                     # × hybrid marker (U+00D7)
  )
  dt <- dt[!grepl(bad_pattern, species, ignore.case = TRUE)]
  dt <- filter_log(dt, "remove undetermined / uncertain IDs")
  
  # 4. Valid coordinates
  dt <- dt[!is.na(decimalLatitude) & !is.na(decimalLongitude)]
  dt <- filter_log(dt, "valid coordinates")
  
  # 5. Coordinate uncertainty threshold
  #    Records with NA uncertainty are kept (many museum records lack this field)
  dt <- dt[is.na(coordinateUncertaintyInMeters) |
             coordinateUncertaintyInMeters <= max_uncertainty_m]
  dt <- filter_log(dt, paste0("uncertainty <= ", max_uncertainty_m, " m or NA"))

  # 5b. Country and province/state centroids
  #     Records placed on the centroid of a country or province are only
  #     georeferenced to that political unit. Filter 5 keeps them whenever the
  #     uncertainty field is blank, and they pile many species into one grid
  #     cell. cc_cen() uses CoordinateCleaner's bundled reference centroids;
  #     value = "flagged" returns TRUE for records that pass.
  if (remove_centroids && nrow(dt) > 0) {
    passes <- CoordinateCleaner::cc_cen(
      as.data.frame(dt[, .(species, decimalLongitude, decimalLatitude)]),
      lon = "decimalLongitude", lat = "decimalLatitude", species = "species",
      buffer = centroid_buffer_m, geod = TRUE, test = "both",
      value = "flagged", verbose = FALSE
    )
    dt <- dt[passes]
    dt <- filter_log(dt, paste0("remove country/province centroids (", centroid_buffer_m, " m buffer)"))
  }

  # 5c. Midpoints of countries and states that publishers really use
  #     Independent of 5b: it uses the list in region_midpoints (end of this file) and
  #     does not need CoordinateCleaner. 5b knows only its own reference centroids, and
  #     misses other midpoints of the same region, which can be over 100 km away.
  if (remove_region_midpoints && nrow(dt) > 0) {
    dt <- dt[!at_region_midpoint(decimalLongitude, decimalLatitude, midpoint_buffer_m)]
    dt <- filter_log(dt, paste0("remove known country/state midpoints (", midpoint_buffer_m, " m buffer)"))

    # Possible midpoints that are not in the list: rounded coordinates, no place name and
    # many species. Reported only, because real sites can look the same.
    if (verbose && "locality" %in% names(dt)) {
      suspects <- dt[abs(decimalLatitude * 4 - round(decimalLatitude * 4)) < 1e-6 &
                       abs(decimalLongitude * 4 - round(decimalLongitude * 4)) < 1e-6 &
                       (is.na(locality) | trimws(locality) == ""),
                     .(n_species = uniqueN(species)), by = .(decimalLatitude, decimalLongitude)]
      suspects <- suspects[n_species >= 10]
      if (nrow(suspects) > 0) {
        message("  CHECK: possible region midpoints, kept (add to region_midpoints if they are): ",
                paste0(suspects$decimalLatitude, ", ", suspects$decimalLongitude,
                       " (", suspects$n_species, " species)", collapse = "; "))
      }
    }
  }
  
  # 6. Presence records only
  # GBIF renamed the vocabulary in late 2026: PRESENT -> DETECTED (absences are
  # ABSENT / NOT_DETECTED). Keep both presence values so old and new downloads work.
  dt <- dt[occurrenceStatus %in% c("PRESENT", "DETECTED", "")]
  dt <- filter_log(dt, "PRESENT records")
  
  # 7. Remove records with high-impact GBIF issues
  #    These flags indicate the coordinates are likely wrong
  bad_issues <- c("ZERO_COORDINATE",
                  "COORDINATE_INVALID",
                  "COUNTRY_COORDINATE_MISMATCH",
                  "COORDINATE_OUT_OF_RANGE")
  has_bad <- Reduce(`|`, lapply(bad_issues, function(flag) grepl(flag, dt$issue)))
  dt <- dt[!has_bad]
  dt <- filter_log(dt, "remove bad GBIF issue flags")
  
  # 8. Remove cultivated / introduced / managed records
  #    Only applied when the field is present and non-empty; NA / blank records
  #    (the vast majority for invertebrates) are kept.
  #    GBIF writes interpreted values in camelCase ("introduced",
  #    "introducedAssistedColonisation"), so compare case-insensitively.
  #    MANAGED / CULTIVATED / INVASIVE are legacy values kept for older downloads.
  if ("establishmentMeans" %in% names(dt)) {
    remove_means <- c("MANAGED", "CULTIVATED", "INTRODUCED", "INVASIVE",
                      "INTRODUCEDASSISTEDCOLONISATION")
    dt <- dt[!(toupper(establishmentMeans) %in% remove_means)]
    dt <- filter_log(dt, "remove cultivated/introduced (establishmentMeans)")
  }
  
  # 9. Remove records with implausible collection years
  #    Keeps NA years (many older records lack this field).
  if ("year" %in% names(dt)) {
    current_year <- as.integer(format(Sys.Date(), "%Y"))
    dt <- dt[is.na(year) | year == 0L |
               (year >= min_year & year <= current_year)]
    dt <- filter_log(dt, paste0("plausible year (", min_year, "\u2013", current_year, ") or NA"))
  }
  
  # 10. Standardize species names (before duplicate removal so comparisons are clean)
  dt[, species := trimws(species)]
  dt[, species := gsub("\\s+", " ", species)]
  
  # 11. Remove identical records (every column about the specimen is the same;
  #     blanks match blanks). Records differing in anything, e.g. date or catalogue
  #     number, are separate specimens and are all kept. Publishing details are
  #     not compared: ~20,000 bee specimens are in two GBIF datasets, and their
  #     copies differ in nothing else.
  #     Skipped when the file has no specimen details (e.g. an already cleaned
  #     file): its repeated rows are real specimens, not copies.
  publishing_columns <- c("name_source", "datasetKey", "license", "rightsHolder", "issue", "mediaType")
  detail_columns <- c("eventDate", "catalogNumber", "recordNumber", "recordedBy")
  if (any(detail_columns %in% names(dt))) {
    dt <- unique(dt, by = setdiff(names(dt), publishing_columns))
    dt <- filter_log(dt, "remove identical records (all specimen columns match)")
  } else if (verbose) {
    message("  No specimen details in this file: identical-record filter skipped")
  }
  
  # 12. Remove copies of a specimen published in a second dataset: same species,
  #     coordinates and catalogue number, different dataset. Collector, locality,
  #     record type etc. are often spelled differently in the copy (e.g. ~7,900
  #     beetle records from two versions of one collection, 2026-12-27).
  #     The dataset holding most records of that number is kept, so repeats within
  #     one dataset stay. Blank catalogue numbers are never compared.
  if (all(c("catalogNumber", "datasetKey") %in% names(dt))) {
    specimen_key <- c("species", "decimalLatitude", "decimalLongitude", "catalogNumber")
    numbered     <- !is.na(dt$catalogNumber) & trimws(dt$catalogNumber) != ""
    per_dataset  <- dt[numbered, .(n_records = .N), by = c(specimen_key, "datasetKey")]
    setorder(per_dataset, -n_records, datasetKey)
    second_copy  <- per_dataset[duplicated(per_dataset, by = specimen_key)]
    dt <- dt[!second_copy, on = c(specimen_key, "datasetKey")]
    dt <- filter_log(dt, "remove copies of a catalogue number in a second dataset")
  }
  
  # --- Summary ---
  if (verbose) {
    message("\n  Final: ", nrow(dt), " records, ",
            uniqueN(dt$species), " species")
    message("  Writing: ", output_file)
  }
  
  # Write cleaned file (keep only the columns 01_GBIFAnalysis.R needs)
  # `species` is the best name and the only one the analysis uses. By default just four
  # columns, because the ant, bee and moth scripts expect exactly these.
  out <- dt[, c("species", "decimalLatitude", "decimalLongitude", "occurrenceStatus",
                if (keep_name_columns) intersect(c("scientificName", "name_source"), names(dt))), with = FALSE]
  fwrite(out, output_file)
  
  invisible(output_file)
}

# Extinct (fossil) species removed by filter 0 (494 names, 2026-12-27).
# Species that GBIF's species profiles mark as extinct and that the downloads know only
# from fossils and literature citations. Checked by hand: species GBIF marks as extinct
# by mistake (Tonatia saurophila, Dolichotis salinicola) and species lost in
# recent times (Neomonachus tropicalis) are not listed. Looked up: all mammals, and for the other
# groups the species in the Amazon grid known only from citations. Check again after a
# new download.
extinct_species <- c(
  "Trachytherus alloxus", "Lama gracilis",  # fossils without a clear GBIF flag
  "Abothrodon pricei", "Acrecebus fraileyi", "Acrophoca longirostris",
  "Acrophyseter deinodon", "Acrophyseter robustus", "Acyon myctoderos",
  "Agathaeromys donovani", "Agathaeromys praeuniversitatis", "Ahytherium aureum",
  "Albertogaudrya carahuasensis", "Alcidedorbignya inopinata", "Allqokirus australis",
  "Alouatta mauroi", "Alphadon austrinum", "Altitypotherium chucalensis",
  "Altitypotherium paucidens", "Anadasypus aequatorianus", "Anadasypus hondanus",
  "Anayatherium ekecoa", "Anayatherium fortis", "Andinodelphys cochabambensis",
  "Andinodus boliviensis", "Andinogale sallensis", "Anisolambda prodromus",
  "Antawallathentes illimani", "Antofagastia turneri", "Aotus dindensis",
  "Archaeohyrax suniensis", "Arctocephalus lomasiensis", "Arctotherium brasiliensis",
  "Arctotherium tarijense", "Arctotherium wingei", "Asmithwoodwardia scotti",
  "Asterostemma acostae", "Asterostemma gigantea", "Asterostemma venezolensis",
  "Astrapotherium christi", "Atocetus iquensis", "Australithax intermedia",
  "Australonyx aquae", "Australophoca changorum", "Balaenoptera siberi",
  "Belonodelphis peruanus", "Blastocerus blicki", "Bobbschaefferia fluminensis",
  "Bolivartherium codorensis", "Bolivartherium urumaquensis",
  "Bonapartherium serrensis", "Boreastylops lumbrerensis", "Boreostemma pliocena",
  "Borhyaenidium altiplanicus", "Borhyaenidium riggsi", "Bounodus enigmaticus",
  "Brachydelphis jahuayensis", "Brachydelphis mazeasi", "Brachyostracon cylindricum",
  "Branisamys luribayensis", "Branisella boliviana", "Brucemacfaddenia boliviensis",
  "Brujadelphis ankylorostris", "Cachiyacuy contamanensis", "Cachiyacuy kummeli",
  "Calchaquitherium mixtum", "Callistoe vincei", "Campanorco inauguralis",
  "Canaanimico amazonensis", "Canaanimys maquiensis", "Canis dirus", "Canis gregarius",
  "Canis proplatensis", "Caraguatypotherium munozi", "Carodnia inexpectans",
  "Carodnia vieirai", "Carolocoutoia ferigoloi", "Catagonus stenocephalus",
  "Catonyx cuvieri", "Cebupithecia sarmientoi", "Cephalomys bolivianus",
  "Cervus brachyceros", "Chavinziphius maxillocristatus", "Chilcacetus cavirhinus",
  "Chlamydotherium humboldtii", "Chlamydotherium typum", "Chlamytherium occidentale",
  "Chorobates villosissimus", "Chulpasia mattaueri", "Colombophis portai",
  "Colombophis spinosus", "Coniopternium primitivum", "Coquenia bondi",
  "Cordimus debuisonjei", "Cordimus hooijeri", "Cordimus raton",
  "Cranithlastus xibiensis", "Ctenomys cotocaensis", "Ctenomys subassentiens",
  "Cynthiacetus peruvianus", "Dasypus magnus", "Dasypus punctatus", "Dasypus sulcatus",
  "Derorhynchus singularis", "Desmodus draculae", "Diabolotherium nordenskioldi",
  "Dibelodon tropicus", "Dicolpomys fossor", "Dicotyles major", "Didelphis solimoensis",
  "Didelphopsis cabrerai", "Diochotichus vanbenedeni", "Dioplotherium allisoni",
  "Doellotatus chapadmalensis", "Doellotatus inornatus", "Dolichostylodon saltensis",
  "Drytomomys aequatorialis", "Dushimys larsi", "Dusicyon avus",
  "Eionaletherium tanycnemius", "Eoastrapostylops riolorense", "Eobranisamys riverai",
  "Eobranisamys romeropittmanae", "Eobrasilia coutoi", "Eodelphomys almeidacomposi",
  "Eodolichotis elachys", "Eodolichotis maddeni", "Eoespina woodi",
  "Eoincamys ameghinoi", "Eoincamys pascuali", "Eopicure kraglievichi",
  "Eopululo wigmorei", "Eosachacui lavocati", "Eosallamys paulacoutoi",
  "Eosallamys simpsoni", "Eosclerocalyptus proximus", "Eotypotherium chico",
  "Eoviscaccia boliviana", "Epidolops ameghinoi", "Equus andium", "Equus insulatus",
  "Equus santaeelenae", "Eremotherium sefvei", "Ernestokokenia parayirunhor",
  "Ernestokokenia protocenica", "Estesiella boliviensis", "Etayoa bacatensis",
  "Eumylodon chapadmalensis", "Eurygenium pacegnum", "Evolestes hadrommatos",
  "Federicoanaya sallaensis", "Felis atrox", "Felis fatalis", "Felis platensis",
  "Fredszalaya hunteri", "Gashternia carioca", "Gaylordia macrocynodonta",
  "Gaylordia mater", "Glossotheriopsis pascuali", "Glossotherium emmersoni",
  "Glossotherium giganteum", "Glossotherium tropicorum", "Glyptodon clavipes",
  "Glyptodon elongatus", "Glyptodon reticulatus", "Glyptodon tuberculatus",
  "Granastrapotherium snorki", "Guggenheimia brasiliensis", "Guggenheimia crocheti",
  "Guiomys unica", "Gyriabrus royoi", "Gyrinodon quassus", "Hadrokirus martini",
  "Hapalops angustipalatus", "Hegetotherium cerdasensis", "Hegetotherium mirabile",
  "Hemiauchenia paradoxa", "Henricosbornia magellanica", "Hilarcotherium castanedaii",
  "Hippidion principale", "Hippidion saldiasi", "Hiskatherium saintandrei",
  "Hoffstetterius imperator", "Holmesina paulacoutoi", "Holochilus primigenus",
  "Homalostylops atavus", "Homotherium venezuelensis", "Hondadelphys fieldsi",
  "Hondalagus altiplanensis", "Hondonadia pittmanae", "Hoplophorus euphractus",
  "Hoplophorus heusseri", "Huaridelphis raimondii", "Huilatherium pluripicatum",
  "Hydrochoeropsis dasseni", "Hypsitherium bolivianum", "Incacetus broggii",
  "Incadelphys antiquus", "Incadolops ucayali", "Incakujira anillodefuego",
  "Incamys bolivianus", "Indalecia grandensis", "Ischyrorhynchus vanbenedeni",
  "Itaboraidelphys camposi", "Jaskhadelphys minutus", "Khasia cordillerensis",
  "Kiotomops lopezi", "Kirutherium paititiensis", "Kiruwamaq chisu",
  "Kuntinaru boliviensis", "Lagonimico conclucatus", "Lama castelnaudi",
  "Lama intermedia", "Lama mesolithica", "Lamegoia conodonta", "Leontinia gaudryi",
  "Lestodon armatus", "Lestodon urumaquensis", "Livyatan melvillei",
  "Lomacetus ginsburgi", "Lomaphorops corallinus", "Lophiodolodus chaparralensis",
  "Lutreolina materdei", "Lycopsis longirostrus", "Macrauchenia patachonica",
  "Macrauchenia ullomensis", "Macroteleia yaguarum", "Marmosopsis juradoi",
  "Martinmiguelia fernandezi", "Mastodon platensis", "Mastotherium hyodon",
  "Mayulestes ferox", "Megadolodus molariformis", "Megalonyx bucklandi",
  "Megatherium altiplanicum", "Megatherium americanum", "Megatherium celendinense",
  "Megatherium laurillardi", "Megatherium lundi", "Megatherium medinae",
  "Megatherium sundti", "Megatherium tarijense", "Megatherium urbinai",
  "Mesoprocta hypsodus", "Messapicetus gregarius", "Metaxytherium crataegense",
  "Micodon kiotensis", "Micoureus laventica", "Microscleromys cribriphilus",
  "Microscleromys paradoxalis", "Microsteiromys jacobsi",
  "Microtypotherium choquecotense", "Migraveramus beatus", "Minusculodelphis minimus",
  "Minusculodelphis modicum", "Miocallicebus villaviejai", "Miocaperea pulchra",
  "Miocochilius anomopodus", "Miocochilius federicoi", "Mirandabradys socorrensis",
  "Mirandabradys urumaquensis", "Mirandatherium alipioi", "Mixotoxodon larensis",
  "Mizquedelphys pilpinensis", "Molinodus suarezi", "Monodelphopsis travassosi",
  "Moqueguahippus glycisma", "Mylodon robustus", "Mylodonopsis ibseni",
  "Myocastor perditus", "Mystacodon selenensis", "Nanoastegotherium prostatum",
  "Nanosiren sanchezi", "Nazcacetus urbinai", "Neoepiblema horridula",
  "Neoglyptatelus originalis", "Neoglyptatelus sincelejanus", "Neohippus martinei",
  "Neonematherium flabellatum", "Neophanomys biplicatus", "Neoreomys huilensis",
  "Neosaimiri annectens", "Neosaimiri fieldsi", "Neotamandua borealis",
  "Neotamandua conspicua", "Neotrigodon utoquineae", "Nesodon imbricatus",
  "Neuryurus giganteus", "Ninoziphius platyrostris", "Noctilio lacrimaelunaris",
  "Nothropus nordenskioldi", "Nothrotherium maquinense", "Notonychops powelli",
  "Notonycteris magdalenensis", "Notonycteris sucharadeus", "Nuciruptor rubricae",
  "Ocnopus gracilis", "Ocucajea picklingi", "Odobenocetops leptodon",
  "Odobenocetops peruvianus", "Odocoileus salinae", "Onohippidium devillei",
  "Pachyarmatherium brasiliense", "Pachyarmatherium tenebris", "Pachybiotherium minor",
  "Paedotherium minor", "Palaeobalaena bergi", "Palaeocladosictis mosesi",
  "Palaeolama aequatorialis", "Palaeolama crassa", "Palaeolama crequii",
  "Palaeolama major", "Palaeolama reissi", "Palaeolama weddelli",
  "Palaeothentes boliviensis", "Palyeidodon obtusum", "Palynephyllum antimaster",
  "Pampahippus arenalesi", "Pampahippus secundus", "Pampatemnus deuteros",
  "Pampatemnus infernalis", "Pampatherium paulacoutoi", "Panochthus greslebini",
  "Panochthus intermedius", "Paraborhyaena boliviana",
  "Parapropalaehoplophorus septentrionalis", "Parastegosimpsonia peruana",
  "Paroctodontotherium calleorum", "Pascualihippus boliviensis", "Patasola magdalenae",
  "Patene campbelli", "Patene simpsoni", "Paulocnus petrifactus",
  "Pedrolypeutes praecursor", "Pericotoxodon platignathus",
  "Periprotodidelphis bergqvistae", "Perulestes cardichi", "Perulestes fraileyi",
  "Perumys gyulavarii", "Perupithecus ucayaliensis", "Perutherium altiplanense",
  "Pharsophorus lacerans", "Pharsophorus mitis", "Phoberomys bordasi",
  "Phoberomys burmeisteri", "Phoberomys pattersoni", "Phugatherium cataclisticum",
  "Piscobalaena nana", "Piscocetus sacaco", "Piscolithax longirostris",
  "Piscophoca pacifica", "Piscorhynchus aenigmaticus", "Pithanotomys columnaris",
  "Pithiculites chenche", "Plaina intermedia", "Platyscaphokogia landinii",
  "Plesiotypotherium achirense", "Plesiotypotherium majus", "Pliodasypus vergelianus",
  "Pliopontos littoralis", "Posnanskytherium desaguaderoi",
  "Posnanskytherium inchasense", "Potamarchus murinus", "Potamops mascahehenes",
  "Potamosiren magdalenensis", "Prepidolops alonsoi", "Prepidolops molinai",
  "Proadinotherium saltoni", "Proargyrolagus bolivianus", "Proborhyaena gigantea",
  "Procaroloameghinia pricei", "Prodolichotis guerreroi", "Prodolichotis pridiana",
  "Proeremotherium eljebe", "Proeuphractus limpidus", "Proeuphractus scalabrinii",
  "Prohydrochoerus sirasakae", "Prolicaphrium sanalfonensis", "Promacrauchenia antiqua",
  "Propachyrucos schiaffinoi", "Proscelidodon patrius", "Prosqualodon australis",
  "Prostegotherium notostylopianum", "Protocyon orcesi", "Protocyon tarijensis",
  "Protocyon troglodytes", "Protodidelphis vanzolinii",
  "Protolipterna ellipsodontoides", "Protopithecus brasiliensis",
  "Pseudoglyptodon sallaensis", "Pseudoprepotherium confusum",
  "Pseudoprepotherium venezuelanum", "Pseudostegotherium chubutanum",
  "Pucadelphys andinus", "Pucanodus gagnieri", "Punapithecus minor",
  "Purperia cribatidens", "Pyramiodontherium scillatoyanei", "Pyrotherium macfaddeni",
  "Pyrotherium romerii", "Quebradahondomys potosiensis", "Reigia punae",
  "Rhodanodolichotis antepridiana", "Rhodanodolichotis vucetichae",
  "Rhynchippus brasiliensis", "Rhynchippus equinus", "Rhynchippus pumilus",
  "Ribodon limbatus", "Ricardomys longidens", "Riolestes capricornicus",
  "Riostegotherium yanei", "Robertbutleria mastodontoidea",
  "Roberthoffstetteria nationalgeographica", "Rumiodon inti",
  "Sairadelphys tocantinensis", "Sallacyon hoffstetteri",
  "Salladolodus deuterotherioides", "Sallamys pascuali", "Sallamys quispea",
  "Sallatherium altiplanense", "Sasawatsu mahaynaq", "Satshatemnus bonapartei",
  "Saurocetes argentinus", "Scaphokogia cochlearis", "Scelidodon tarijensis",
  "Scelidotherium bolivianum", "Scelidotherium cuvieri", "Scelidotherium leptocephalum",
  "Scelidotherium patrium", "Scelidotherium reyesi", "Scelidotherium tarijense",
  "Schaubia elenensis", "Schizodelphis bobengi", "Scirrotherium carinatum",
  "Scirrotherium hondaensis", "Sclerocalyptus ornatus", "Scleromys colombianus",
  "Scleromys quadrangulatus", "Scleromys schurmanni", "Selenogonus narinoensis",
  "Sillustania quechuense", "Simoclaenus sylvaticus", "Simpsonotus major",
  "Simpsonotus praecursor", "Smilodon gracilis", "Smilodon populator",
  "Solimoea acrensis", "Stenodon campbelli", "Stirtonia tatacoensis",
  "Stirtonia victoriae", "Suniodon catamarcensis", "Supayacetus muizoni",
  "Szalinia gracilis", "Tacheria troyana", "Tafimys powelli", "Tapirus tarijensis",
  "Taubatherium major", "Taubatherium paulacoutoi", "Telicomys amazonensis",
  "Thadanius hoffstetteri", "Thalassocnus antiquus", "Thalassocnus carolomartini",
  "Thalassocnus littoralis", "Thalassocnus natans", "Thalassocnus yaucensis",
  "Theriodictis tarijensis", "Thylamys colombianus", "Thylamys minutus",
  "Tiuclaenus cotasi", "Tiuclaenus minutus", "Tiuclaenus robustus", "Tiulordia floresi",
  "Toxodon gezi", "Toxodon platensis", "Trachytherus spegazzinianus",
  "Trachytherus subandinus", "Tricoelodus boliviensis", "Trigodonops lopesi",
  "Trigonostylops apthomasi", "Tursiops oligodon", "Umayodus raimondi",
  "Urumaquia robusta", "Victorlemoineia prototypica", "Villarroelia totoyoi",
  "Wamradolops tsullodon", "Wirunodon chanku", "Xenastrapotherium aequatorialis",
  "Xenastrapotherium amazonense", "Xenastrapotherium chaparralensis",
  "Xenastrapotherium kraglievichi", "Xenorhinotherium bahiense", "Xyophorus bondesioi",
  "Yuruatherium tropicalis", "Zarhachis flagellator", "Zeusdelphys complicatus"
)

# Humans and domestic animals removed by filter 0
domestic_species <- c(
  "Homo sapiens", "Bos taurus", "Bubalus bubalis", "Canis lupus", "Canis familiaris",
  "Capra hircus", "Cavia porcellus", "Equus africanus", "Equus asinus",
  "Equus caballus", "Equus ferus", "Felis catus", "Felis silvestris", "Lama glama",
  "Mesocricetus auratus", "Mustela putorius", "Oryctolagus cuniculus", "Ovis aries",
  "Sus domesticus", "Sus scrofa", "Vicugna pacos"
)

# Introduced species removed by filter 0 (335 names, 2026-12-27).
# Species in the data, and a few common pests, that are not native anywhere in mainland
# South America. From the
# Global Registers of Introduced and Invasive Species (GRIIS) of the Amazon countries, plus
# well-known introductions they miss. Checked on 2026-12-27 against the GRIIS lists of all
# countries and GBIF distributions; the 42 names that added all occur in the Amazon grid. Species introduced from one part of South America
# to another (Linepithema humile, Callithrix penicillata) are not listed, nor are widespread
# species of debated origin (Nesticodes rufipes, Clogmia albipunctatus, Zosis geniculata,
# Maruca vitrata, Hypolimnas misippus, Neoscona nautica, Micropholcus fauroti).
introduced_species <- c(
  # Mammals
  "Antilope cervicapra", "Axis axis", "Cervus elaphus", "Dama dama",
  "Herpestes auropunctatus", "Herpestes javanicus", "Hippopotamus amphibius",
  "Lepus capensis", "Lepus europaeus", "Lepus victoriae", "Macaca nigra",
  "Mus musculus", "Mus saxicola", "Panthera leo", "Panthera pardus", "Panthera tigris",
  "Rattus norvegicus", "Rattus rattus", "Vulpes vulpes",
  # Reptiles
  "Anolis aeneus", "Anolis cristatellus", "Anolis extremus", "Anolis marmoratus",
  "Anolis porcatus", "Anolis sagrei", "Anolis trinitatis", "Ctenosaura similis",
  "Gehyra mutilata", "Hemidactylus angulatus", "Hemidactylus brookii",
  "Hemidactylus flaviviridis", "Hemidactylus frenatus", "Hemidactylus garnotii",
  "Hemidactylus mabouia", "Hemidactylus turcicus", "Indotyphlops braminus",
  "Lepidodactylus lugubris", "Pantherophis guttatus", "Tarentola mauritanica",
  # Frogs
  "Bufo bufo", "Eleutherodactylus johnstonei", "Eleutherodactylus martinicensis",
  "Eleutherodactylus planirostris", "Lithobates catesbeianus", "Lithobates clamitans",
  "Osteopilus septentrionalis", "Xenopus laevis",
  # Bees, wasps and ants
  "Ageniaspis citricola", "Ampulex compressa", "Anthidium manicatum",
  "Anthidium oblongatum", "Aphytis lepidosaphes", "Apis mellifera", "Bombus lucorum",
  "Bombus ruderatus", "Bombus terrestris", "Cardiocondyla emeryi",
  "Cardiocondyla mauritanica", "Cardiocondyla minutior", "Cardiocondyla nuda",
  "Cardiocondyla obscurior", "Cardiocondyla venustula", "Cardiocondyla wroughtonii",
  "Cotesia flavipes", "Cotesia glomerata", "Evania appendigaster",
  "Hylaeus leptocephalus", "Hylaeus punctatus", "Hypoponera eduardi",
  "Hypoponera punctatissima", "Megachile lanata", "Monomorium destructor",
  "Monomorium floricola", "Monomorium pharaonis", "Odontomachus simillimus",
  "Osmia niveata", "Paratrechina longicornis", "Pheidole megacephala", "Pyramica emmae",
  "Pyramica membranifera", "Sceliphron curvatum", "Sirex noctilio", "Strumigenys emmae",
  "Strumigenys membranifera", "Tapinoma melanocephalum", "Technomyrmex albipes",
  "Technomyrmex vitiensis", "Tetramorium bicarinatum", "Tetramorium caespitum",
  "Tetramorium caldarium", "Tetramorium guineense", "Tetramorium immigrans",
  "Tetramorium lanuginosum", "Tetramorium lucayanum", "Tetramorium simillimum",
  "Trichomyrmex destructor", "Vespa crabro", "Vespa orientalis", "Vespula germanica",
  # Beetles
  "Acanthocinus griseus", "Adalia bipunctata", "Alphitobius diaperinus",
  "Alphitobius laevigatus", "Anoplophora glabripennis", "Anthrenus verbasci",
  "Araecerus fasciculatus", "Attagenus fasciatus", "Brachypera zoilus",
  "Callosobruchus chinensis", "Callosobruchus maculatus", "Cheilomenes sexmaculata",
  "Chilocorus nigritus", "Coccinella septempunctata", "Coccinella transversalis",
  "Coccotrypes carpophagus", "Coccotrypes dactyliperda", "Coelophora inaequalis",
  "Coenonica puncticollis", "Cosmopolites sordidus", "Cryptolaemus montrouzieri",
  "Cylas formicarius", "Dactylosternum abdominale", "Digitonthophagus gazella",
  "Dinoderus minutus", "Dryocoetes autographus", "Euoniticellus intermedius",
  "Harmonia axyridis", "Harmonia conformis", "Harmonia quadripunctata",
  "Hippodamia variegata", "Hylotrupes bajulus", "Hypothenemus hampei",
  "Lasioderma serricorne", "Minthea rugicollis", "Myrmecocephalus concinnus",
  "Necrobia ruficollis", "Necrobia rufipes", "Novius cardinalis", "Onthophagus taurus",
  "Oryctes nasicornis", "Oryzaephilus surinamensis", "Philonthus discoideus",
  "Phoracantha recurva", "Phoracantha semipunctata", "Polytus mellerborgi",
  "Protaetia fusca", "Protaetia morio", "Protaetia orientalis", "Rhyzopertha dominica",
  "Rodolia cardinalis", "Scaurus uncinus", "Sitophilus granarius",
  "Sitophilus linearis", "Sitophilus oryzae", "Sitophilus zeamais",
  "Stegobium paniceum", "Stricticollis tobias", "Tenebrio molitor", "Tenebrio obscurus",
  "Tribolium castaneum", "Tribolium confusum", "Trichius fasciatus",
  "Typhaea stercorea", "Urophorus humeralis", "Xylosandrus compactus",
  "Xylosandrus morigerus",
  # Flies
  "Aedes aegypti", "Aedes albopictus", "Atherigona orientalis", "Bactrocera carambolae",
  "Bactrocera dorsalis", "Calliphora vicina", "Ceratitis capitata",
  "Chrysomya albiceps", "Chrysomya megacephala", "Chrysomya putoria",
  "Chrysomya rufifacies", "Culex quinquefasciatus", "Drosophila ananassae",
  "Drosophila bipectinata", "Drosophila busckii", "Drosophila immigrans",
  "Drosophila malerkotliana", "Drosophila melanogaster", "Drosophila simulans",
  "Drosophila suzukii", "Eristalinus megacephalus", "Eristalinus taeniops",
  "Eristalis tenax", "Fannia canicularis", "Fannia scalaris", "Haematobia irritans",
  "Hydrotaea chalcogaster", "Lucilia caesar", "Lucilia cuprina", "Lucilia sericata",
  "Musca domestica", "Muscina stabulans", "Pseudolynchia canariensis",
  "Sarcophaga ruficornis", "Scaptodrosophila latifasciaeformis",
  "Scathophaga stercoraria", "Stomoxys calcitrans", "Syritta flaviventris",
  "Syritta pipiens", "Tipula oleracea", "Zaprionus indianus", "Zaprionus tuberculatus",
  # Bugs
  "Aleurocanthus woglumi", "Aonidiella aurantii", "Aonidiella orientalis",
  "Aphis aurantii", "Aphis citricidus", "Aphis craccivora", "Aphis fabae",
  "Aphis gossypii", "Aphis medicaginis", "Aphis nerii", "Aphis spiraecola",
  "Aspidiotus destructor", "Aulacorthum solani", "Bemisia tabaci",
  "Brevicoryne brassicae", "Cerataphis brasiliensis", "Ceroplastes rubens",
  "Ceroplastes rusci", "Chrysomphalus dictyospermi", "Cimex hemipterus",
  "Cimex lectularius", "Coccus hesperidum", "Coccus viridis", "Diaphorina citri",
  "Glycaspis brimblecombei", "Halyomorpha halys", "Hyalopterus pruni",
  "Hysteroneura setariae", "Icerya purchasi", "Icerya seychellarum",
  "Ischnaspis longirostris", "Lepidosaphes beckii", "Maconellicoccus hirsutus",
  "Myzus persicae", "Neomyzus circumflexus", "Nezara viridula", "Parasaissetia nigra",
  "Peregrinus maidis", "Phenacoccus solenopsis", "Planococcus citri",
  "Pseudaonidia trilobitiformis", "Pseudococcus longispinus", "Pulvinaria psidii",
  "Rhopalosiphoninus latysiphon", "Rhopalosiphum maidis",
  "Rhopalosiphum rufiabdominalis", "Saccharicoccus sacchari", "Saissetia coffeae",
  "Thaumastocoris peregrinus", "Tuberolachnus salignus", "Unaspis citri",
  # Moths and butterflies
  "Achroia grisella", "Ategumia adipalis", "Cadra cautella", "Catopsilia florella",
  "Corcyra cephalonica", "Cydia pomonella", "Diaphania indica", "Galleria mellonella",
  "Helicoverpa armigera", "Lampides boeticus", "Opogona omoscopa",
  "Parapoynx fluctuosalis", "Pectinophora gossypiella", "Phyllocnistis citrella",
  "Pieris brassicae", "Pieris napi", "Pieris rapae", "Plodia interpunctella",
  "Plutella xylostella", "Simplicia cornicalis", "Sitotroga cerealella",
  "Tecia solanivora", "Tineola bisselliella", "Utetheisa pulchella",
  # Spiders, scorpions, ticks and mites
  "Argiope bruennichi", "Artema atlanta", "Badumna longinqua", "Chelifer cancroides",
  "Crossopriza lyoni", "Cyrtophora citricola", "Cyrtophora cylindroides",
  "Dysdera crocata", "Hasarius adansoni", "Heteropoda venatoria", "Isometrus maculatus",
  "Latrodectus geometricus", "Menemerus bivittatus", "Menemerus semilimbatus",
  "Oecobius navus", "Oligonychus coffeae", "Panonychus citri", "Pholcus phalangioides",
  "Plexippus paykulli", "Raoiella indica", "Rhipicephalus microplus",
  "Rhipicephalus sanguineus", "Smeringopus pallidus", "Spermophora senoculata",
  "Steatoda grossa", "Steatoda nobilis", "Steatoda triangulosa", "Tegenaria domestica",
  "Tegenaria pagana", "Tetranychus urticae", "Varroa destructor", "Zygiella x-notata",
  # Cockroaches, termites, mantises and crickets
  "Acheta domesticus", "Blatta orientalis", "Blattella germanica",
  "Coptotermes formosanus", "Coptotermes gestroi", "Cryptotermes dudleyi",
  "Cryptotermes havilandi", "Diploptera punctata", "Gryllodes sigillatus",
  "Mantis religiosa", "Nauphoeta cinerea", "Neostylopyga rhombifolia",
  "Periplaneta americana", "Periplaneta australasiae", "Periplaneta brunnea",
  "Periplaneta fuliginosa", "Pycnoscelus surinamensis", "Rhyparobia maderae",
  "Supella longipalpa", "Tenodera sinensis"
)

# Midpoints of countries and states that differ from CoordinateCleaner's reference centroids
# (44 points, 2026-12-27). Found by listing the points with many species but no place name in
# all GBIF downloads and checking them one by one. iBOL (the DNA barcode dataset)
# puts records known only by country at its own midpoint, without giving an uncertainty.
region_midpoints <- data.table::as.data.table(matrix(c(
  "Brazil", -11.524631, -54.35521, "iBOL",
  "Brazil", -10.31, -53.26, "Polish museums",
  "Brazil", -10.23, -53.26, "Polish museums",
  "Brazil", -12.4996, -54.0332, "others",
  "Peru", -8.522718, -74.11416, "iBOL",
  "Peru", -9.926, -75.059, "Polish museums",
  "Peru", -9.895, -75.845, "others",
  "Colombia", 4.187754, -72.64451, "iBOL",
  "Colombia", 4.215, -72.993, "Polish museums",
  "Ecuador", -1.564272, -78.46304, "iBOL",
  "Ecuador", -1.34, -79.376, "Polish museums",
  "Ecuador", -1.714, -78.394, "others",
  "Bolivia", -16.73125, -64.45209, "iBOL",
  "Bolivia", -17.057, -64.995, "Polish museums",
  "Bolivia", -16.994, -64.995, "Polish museums",
  "Venezuela", 7.148325, -66.36492, "iBOL",
  "Guyana", 4.68212, -58.9135, "iBOL",
  "Suriname", 4.09872, -55.8555, "iBOL",
  "French Guiana", 3.85743, -53.32232, "iBOL",
  "French Guiana", 3.91451, -53.24036, "TAXREF",
  "Para", -4, -53, "rounded",
  "Para", -3.21056, -53.044, "others",
  "Amazonas (Brazil)", -3.75, -64.5, "rounded",
  "Amazonas (Brazil)", -5, -63, "rounded",
  "Rondonia", -11, -63, "rounded",
  "Acre", -9, -70, "rounded",
  "Roraima", 2.25, -61.25, "rounded",
  "Mato Grosso", -13, -56, "rounded",
  "Mato Grosso do Sul", -20.5, -55, "rounded",
  "Minas Gerais", -18, -44, "rounded",
  "Minas Gerais", -18.5122, -44.555, "others",
  "Goias", -15.58071, -49.63623, "others",
  "Rio Grande do Sul", -30, -54, "rounded",
  "Santa Catarina", -27, -50, "rounded",
  "Sao Paulo", -22, -49, "rounded",
  "Jujuy (Argentina)", -23, -66, "rounded",
  "Meta", 3.5, -73, "rounded",
  "Choco", 6, -77, "rounded",
  "Choco", 6.17122, -76.9918, "others",
  "Antioquia", 7, -75.5, "rounded",
  "Narino", 1.5, -78, "rounded",
  "Valle del Cauca", 3.75, -76.5, "rounded",
  "Tolima", 4.01855, -75.1621, "others",
  "Cochabamba", -17.5, -65.6667, "others"
), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("region", "lat", "lon", "used_by"))))
region_midpoints[, `:=`(lat = as.numeric(lat), lon = as.numeric(lon))]

# TRUE for coordinates within buffer_m metres of a point in region_midpoints
at_region_midpoint <- function(lon, lat, buffer_m = 1000) {
  hit <- rep(FALSE, length(lon))
  for (i in seq_len(nrow(region_midpoints))) {
    dy <- (lat - region_midpoints$lat[i]) * 110600
    dx <- (lon - region_midpoints$lon[i]) * 111300 * cos(region_midpoints$lat[i] * pi / 180)
    hit <- hit | (!is.na(dx) & !is.na(dy) & dx^2 + dy^2 <= buffer_m^2)
  }
  hit
}
