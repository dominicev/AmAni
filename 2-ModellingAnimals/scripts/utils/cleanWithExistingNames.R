# clean_with_existing_names(): used by the cleanGBIF_*.R script in each organism's
# folder (2026-12-27).
#
# Cleans a raw GBIF download with clean_gbif() (scripts/00_cleanGBIF.R), which holds
# all general cleaning rules, then writes <output>_taxaFixed.csv with the name
# corrections already present in the existing cleaned / taxaFixed pair. The result
# is the same as run_animal_model(clean = TRUE), except that names are not looked up
# at GBIF again. Names recovered from verbatimScientificName are the exception:
# clean_gbif() checks those at GBIF itself and lists them in
# <output>_recoveredNames.csv.
#
#   raw          raw GBIF download (.csv or .zip); several paths = use the first that exists
#   output_file  cleaned file to write

library(data.table)

clean_with_existing_names <- function(raw, output_file) {
  raw <- raw[file.exists(raw)][1]
  if (is.na(raw)) stop("Raw GBIF download not found", call. = FALSE)
  fixed_file <- sub("\\.csv$", "_taxaFixed.csv", output_file)

  # Name corrections in use: the two files have the same rows in the same order
  old <- fread(output_file); new <- fread(fixed_file)
  if (nrow(old) != nrow(new) ||
      !isTRUE(all.equal(old$decimalLatitude, new$decimalLatitude)) ||
      !isTRUE(all.equal(old$decimalLongitude, new$decimalLongitude))) {
    stop(output_file, " and its _taxaFixed file do not match row by row. ",
         "Run clean_taxon_names() on it first.", call. = FALSE)
  }
  name_map <- unique(data.table(from = old$species, to = trimws(gsub("\\s+", " ", new$species))))
  stopifnot(!anyDuplicated(name_map$from))

  clean_gbif(raw, output_file = output_file)

  out <- fread(output_file)
  hit <- match(out$species, name_map$from)
  out[!is.na(hit), species := name_map$to[hit[!is.na(hit)]]]
  fwrite(out, fixed_file)
  message("Names corrected as before: ", sum(name_map$from != name_map$to),
          "; names new to this file (from GBIF, or recovered and already checked at GBIF): ",
          uniqueN(out$species[is.na(hit)]))
  invisible(output_file)
}
