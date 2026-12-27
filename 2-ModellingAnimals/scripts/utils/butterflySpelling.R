# butterflySpelling.R: spelling check for butterfly names
#
# CleanTaxonNames.R corrects names with GBIF, but when GBIF cannot match a misspelled
# name it only returns the genus, and the name was then kept as typed ("Battus velus" for
# B. belus). GBIF also "corrects" some butterflies to other insects. This file adds:
#   1. butterfly_spelling       misspellings checked by hand (2026-12-27)
#   2. butterfly_names_to_keep  real or uncertain names that must not be "corrected"
#   3. fix_butterfly_spelling() applies list 1 and tidies spaces and capitals
#   4. find_misspelled()        compares names GBIF does not know with known names
# Used by data/butterfl-curated/checkingRecordsfinal.R and
# data/butterflies/cleanGBIF_butterflies.R. Needs the stringdist package.

# misspelled = correct
butterfly_spelling <- c(
  # Two or more letters wrong, or a misspelled genus
  "Acria curimedia" = "Aeria eurimedia",
  "Adeloypa violacea" = "Adelotypa violacea",
  "Adelotypa hubneri" = "Adelotypa huebneri",
  "Apaustus pracilis" = "Apaustus gracilis",
  "Calospila rodhope" = "Calospila rhodope",
  "Celacnorrhinus disjunctus" = "Celaenorrhinus disjunctus",
  "Chalodeta theadora" = "Chalodeta theodora",
  "Denivia tisus" = "Denivia lisus",
  "Erichtodes antonina" = "Erichthodes antonina",
  "Eugelasia brevicauda" = "Euselasia brevicauda",
  "Mesene ephapus" = "Mesene epaphus",
  "Mesosemia eurnene" = "Mesosemia eumene",
  "Mesosemia ultica" = "Mesosemia ulrica",
  "Metacharis regatis" = "Metacharis regalis",
  "Papias fainis" = "Papias phainis",
  "Parcella amatynchina" = "Parcella amarynthina",
  "Semosemia tenella" = "Semomesia tenella",
  "Setabis flammuta" = "Setabis flammula",
  "Siderone yalanchis" = "Siderone galanthis",
  "Synatgis ochra" = "Synargis ochra",
  "Synatgis phillone" = "Synargis phillone",
  "Telermiades cpicalus" = "Telemiades epicalus",
  "Themone poccila" = "Themone poecila",
  "Thypedanus crameri" = "Typhedanus crameri",
  "Vertius fuldai" = "Vettius fuldai",
  # Two spellings of one species in the GBIF download; the commoner one is used
  "Aeria eurimedea" = "Aeria eurimedia",
  "Dryas julia" = "Dryas iulia",
  "Oleria lerda" = "Oleria ilerda",
  "Oleria lerdina" = "Oleria ilerdina",
  "Perisama bonplandii" = "Perisama bomplandii"
)

# Kept as written: close to another name, but a different species or not certain
butterfly_names_to_keep <- c(
  "Thecla linus",  # an old hairstreak name, not clearly a misspelling of Thecla lisus
  "Abaeis arbela", "Callicore aegina", "Callicore hystaspes", "Calpodes salius",
  "Hypoleria aelia", "Iaspis castinotus", "Malaveria affinis", "Melinaea maelus",
  "Microceris blanda", "Modestia modesta"
)

# Tidy spaces, write the species part in lower case ("Emesis Lucinda") and apply the list
fix_butterfly_spelling <- function(x) {
  x <- trimws(gsub("\\s+", " ", x))
  capital <- grepl("^[A-Z][a-z]+ [A-Z][a-z]+$", x)
  x[capital] <- paste0(substr(x[capital], 1, 1), tolower(substring(x[capital], 2)))
  hit <- match(x, names(butterfly_spelling))
  x[!is.na(hit)] <- unname(butterfly_spelling[hit[!is.na(hit)]])
  x
}

# Compare names GBIF could not match with known names (allowing swapped letters).
# Returns the closest known name with at most two letters different, in the same genus or
# one with a genus at most two letters different. `apply` is TRUE when exactly one letter
# differs, only one known name is that close, and the name is not in the keep list; the rest
# is for checking by hand.
find_misspelled <- function(unmatched, known, keep = butterfly_names_to_keep) {
  binomial <- "^[A-Z][a-z]+ [a-z-]+$"
  not_a_species <- " (sp|spp|nr|aff|cf)$"
  unmatched <- setdiff(unique(unmatched[grepl(binomial, unmatched) &
                                          !grepl(not_a_species, unmatched)]), keep)
  known <- setdiff(unique(known[grepl(binomial, known) & !grepl(not_a_species, known)]),
                   unmatched)
  none <- data.frame(name = character(), suggestion = character(),
                     letters_different = numeric(), apply = logical())
  rows <- lapply(unmatched, function(n) {
    d <- stringdist::stringdist(n, known, method = "osa")
    best <- min(d, Inf)
    if (best > 2) return(NULL)
    close <- known[d == best]
    data.frame(name = n, suggestion = paste(close, collapse = " | "),
               letters_different = best, apply = best == 1 && length(close) == 1)
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows)) none else rows
}
