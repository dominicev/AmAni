# GBIF Occurrence Cleaning — Filter Notes
# AmAni pipeline | 2-ModellingAnimals/scripts/00_cleanGBIF.R
# Last updated: 2026-12-27

---

## Filters currently implemented (00_cleanGBIF.R)

Numbering follows the script.

| # | Filter | Notes |
|---|--------|-------|
| 1 | `taxonRank == "SPECIES"` | Removes genus-, family-, and order-level records. Subspecies, varieties and forms are kept under their species name (since **2026-12-27**, see below) |
| 2 | Species name with genus and epithet | Genus-only names are removed (since **2026-12-27**). Blank / NA `species` is first filled from `scientificName`; drops what is still blank |
| 3 | Undetermined / uncertain IDs | `sp.`, `spp.`, `cf.`, `aff.`, `nr.`, bare trailing `sp`, `agg.`, `sensu lato`, `s.l.`, `sl`, `group`, `complex`, `?`, `×`. Pattern fixed **2026-12-23**, see below |
| 4 | Missing coordinates | Drops rows with NA lat or lon |
| 5 | Coordinate uncertainty > 10 km | NA uncertainty records are kept (many museum records lack this field) |
| 5b | Country / province centroids | Within 1 km of a centroid (`CoordinateCleaner::cc_cen()`) — **added 2026-12-03** |
| 5c | Country / state midpoints that publishers use | Within 1 km of a point in `region_midpoints`; separate from 5b — **added 2026-12-27** |
| 6 | Presence records only | Keeps `occurrenceStatus` PRESENT, DETECTED (GBIF's new term, late 2026) or blank |
| 7 | High-impact GBIF issue flags | `ZERO_COORDINATE`, `COORDINATE_INVALID`, `COUNTRY_COORDINATE_MISMATCH`, `COORDINATE_OUT_OF_RANGE` |
| 8 | Cultivated / introduced records | `establishmentMeans` in MANAGED, CULTIVATED, INTRODUCED, INVASIVE, INTRODUCEDASSISTEDCOLONISATION. Case-insensitive **since 2026-12-07**; blank values kept |
| 9 | Implausible collection year | Year < 1800 or > current year; NA and 0 kept |
| 10 | Whitespace standardisation | Trim + collapse internal whitespace in species name |
| 11 | Identical records | Every column about the specimen matches (blanks match blanks). GBIF record IDs and publishing details (dataset, licence, rights holder, issue flags, media) are ignored. Changed **2026-12-26**, see below |
| 12 | Copies in a second dataset | Same species, coordinates and catalogue number in more than one GBIF dataset: only the dataset with most records of that number is kept. Repeats within one dataset stay; blank catalogue numbers are never compared. Added **2026-12-27**, see below |

### Handled elsewhere in the pipeline

| Step | Where | Notes |
|------|-------|-------|
| Misspellings and synonyms | `scripts/utils/CleanTaxonNames.R` | GBIF backbone match; optional (`fix_taxon_names = TRUE`), runs after `clean_gbif()`. Can write doubtful and unresolved names to a review file |
| Curated / GBIF overlap | `scripts/01_GBIFAnalysis.R` | Combined files only (`source` column): GBIF records of a species are dropped in grid cells where a curated dataset already has it. Curated rows are never deduplicated |
| Study area | `scripts/01_GBIFAnalysis.R` | Records outside the Amazon grid are dropped at the spatial join |

### Filter 3 fix (2026-12-23)

Until this date, abbreviations followed by a space were not matched, so `Aus cf. bus`, `Aus aff. bus`,
`Aus nr. bus` and `Aus sp. 1` passed through. They are now removed. No such names were found in the 19
`*_cleaned_taxaFixed.csv` files on the laptop, or in `ants_combined.csv` and `bees_combined.csv`.

### Filter 11 change (2026-12-26)

Until this date one record was kept per species x coordinate, so per-cell Chao1 counted localities
rather than specimens and scored well-collected cells as poorly sampled. Now only true copies are
removed and `_cleaned.csv` files hold one row per specimen. Publishing details are ignored because
about 20,000 bee specimens are published in two GBIF datasets and differ in nothing else.
The plant script (`curatingRawPlantData.R`) follows the same rule, and since 2026-12-27 also filter 12
(copies of a catalogue number published in a second dataset) and a plant-only rule for duplicate
herbarium sheets, see below. The plant data files in use were built before these changes (one record per
name x coordinate) and have not been rebuilt.
Files cleaned before this date must be rebuilt from the raw download. `min_occurrences` thresholds
now count specimens.

### Filter 12 (2026-12-27)

The Humboldt Institute's beetle collection is on GBIF in two versions that share catalogue numbers but
spell collector, locality, institution or record type differently, so filter 11 kept both copies
(7,919 records in the beetle download). Across the downloads tested, the copies removed agree with the record kept
on collector name in 96-100% of cases. The plant script has the same rule.

### Duplicate herbarium sheets, plants only (2026-12-27)

Botanists send sheets of one plant to several herbaria, each with its own catalogue number, so filters 11
and 12 keep them all. `curatingRawPlantData.R` counts them as one collection: same species (after name
standardisation), grid cell, coordinates, date and collecting number (`recordNumber`, letters and digits only).
- With a full date the collector is not compared, because its spelling varies: where it differs, 97% of matches
  share a name and < 2% look unrelated.
- Without a full date (blank, year or month only, or a date range) the collector must also match (ignoring case, accents and punctuation).
- Records with no usable number (blank, "s.n.") are never treated as duplicate sheets.

### Fossils, humans, domestic and introduced animals (filter 0, 2026-12-27)

Removed: records GBIF labels as fossil specimens; 494 extinct species (`extinct_species`, at the end of `00_cleanGBIF.R`), because most
fossils are entered as literature citations; and humans and domestic animals (`domestic_species`). Dogs are filed under Canis lupus and feral horses under Equus ferus. Guanacos are filed under
Lama glama and are kept, using their scientificName. The extinct list comes from GBIF's species profiles, less the species
that have observations or specimens of living animals. Check it again after a new download.

Introduced species (`introduced_species`, 335 names) are species not native anywhere in mainland South America. The list was made by
matching the data to the GRIIS registers for Brazil, Peru, Colombia, Bolivia, Venezuela, Guyana, French Guiana and the Galapagos, then
checking each match by hand and adding known introductions the registers miss. Kept: species moved
within South America (Linepithema humile, Callithrix penicillata) and widespread species of debated origin
(Nesticodes rufipes, Clogmia albipunctatus, Zosis geniculata, Maruca vitrata, Hypolimnas misippus, Neoscona nautica,
Micropholcus fauroti). A second check (2026-12-27) against the GRIIS registers of all countries, GBIF distributions and synonyms
added 42 species that occur in the Amazon grid, e.g. Cheilomenes sexmaculata, and found none on the list that is native here.

`01_GBIFAnalysis.R` applies the same lists to every file it reads, so curated data are covered.

### Midpoints of countries and states (filters 5b and 5c, 2026-12-27)

Filter 5b (`CoordinateCleaner::cc_cen()`, added 2026-12-03) removes records within 1 km of its reference centroids. It works,
but it has only one exact centroid per state and a few per country. Publishers use other midpoints, often 10 to 200 km away,
and 5b caught 1 of the first 40 found. A wider buffer is not the answer: 25 km would catch 19 of
40 and remove real sites. Filter 5c is a separate step with its own switch (`remove_region_midpoints`). `region_midpoints` (end of `00_cleanGBIF.R`) lists 44 points, checked one by one:

- **iBOL** (the DNA barcode dataset) has its own midpoint for each country. Records there have no uncertainty.
- **Two Polish museum datasets** have their own midpoints for Brazil, Peru, Colombia, Ecuador and Bolivia.
- **Rounded state midpoints**, e.g. -4, -53 for Para.

Records within 1 km of these are removed, in GBIF data and in every file read by `01_GBIFAnalysis.R`. After a new
download, look for the message "CHECK: possible region midpoints": it names rounded points with 10 or more species and no
place name. They are kept, because real sites can look the same. Midpoints of municipalities are not covered.

**Plants** have the same problem on a larger scale. `curatingRawPlantData.R` has its own independent step
(`remove_plant_midpoints`), with 275 points in `0-CuratingPlantData/scripts/utils/plantRegionMidpoints.R`. Most come from
the Field Museum and Geneva herbaria. Before the step, the midpoints of Brazil and Peru were the two richest plant cells in
the Amazon. The plant data and everything that uses plant richness need a rerun after this change.

### Butterfly spelling check (2026-12-27)

`CleanTaxonNames.R` kept names GBIF could not match as typed, so misspellings such as *Battus velus* (*B. belus*) counted as
extra species. `scripts/utils/butterflySpelling.R` adds a list of misspellings checked by hand, a list of names to leave alone,
and a comparison of unknown names with known ones: one letter different is corrected, two letters is only reported. GBIF
replacements outside Lepidoptera are refused (e.g. the skipper *Calpodes salius* became a beetle).

- Curated data: `data/butterfl-curated/checkingRecordsfinal.R`. Read `spelling_corrections.csv` (everything changed) and the
  `possible_misspelling` rows of `names_to_review.csv` after each run, and add decisions to the lists.
- GBIF download: names come from GBIF, so only a few double spellings are merged (`cleanGBIF_butterflies.R`).

### Species lists entered as records

Kept (decided 2026-12-27), except lists placed at the midpoint of a country or state.

### Individual counts: outline only, not coded (2026-12-27)

If `individualCount` is ever used as abundance for Chao1:

1. Use counts only from physical specimens, not sightings or camera traps. Trap surveys entered as observations can be approved
   one dataset at a time.
2. Ignore counts from literature citations; some are totals for a whole study.
3. Treat blank or zero as 1.
4. If several rows share species, place, date, collector and the same count above 1, use that count once.
5. Cap each count at 3. Chao1 only separates one, two and more.
6. Count colonies as 1 (termites, ants, social bees and wasps), in GBIF and curated data.
7. Use counts only for completeness. The minimum-records cutoff still counts records.
8. Compare each group with and without counts before adopting.

A rougher version changed median completeness by 0.02 or less in every group.

### Subspecies and genus-only names (2026-12-27)

Records identified to subspecies, variety or form used to be dropped. `clean_gbif()` now keeps them under their
species: "Genus species subspecies" becomes "Genus species". Left out, as before:
subspecies of domestic and introduced animals (filter 0).
Names with only a genus ("Myotis") are removed even when GBIF ranks them as SPECIES, because each
counted as an extra species.

### Species names recovered from verbatimScientificName (2026-12-27)

GBIF leaves `species` blank when it cannot match the publisher's name, and gives only the genus or
a higher group in `scientificName`. The publisher's name is still in `verbatimScientificName`.
`clean_gbif()` (`recover_species_names()`) now puts it in `species` before all filters, so every
filter applies to these records too. `scientificName` is never changed.

| GBIF gives | Rule |
|---|---|
| A genus | Used if the genus is the same in `genus`, `scientificName` and the verbatim name; otherwise listed as "different genus" |
| A family | Used unless the genus is known (this download, then GBIF) only from another family. Genera unknown to GBIF, e.g. the metalmark *Lasaia*, are used |
| An order or higher | Used only if the genus is known from that group |
| A barcode cluster (BOLD code) | Not used |

- Not used: uncertain names (sp., cf., aff., nr., "?"), hybrids, codes, species groups.
- Every name goes through the GBIF backbone check (`clean_taxon_names()`), one query per order.
  A replacement from another order or class, or a spelling change of more than 2 letters, is not applied.
- `<output>_recoveredNames.csv` lists every name, the name used, and those not used with the reason.
  Check two columns by hand: `maybe_same_species` (same epithet and family in another genus, so
  possibly one species counted twice) and `similar_to` (one letter from a known name).
  The file also saves the GBIF answers for the next run; delete it to look them up again.
- **Second synonym check, added and tested 2026-12-27:** names the backbone does not know are
  looked up in the Catalogue of Life (through GBIF), together with their known look-alikes, since the
  known name can be the outdated one. Names of one species get the name already in the GBIF data and
  keep all their records; other synonyms get the accepted name. Result in the column `col_check`.
  In a sample of 200 look-alike names, the list settled 71 (33 the same species, 38 different).
  Frogs: 18 names joined to a known species (mostly *Serranobatrachus* = *Pristimantis*), 2 replaced,
  75 confirmed. Flies: 23 joined, 40 replaced, 179 confirmed, of 694 names.
  `recovered_names_to_check.csv` was made before this check.
  `Leps_combo_final/dataCuration.R` takes the family of recovered moth names from the list of
  recovered names; without it they had no family and were dropped.
- A record whose name is flagged in either column is left out when the known species already has a
  record with the same catalogue number, date and coordinates (blank matches blank; but without
  a catalogue number, two names in the same dataset count as different specimens). If any of the
  three differs, it is kept, **under its recovered name**, so the two names still count as two species.
- Butterflies also go through the butterfly spelling check (`data/butterflies/cleanGBIF_butterflies.R`).
- A plant or fungus name on an animal record that GBIF names only to family or higher (e.g. *Tapirira
  guianensis* on a flycatcher) is left out if GBIF knows that exact species outside the animals. Added
  2026-12-27 after the rebuild; only flycatchers and mammals were rebuilt with it. One fungus name
  (*Fusicladium fagi*, 4 records) stays in the Hymenoptera until the next rebuild.
- **Which name list (2026-12-27):** rgbif 3.9.0 (on the Ubuntu since 2026-12-18) looks names up in the
  Catalogue of Life unless told otherwise; 3.8.5 (laptop) uses the GBIF backbone. Every call now names its
  list (`checklistKey`): the GBIF backbone for all species names, the Catalogue of Life only for the second
  synonym check and for the bird range-map name tables, which were built with it. Before this, the butterfly
  corrections (GBIF and curated) used Catalogue of Life names while the other groups used the backbone.
- `01_GBIFAnalysis.R` uses `species` and drops `scientificName`: the range-filling step prefers a
  `scientificName` column and would otherwise use the uncorrected name.
- In both `01_GBIFAnalysis.R` and the manager's combining step, a blank `species` is no longer filled
  with a genus or family name.

### Rebuilding the GBIF files

All general rules are in `clean_gbif()`, so `run_animal_model(clean = TRUE)` applies them. The
`cleanGBIF_<organism>.R` script in each data folder gives the same `_cleaned.csv`; its `_taxaFixed.csv` reuses the
name corrections already made (`data/cleanWithExistingNames.R`) instead of looking the names up at GBIF again.
Extra spaces in names are also removed when any file, curated or GBIF, is read by `01_GBIFAnalysis.R`.

### Organism-specific corrections (2026-12-27)

- **Dung beetles:** `data/dungb/dungBeetleGenera.R` is the one list of dung beetle genera (Scarabaeinae). DungBeetles, dungb_combined
  and the two curated runs all use it. Use `cleanGBIF_dungb.R`, not `clean = TRUE`: the download is
  the whole family Scarabaeidae. Then rerun `data/dungb_curated/curateDate.R`.
- **Curated odonates:** `data/odonata_curated/fixCuratedOccurrences.R` corrects swapped, sign-less and
  degrees-minutes-seconds coordinates and extra spaces in names.

---

## Not implemented

| Filter | Priority | Notes |
|--------|----------|-------|
| Round-coordinate proxy filter | High | Flag/remove records where both lat AND lon are rounded to ≤ 2 decimal places when `coordinateUncertaintyInMeters` is NA. Approx 1 km at the equator, which is finer than the 22 km study grid, so arguably acceptable, but worth flagging |
| GBIF taxon match failure flags | Medium | `issue` values `TAXON_MATCH_NONE` and `TAXON_MATCH_HIGHERRANK` indicate records where GBIF couldn't confidently assign taxonomy. The rank filter catches some but not all of these |
| Invasive species (explicit list) | Done 2026-12-27 | See filter 0 (`introduced_species`) |
| iNaturalist-sourced records for invertebrates | Low | iNaturalist records (`datasetKey == 50c9509d-22c7-4a22-a47d-8c48425ef4a7`) are crowd-sourced and often lack expert validation for invertebrate groups. An optional flag to exclude or downweight them may be appropriate for some taxon groups |

Deduplication by `gbifID` was also suggested; it is not needed, since `gbifID` is unique within a download.

---

## Notes on morphotype-style suffixes

Records like `"Aus bus 1"` or `"Aus bus 2a"` (trailing numeric/alphanumeric after a valid binomial)
are intentionally **kept** — they represent field morphotypes and are a legitimate part of some
curated datasets even if they don't correspond to formally described species.
Numeric-epithet OTUs (e.g. `"Aus 12"`) are not matched by filter 3 either; filter 1 handles most of them.

---

## Parameter reference (clean_gbif)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `input_file` | — | Path to raw GBIF CSV or ZIP |
| `output_file` | NULL | Derived from input if NULL |
| `max_uncertainty_m` | 10000 | Coordinate uncertainty ceiling (metres); NA records kept |
| `min_year` | 1800 | Earliest plausible collection year |
| `verbose` | TRUE | Print per-filter record counts |
| `families` | NULL | Optional character vector; keep only these families before filtering (requires `output_file`). Used by the ant and bee curation scripts on the Hymenoptera download |
| `remove_centroids` | TRUE | Apply filter 5b; needs the `CoordinateCleaner` package |
| `remove_domestic` | TRUE | Remove the species in `domestic_species` (filter 0) |
| `remove_introduced` | TRUE | Remove the species in `introduced_species` (filter 0) |
| `remove_extinct` | TRUE | Remove the species in `extinct_species` (filter 0) |
| `remove_region_midpoints` | TRUE | Filter 5c; works without filter 5b |
| `midpoint_buffer_m` | 1000 | Distance for filter 5c, in metres |
| `recover_names` | TRUE | Fill blank `species` from `verbatimScientificName` (new names need the internet) |
| `check_catalogue_of_life` | TRUE | Second synonym check for recovered names (not yet tested) |
| `keep_name_columns` | FALSE | Also write `scientificName` and `name_source` to the cleaned file, for checking |
| `centroid_buffer_m` | 1000 | Distance from a centroid (metres) within which records are removed |
