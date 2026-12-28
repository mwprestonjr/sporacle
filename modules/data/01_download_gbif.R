#data/01_download_gbif.R: Download observation records of a species from GBIF
#Writes observations_file (config/settings.R) in the format data/02_remove_duplicates expects:
#ID, Species, latitude, longitude, day, month, year, plus uncertainty_m (stated coordinate
#uncertainty in metres, NA if unstated), which where/02_train_model uses to keep only precise locations
#Used for species whose file in config/species/ sets gbif_download <- TRUE; the bundled species need no download.
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(jsonlite)

if (!gbif_download) stop(sprintf("config/species/%s.R does not set gbif_download <- TRUE, so there is nothing to download", species))

api <- "https://api.gbif.org/v1"

#GET a GBIF API URL and parse the JSON, retrying on network errors and HTTP 429/5xx
gbif_get <- function(url, tries = 5) {
	for (attempt in 1:tries) {
		result <- tryCatch(fromJSON(paste(readLines(url(url, headers = c("User-Agent" = "sporacle-pipeline (R)")), warn = FALSE, encoding = "UTF-8"), collapse = "\n")),
			error = function(e) e, warning = function(w) w)
		if (!inherits(result, "condition")) return(result)
		message(sprintf("  GBIF request failed (%s), retry %d of %d", conditionMessage(result), attempt, tries))
		Sys.sleep(2^attempt)
	}
	stop("GBIF request failed: ", url)
}

#Optional species settings, for species GBIF lists under another name. Their defaults are here rather than in
#config/settings.R because editing that file makes make rerun every species
if (!exists("gbif_taxon_name")) gbif_taxon_name <- scientific_name #name to look up in GBIF's taxonomy
if (!exists("gbif_verbatim_names")) gbif_verbatim_names <- character(0) #also fetch records published under these names

#Resolve the name to a GBIF taxon key (exact, accepted name in Fungi)
match <- gbif_get(sprintf("%s/species/match?kingdom=Fungi&strict=true&name=%s", api, URLencode(gbif_taxon_name)))
if (is.null(match$usageKey) || match$matchType != "EXACT") stop(sprintf("GBIF has no exact match for %s", gbif_taxon_name))
taxon_key <- if (!is.null(match$acceptedUsageKey)) match$acceptedUsageKey else match$usageKey
cat(sprintf("%s: GBIF taxon key %s (%s)\n", gbif_taxon_name, taxon_key, match$status))

#Records with coordinates in gbif_region, a full date in gbif_years and no geospatial issues.
#The search API pages 300 records at a time, up to 100,000 records.
region <- gbif_region
query <- sprintf("%s/occurrence/search?hasCoordinate=true&hasGeospatialIssue=false&occurrenceStatus=PRESENT&year=%d,%d&basisOfRecord=HUMAN_OBSERVATION&basisOfRecord=PRESERVED_SPECIMEN&basisOfRecord=OBSERVATION&limit=300",
	api, gbif_years[1], gbif_years[2])
if (length(gbif_country) > 0) query <- paste0(query, paste0("&country=", gbif_country, collapse = "")) #ISO 3166 codes
if (!is.null(region)) query <- sprintf("%s&decimalLongitude=%g,%g&decimalLatitude=%g,%g", query, region[1], region[2], region[3], region[4])
fields <- c("key", "species", "decimalLatitude", "decimalLongitude", "day", "month", "year", "coordinateUncertaintyInMeters", "datasetKey", "basisOfRecord")
searches <- c(paste0("&taxonKey=", taxon_key),
	if (length(gbif_verbatim_names) > 0) paste0("&verbatimScientificName=", sapply(gbif_verbatim_names, URLencode, reserved = TRUE)))
pages <- list()
for (search in searches) {
	offset <- 0
	repeat {
		page <- gbif_get(sprintf("%s%s&offset=%d", query, search, offset))
		if (length(page$results) > 0) {
			res <- page$results
			for (f in setdiff(fields, names(res))) res[[f]] <- NA
			pages[[length(pages) + 1]] <- res[, fields]
		}
		offset <- offset + 300
		cat(sprintf("  %d of %d records\n", min(offset, page$count), page$count))
		if (isTRUE(page$endOfRecords) || offset >= 100000) break
		Sys.sleep(0.2)
	}
}
records <- do.call(rbind, pages)
records <- records[!duplicated(records$key), ] #a record can match several searches
n_all <- NROW(records)

#Keep records with a full date and coordinates precise enough for the weather data. Many morel records
#on iNaturalist have obscured locations (uncertainty ~30 km): usable with ~55 km weather cells,
#not with the ~1 km static layers, so where/02_train_model applies the stricter where_max_uncertainty_m.
records <- records[!is.na(records$day) & !is.na(records$month) & !is.na(records$year), ]
n_dated <- NROW(records)
precise <- is.na(records$coordinateUncertaintyInMeters) | records$coordinateUncertaintyInMeters <= gbif_max_uncertainty_m
records <- records[precise, ]
cat(sprintf("%d records; %d with a full date; %d with coordinate uncertainty <= %g m (or unstated)\n",
	n_all, n_dated, NROW(records), gbif_max_uncertainty_m))

#Format for data/02_remove_duplicates
observations <- data.frame(
	ID = paste0("GBIF", records$key),
	Species = scientific_name,
	latitude = records$decimalLatitude,
	longitude = records$decimalLongitude,
	day = records$day,
	month = records$month,
	year = records$year,
	uncertainty_m = records$coordinateUncertaintyInMeters)
observations <- observations[order(observations$year, observations$month, observations$day), ]

out <- from_root(observations_file)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.table(observations, file = paste0(out, ".part"), sep = ",", row.names = FALSE)
invisible(file.rename(paste0(out, ".part"), out))

#Datasets the records came from, for citation (GBIF asks users to cite a download DOI for publication)
datasets <- as.data.frame(table(datasetKey = records$datasetKey), stringsAsFactors = FALSE)
datasets <- datasets[order(-datasets$Freq), ]
write.table(datasets, file = sub("\\.csv$", "_datasets.csv", out), sep = ",", row.names = FALSE)
cat(sprintf("Wrote %d records to %s\n", NROW(observations), observations_file))
