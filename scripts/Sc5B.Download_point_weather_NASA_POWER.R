#Script 5B. Download daily point weather from NASA POWER - a light alternative to the AgERA5 rasters used by Script 6
#Instead of global daily rasters, fetches daily time series only for the grid cells that hold records:
#one request per 0.5 x 0.625 degree POWER (MERRA-2) cell, cached as data/power/cells/<lat>_<lon>.csv.
#Cells already downloaded are skipped, so an interrupted run resumes where it stopped.
#Use Script 6B to extract features from these series.
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root

#POWER daily variables standing in for the six AgERA5 folders:
#T2M = Tmean, T2M_MAX = Tmax, T2M_MIN = Tmin (C); PRECTOTCORR = Precip (mm/day); WS10M = Wind (m/s); SNODP = Snow depth (cm)
power_vars <- c("T2M", "T2M_MAX", "T2M_MIN", "PRECTOTCORR", "WS10M", "SNODP")
power_dir <- Sys.getenv("POWER_DIR", "data/power")
if (!grepl("^([A-Za-z]:)?[/\\]", power_dir)) power_dir <- here(power_dir) #relative paths are relative to the project root
cell_dir <- file.path(power_dir, "cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
options(HTTPUserAgent = "sporacle-pipeline (R)")

#Centre of the POWER grid cell containing each point: 0.5 deg latitude x 0.625 deg longitude
power_cell <- function(lat, lon) {
	cell_lat <- floor(lat / 0.5 + 0.5) * 0.5
	cell_lon <- floor((lon + 180) / 0.625 + 0.5) * 0.625 - 180
	cell_lon[cell_lon >= 180] <- cell_lon[cell_lon >= 180] - 360
	data.frame(cell_lat, cell_lon)
	}
cell_file <- function(lat, lon) file.path(cell_dir, sprintf("%.3f_%.3f.csv", lat, lon))

#Load the dataset of observations and temporal pseudo-absences prepared by Script 5
event_data <- read.table(here("results", "C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled_prepared_for_features_extraction.csv"), header=TRUE, sep = ",")
record_dates <- as.Date(sprintf("%d-%02d-%02d", event_data$year, event_data$month, event_data$day))

#Features look back 365 days, so download whole calendar years from the year before the first record
start_date <- as.Date(paste0(format(min(record_dates) - 364, "%Y"), "-01-01"))
end_date <- as.Date(paste0(format(max(record_dates), "%Y"), "-12-31"))

cells <- unique(power_cell(event_data$latitude, event_data$longitude))
cat("Records:", NROW(event_data), " POWER cells:", NROW(cells), " Period:", format(start_date), "to", format(end_date), "\n")

#Download one cell; returns a data frame with a date column and one column per variable (-999 = missing -> NA)
download_cell <- function(lat, lon) {
	url <- sprintf("https://power.larc.nasa.gov/api/temporal/daily/point?parameters=%s&community=AG&latitude=%.3f&longitude=%.3f&start=%s&end=%s&format=CSV",
		paste(power_vars, collapse = ","), lat, lon, format(start_date, "%Y%m%d"), format(end_date, "%Y%m%d"))
	tmp <- tempfile(fileext = ".csv")
	on.exit(unlink(tmp))
	for (attempt in 1:5) {
		ok <- tryCatch({ download.file(url, tmp, quiet = TRUE, mode = "wb"); TRUE }, error = function(e) { message("  ", conditionMessage(e)); FALSE })
		if (ok) break
		if (attempt == 5) stop("Download failed after 5 attempts: ", url)
		Sys.sleep(2^attempt) #back off: 2, 4, 8, 16 s
	}
	lines <- readLines(tmp, warn = FALSE)
	header_end <- grep("-END HEADER-", lines, fixed = TRUE)
	if (!length(header_end)) stop("Unexpected response for cell ", lat, ", ", lon, ":\n", paste(head(lines), collapse = "\n"))
	body <- read.csv(text = lines[(header_end + 1):length(lines)])
	body$date <- if ("DOY" %in% names(body)) as.Date(body$DOY - 1, origin = paste0(body$YEAR, "-01-01")) else as.Date(sprintf("%d-%02d-%02d", body$YEAR, body$MO, body$DY))
	body <- body[c("date", power_vars)]
	body[power_vars][body[power_vars] == -999] <- NA
	body
	}

#Download every cell that is not cached yet (or whose cache doesn't cover the period)
for (i in seq_len(NROW(cells))) {
	f <- cell_file(cells$cell_lat[i], cells$cell_lon[i])
	if (file.exists(f)) {
		cached_dates <- as.Date(read.csv(f)$date)
		if (min(cached_dates) <= start_date && max(cached_dates) >= end_date) next
	}
	weather <- download_cell(cells$cell_lat[i], cells$cell_lon[i])
	write.csv(weather, paste0(f, ".part"), row.names = FALSE)
	file.rename(paste0(f, ".part"), f) #only complete files get the final name
	if (i %% 25 == 0 || i == NROW(cells)) cat("Downloaded cell", i, "of", NROW(cells), "\n")
	Sys.sleep(0.5) #be polite to the service
}

#Index of cells for this dataset - written last, so it only exists once every cell is downloaded
cells$file <- basename(cell_file(cells$cell_lat, cells$cell_lon))
write.csv(cells, file.path(power_dir, "cells_index.csv"), row.names = FALSE)
cat("All", NROW(cells), "cells available in", cell_dir, "\n")
