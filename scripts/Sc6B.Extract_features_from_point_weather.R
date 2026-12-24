#Script 6B. Extract features (predictors) for each data point from NASA POWER point weather (downloaded by Script 5B)
#Same 67 features, names and day windows as Script 6, computed from daily time series instead of raster stacks.
#Window indices are copied from Script 6: for a record on day d, a stack of n days holds days d-n+1 ... d (layer n = record day).
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root

power_dir <- Sys.getenv("POWER_DIR", "data/power")
if (!grepl("^([A-Za-z]:)?[/\\]", power_dir)) power_dir <- here(power_dir) #relative paths are relative to the project root

#Load dataset of observations and temporal pseudo-absences to use for feature extraction
event_data <- read.table(here("results", "C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled_prepared_for_features_extraction.csv"), header=TRUE, sep = ",")

#Define name of file that stores results
file_to_save <- here("results", "Extracted_features_POWER_C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv")

#Sort by date, as in Script 6
event_data$dates <- as.Date(sprintf("%d-%02d-%02d", event_data$year, event_data$month, event_data$day))
event_data <- event_data[order(event_data$dates), ]

#General functions (as in Script 6)
#Julian day
Jday <- function(DATE) {
	WS <- as.Date("2012-01-01", format = "%Y-%m-%d")
	#Convert dates from any year to 2012 dates
	d <- as.Date(strftime(DATE, format="2012-%m-%d"))
	(as.numeric(d) - as.numeric(WS))+1
}

#Function to round all numeric columns in final table
round_df <- function(x, digits) {
	numeric_columns <- sapply(x, class) == 'numeric'
	x[numeric_columns] <-  round(x[numeric_columns], digits)
	x
	}

#Centre of the POWER grid cell containing each point (same as Script 5B)
power_cell <- function(lat, lon) {
	cell_lat <- floor(lat / 0.5 + 0.5) * 0.5
	cell_lon <- floor((lon + 180) / 0.625 + 0.5) * 0.625 - 180
	cell_lon[cell_lon >= 180] <- cell_lon[cell_lon >= 180] - 360
	data.frame(cell_lat, cell_lon)
	}

#Sum of values above a threshold, and sum of absolute values below one (the raster code sets the rest to 0 and sums)
sum_above <- function(x, t) sum(x[x > t])
cold_sum <- function(x, t, inclusive = FALSE) sum(abs(if (inclusive) x[x <= t] else x[x < t]))

#All features for one record. w = daily series for its cell; d = index of the record's day in w; J = Julian day
record_features <- function(w, d, J) {
	stack <- function(v, n) v[(d - n + 1):d] #n-day stack ending on the record day, like rast(files[(d-n+1):d])

	#MEAN TEMPERATURE (365-day stack)
	MET <- stack(w$tmean, 365)
	MET_C <- MET - 273.15
	since_j <- MET_C[abs(J - 366):365] #since 1 January (Julian day 1)
	d90 <- MET_C[274:365]; d60 <- MET_C[306:365]; d30 <- MET_C[336:365]
	d15_30 <- MET_C[336:350]; d15 <- MET_C[351:365]; d7 <- MET_C[359:365]
	met <- c(
		MET_1to2 = mean(MET[363:364]), MET_1to5 = mean(MET[360:364]), MET_5to10 = mean(MET[355:359]),
		MET_11to15 = mean(MET[350:354]), MET_16to20 = mean(MET[345:349]), MET_21to30 = mean(MET[335:344]),
		MET_31to40 = mean(MET[325:334]), MET_41to50 = mean(MET[315:324]), MET_51to60 = mean(MET[305:314]),
		MET_m1 = mean(MET[336:365]), MET_m2 = mean(MET[306:335]), MET_m3 = mean(MET[276:305]),
		MET_m4 = mean(MET[246:275]), MET_m5 = mean(MET[216:245]), MET_m6 = mean(MET[186:215]),
		MET_tr4 = mean(MET[1:91]), MET_tr3 = mean(MET[92:183]), MET_sm2 = mean(MET[1:183]), MET_year = mean(MET[1:365]),
		gdd0_j = sum_above(since_j, 0), gdd7_j = sum_above(since_j, 7), gdd15_j = sum_above(since_j, 15),
		ccum5_j = cold_sum(since_j, 5), ccum10_j = cold_sum(since_j, 10),
		gdd2_90days = sum_above(d90, 2), gdd2_60days = sum_above(d60, 2), gdd2_30days = sum_above(d30, 2),
		gdd2_1530days = sum_above(d15_30, 2), gdd2_15days = sum_above(d15, 2), gdd2_7days = sum_above(d7, 2),
		ccum5_30days = cold_sum(d30, 5, inclusive = TRUE))

	#PRECIPITATION (365-day stack)
	PRE <- stack(w$precip, 365)
	pre <- c(
		PRE_1to2 = sum(PRE[363:364]), PRE_1to4 = sum(PRE[361:364]), PRE_5to8 = sum(PRE[357:360]),
		PRE_9to12 = sum(PRE[353:356]), PRE_13to16 = sum(PRE[349:352]), PRE_1to8 = sum(PRE[357:364]),
		PRE_9to16 = sum(PRE[349:356]), PRE_17to24 = sum(PRE[341:348]), PRE_25to32 = sum(PRE[333:340]),
		PRE_33to47 = sum(PRE[318:332]), PRE_48to62 = sum(PRE[303:317]),
		PRE_m1 = sum(PRE[336:365]), PRE_m2 = sum(PRE[306:335]), PRE_m3 = sum(PRE[276:305]), PRE_m4 = sum(PRE[246:275]),
		PRE_m5 = sum(PRE[216:245]), PRE_m6 = sum(PRE[186:215]), PRE_m7 = sum(PRE[156:185]),
		PRE_tr4 = sum(PRE[1:91]), PRE_tr3 = sum(PRE[92:183]), PRE_sm2 = sum(PRE[1:183]), PRE_year = sum(PRE[1:365]))

	#MINIMUM and MAXIMUM TEMPERATURE (31-day stacks), WIND (16-day stack), SNOW (31-day stack)
	MIT <- stack(w$tmin, 31); MAT <- stack(w$tmax, 31); WIND <- stack(w$wind, 16); SNOW <- stack(w$snow, 31)
	other <- c(
		MIT_1to7 = mean(MIT[24:30]), MIT_8to14 = mean(MIT[17:23]), MIT_15to21 = mean(MIT[10:16]),
		MAT_1to7 = mean(MAT[24:30]), MAT_8to14 = mean(MAT[17:23]), MAT_15to21 = mean(MAT[10:16]),
		WIND_1to3 = mean(WIND[12:14]), WIND_1to7 = mean(WIND[8:14]), WIND_8to14 = mean(WIND[1:7]),
		SNOW_1to5 = mean(SNOW[26:30]), SNOW_1to15 = mean(SNOW[16:30]), SNOW_15to30 = mean(SNOW[1:15]))

	c(met, pre, other)
}

#Load the cached weather for each cell. Temperatures are converted to Kelvin to match the AgERA5 units Script 6 expects
cells <- power_cell(event_data$latitude, event_data$longitude)
event_data$cell_key <- sprintf("%.3f_%.3f", cells$cell_lat, cells$cell_lon)

features <- vector("list", NROW(event_data))
cell_keys <- unique(event_data$cell_key)
for (k in seq_along(cell_keys)) {
	f <- file.path(power_dir, "cells", paste0(cell_keys[k], ".csv"))
	if (!file.exists(f)) stop("No weather for cell ", cell_keys[k], " - run Script 5B first")
	raw <- read.csv(f)
	w <- list(dates = as.Date(raw$date), tmean = raw$T2M + 273.15, tmax = raw$T2M_MAX + 273.15, tmin = raw$T2M_MIN + 273.15,
		precip = raw$PRECTOTCORR, wind = raw$WS10M, snow = raw$SNODP)

	rows <- which(event_data$cell_key == cell_keys[k])
	for (r in rows) {
		d <- match(event_data$dates[r], w$dates)
		if (is.na(d) || d < 365) stop("Weather for cell ", cell_keys[k], " does not cover the 365 days before ", event_data$dates[r])
		features[[r]] <- record_features(w, d, Jday(event_data$dates[r]))
	}
	if (k %% 100 == 0 || k == length(cell_keys)) cat("Cells processed:", k, "of", length(cell_keys), "\n")
}

#Assemble the dataset: record fields, Julian day and its circular transform, then the features
Julian_day <- Jday(event_data$dates)
all_features <- data.frame(
	event_data[setdiff(names(event_data), "cell_key")],
	Julian_day = Julian_day,
	CosJday = cos((Julian_day*6.283185307)/366),
	SinJday = sin((Julian_day*6.283185307)/366),
	do.call(rbind, features))
all_features_round <- round_df(all_features, 3) #Round all numeric values to three decimal places
#Save as '.csv'
write.table(all_features_round, file=file_to_save, sep=",", row.names = FALSE)
cat("Wrote", NROW(all_features_round), "records x", length(features[[1]]), "weather features to", file_to_save, "\n")
