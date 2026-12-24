#Script 3. Uncover temporal patterns of observation effort based on benchmark taxa
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(here("figures", "Sc3.pdf")) }

library(raster) 
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(sp)
library(lubridate)

#Folder with daily ERA5 weather rasters (subfolders Tmean, Tmin, Tmax, Precip, Wind, Snow)
era5_dir <- Sys.getenv("ERA5_DIR", "data/era5")
if (!grepl("^([A-Za-z]:)?[/\\]", era5_dir)) era5_dir <- here(era5_dir) #relative paths are relative to the project root

#Set random seed
set.seed(0) 

#Load bechmarck observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
setwd(here("data"))
benchmark_data <- read.table("0_Pinus_cleaned.csv", header=TRUE, sep = ",")

#Load reference 250x250km grid
reference_shape <- shapefile(here("data", "reference_250km_grid/Grid_250km.shp"))

#Plot for visual checking - optional
plot(reference_shape)
map("world", add=TRUE)
points(benchmark_data$longitude, benchmark_data$latitude, pch =19, col ='blue')

#Drop benchmark taxa records from Southern Hemisphere - to match spatial distribution of event data.
benchmark_data <- subset(benchmark_data, latitude > 0)

#Create spatial points from benchmark observation data
#Remove records having the same coordinates, spp name, and date. This is done after rounding to 0.001deg resolution (~100m). 
benchmark_data$latitude <- round(benchmark_data$latitude, 3)
benchmark_data$longitude <- round(benchmark_data$longitude, 3)
benchmark_data$ID <- NULL
benchmark_data$Species <- NULL
benchmark_data_no_duplicates <- benchmark_data[!duplicated(benchmark_data), ]

#Convert to spatial points and identify ID of overlaping cell
xy_benchmark <- data.frame(benchmark_data_no_duplicates$longitude, benchmark_data_no_duplicates$latitude)
	data_num_xy_benchmark <- as.data.frame(apply(xy_benchmark, 2, as.numeric))
	events_bench_sp <- SpatialPoints(data_num_xy_benchmark)
	crs(events_bench_sp) <- crs(reference_shape)
		
#Extract benchmark event ID's of cells to points
Spatial_intersect_benchmark <- over(events_bench_sp, reference_shape) #from package sp
benchmark_data_no_duplicates$CELLID <- Spatial_intersect_benchmark$CELLID

#Identify and downsample outlier regions to reduce bias in GLM 
benchmark_data_no_duplicates$count <- 1
bench_sums_per_cell <- aggregate(benchmark_data_no_duplicates$count, by=list(benchmark_data_no_duplicates$CELLID), FUN=sum)

#Measure quartiles, interquartile range and number of records for upper outliers
quartiles <- quantile(bench_sums_per_cell$x, probs=c(.25, .75))
IQR <- IQR(bench_sums_per_cell$x)
Upper <- round(quartiles[2] + 1.5*IQR)

#Isolate IDs with records higher than threshold
Ids_for_sampling <- subset(bench_sums_per_cell, x > Upper, select=c(Group.1, x))

#Sample number of records equal to threshold for outlier regions
	for (i in 1:NROW(Ids_for_sampling)) {
	Subset_of_ID <-  subset(benchmark_data_no_duplicates, CELLID == Ids_for_sampling[i, 1])
	sub_sample <- Subset_of_ID[sample(1:nrow(Subset_of_ID), Upper), ] 
	if (i==1) store_results <- sub_sample else store_results  <- rbind(store_results, sub_sample)
}

#Visually check if sums are equal to outlier threshold (optional)
resampled_sums <- aggregate(store_results$count, by=list(store_results$CELLID), FUN=sum)

#Exclude from main data records in 'oversampled' grid cells
event_data_base <- benchmark_data_no_duplicates[ ! benchmark_data_no_duplicates$CELLID %in% Ids_for_sampling$Group.1, ]

#Append subsampled records 
benchmark_no_duplicates_unbiased <- rbind(event_data_base, store_results)

#Save duplicates free and spatially unbiased data for calibration of logistic regression (optional)
write.table(benchmark_no_duplicates_unbiased, file="Benchmark_taxa_no_duplicates_and_spatial_bias_corrected.csv", sep=",", row.names = FALSE)

#Prepare data to use in GLM and create 'contrast' records composed of same geographical points but random dates
#Make date field
benchmark_no_duplicates_unbiased$date <- make_date(year = benchmark_no_duplicates_unbiased$year, month = benchmark_no_duplicates_unbiased$month, day = benchmark_no_duplicates_unbiased$day)
#Add 'dependent' variable
benchmark_no_duplicates_unbiased$Dependent <- 1

#Create duplicate data having randomly assigned dates within the same temporal period
Double_set <- benchmark_no_duplicates_unbiased
Double_set$date <- sample(seq(as.Date('2015/01/01'), as.Date('2021/12/31'), by="day"),  NROW(benchmark_no_duplicates_unbiased), replace = TRUE)
#Add 'dependent' variable
Double_set$Dependent <- 0

#Bind the two dataset
Calibration_data <- rbind(benchmark_no_duplicates_unbiased, Double_set)

#Start adding predictors to data
#Extract weekday
Calibration_data$weekday <- weekdays(Calibration_data$date)
Calibration_data$monthname <- month(Calibration_data$date, label = TRUE)

#Sum records per weekday and month for visual inspection (optional)
sums_per_weekday <- aggregate(Calibration_data$count, by=list(Calibration_data$weekday, Calibration_data$Dependent), FUN=sum)
sums_per_month <- aggregate(Calibration_data$count, by=list(Calibration_data$monthname, Calibration_data$Dependent), FUN=sum)

#Extract weather data for each day
#Order the data according to date
Calibration_data <- Calibration_data[order(as.Date(Calibration_data$date, format="%Y/%m/%d")),]

list_of_dates_to_extract <- unique(Calibration_data$date)

#Extract weather data 
for (i in 1:NROW(list_of_dates_to_extract)) {
	Subset_of_date <-  subset(Calibration_data, date == list_of_dates_to_extract[i])
	date_as_string <- gsub("-", "_", list_of_dates_to_extract[i])
			
	#Load corresponding weather rasters (note: sufix of file name matches date of record)
	#Temperature
	setwd(file.path(era5_dir, "Tmean"))
	raster_temp <- raster(paste0("ERA5AG_tmean_", date_as_string,".tif"))
			
	#Precipitation
	setwd(file.path(era5_dir, "Precip"))
	raster_precip <- raster(paste0("ERA5AG_Precip_", date_as_string,".tif"))

	#Wind
	setwd(file.path(era5_dir, "Wind"))
	raster_wind <- raster(paste0("ERA5AG_wind_", date_as_string,".tif"))
			
	#Stack the three
	rasStack <-stack(raster_temp, raster_precip, raster_wind)
	coordinates(Subset_of_date)= ~ longitude+ latitude
				
	#Extract values at points
	rasValue=extract(rasStack, Subset_of_date)
	colnames(rasValue) <- c("tmean", "precip", "wind")
			
	#store in table
	if (i==1) store_results_weather <- rasValue else store_results_weather <- rbind(store_results_weather, rasValue)
			
	#counter
	print(i)
	print(NROW(list_of_dates_to_extract))
}

#Bind extracted weather data to records table
Calibration_data_weather <- cbind(Calibration_data, store_results_weather)

#Export to csv (for later reuse, if necessary)
setwd(here("data"))
write.table(Calibration_data_weather, file="Benchmark_taxa_with_predictors_of_observation_effort.csv", sep=",", row.names = FALSE)


######################
## Run binomial GLM ##
######################
#Load data from disk (if necessary)
setwd(here("data"))
Benchmark_preds <- read.csv("Benchmark_taxa_with_predictors_of_observation_effort.csv")

#Calibrate the GLM
Bench_log <- glm(Dependent ~ weekday+monthname+tmean+precip+wind, data = Benchmark_preds, family = "binomial")

#Get results
summary(Bench_log)
