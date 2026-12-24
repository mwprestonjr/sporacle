#Script 4. Remove temporal bias by inverse sampling of observation effort from benchmark taxa
#Load libraries
library(here) #Paths are relative to the project root
library(raster) 
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(lubridate)

#Folder with daily ERA5 weather rasters (subfolders Tmean, Tmin, Tmax, Precip, Wind, Snow)
era5_dir <- Sys.getenv("ERA5_DIR", "data/era5")
if (!grepl("^([A-Za-z]:)?[/\\]", era5_dir)) era5_dir <- here(era5_dir) #relative paths are relative to the project root

#Set random seed
set.seed(0) 

#Load observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
setwd(here("results"))
event_data <- read.table("C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv", header=TRUE, sep = ",")

#Add weekday and monthname
event_data$date <- make_date(year = event_data$year, month = event_data$month, day = event_data$day)
event_data$weekday <- weekdays(event_data$date)
event_data$monthname <- month(event_data$date, label = TRUE)

#Extract weather data
event_data <- event_data[order(as.Date(event_data$date, format="%Y/%m/%d")),]
list_of_dates_to_extract <- unique(event_data$date)

for (i in 1:NROW(list_of_dates_to_extract)) {
	Subset_of_date <-  subset(event_data, date == list_of_dates_to_extract[i])
				date_as_string <- gsub("-", "_", list_of_dates_to_extract[i])
			
	#Load corresponding weather rasters (note sufix of file name matches date of record)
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
	coordinates(Subset_of_date)= ~ longitude+latitude
				
	#Extract values at points
	rasValue=extract(rasStack, Subset_of_date)
	colnames(rasValue) <- c("tmean", "precip", "wind")
			
	#Store in table
	if (i==1) store_results_weather <- rasValue else store_results_weather <- rbind(store_results_weather, rasValue)
			
	#Counter
	print(i)
	print(NROW(list_of_dates_to_extract))
  
}

#Bind extracted weather data to records table
event_data_added_predictors <- cbind(event_data, store_results_weather)

#Exclude cases with missing data 
event_data_added_predictors <- event_data_added_predictors[complete.cases(event_data_added_predictors), ]

#Calculate estimates of observation effort
#Predict from GLM
probabilities <- predict(Bench_log, event_data_added_predictors, type = "response")

#Add (inverse of) probabilities to main data set
event_data_added_predictors$probs <- 1-probabilities

#Resample by inverse probability
list_of_gridIDS <- unique(event_data_added_predictors$CELLID)

for (i in 1:NROW(list_of_gridIDS)) {
	#Select records according to values of inverse probability
	Subset_of_IDRecords <-  subset(event_data_added_predictors, CELLID == list_of_gridIDS[i])
	number_of_records <- NROW(Subset_of_IDRecords)
	data_samp <- Subset_of_IDRecords[sample(nrow(Subset_of_IDRecords), number_of_records, replace = TRUE, prob = Subset_of_IDRecords$probs), ]  

	#Store in table
	if (i==1) selected_data <- data_samp else selected_data <- rbind(selected_data, data_samp)		
}

#Save data after removal of temporal recording effort removal
setwd(here("results"))
write.table(selected_data, file="C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled_and_temporal_bias_corrected.csv", sep=",", row.names = FALSE)
