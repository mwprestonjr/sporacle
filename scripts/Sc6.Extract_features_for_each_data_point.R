#Script 6. Extract features (predictors) for each data point
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root
library(parallel)
library(raster)
library(terra)
terraOptions(tempdir=tempdir(), verbose=FALSE, memfrac=0.3, steps = 55) #Ensure sufficient diskspace plus memory for temporary files
library(gtools)
library(lubridate)

#Folder with daily ERA5 weather rasters (subfolders Tmean, Tmin, Tmax, Precip, Wind, Snow)
era5_dir <- Sys.getenv("ERA5_DIR", "data/era5")
if (!grepl("^([A-Za-z]:)?[/\\]", era5_dir)) era5_dir <- here(era5_dir) #relative paths are relative to the project root

#Set random seed
set.seed(0)

#Set geographic extent of interest to use for raster cropping - optional
#geo_extent <- as(extent(-180, 180, 0, 80), 'SpatialPolygons')
#crs(geo_extent) <- "+proj=longlat +datum=WGS84 +no_defs"


#Load  dataset of observations and temporal pseudo-absences to use for feature extraction
setwd(here("results"))
event_data <- read.table("C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled_prepared_for_features_extraction.csv", header=TRUE, sep = ",")

#Define name of file that stores results
file_to_save <- "Extracted_features_C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv"
##Set Parameters End-

#Detect and set number of cpu cores to use - define with caution!
Cores_available <- detectCores()
Cores_use <- max(1, Cores_available - 8) 

#Sort by date
cols.sort <- c('year' , 'month', 'day')
event_data$dates <- apply(event_data[,cols.sort], 1, paste, collapse = "-" )
event_data_ordered <- event_data[order(as.Date(event_data$dates, format="%Y-%m-%d")),]
#End sorting

#Add unique identifier of day of event.  In ERA5 we used day 2014-01-01 (first day of raster data collected) as id = 1 - Should be changed accordingly for GFS data (first day 2015-01-15)
event_data_ordered$day_id <- as.numeric((as.Date(event_data_ordered$dates, format="%Y-%m-%d") - as.Date("2014-01-01") + 1))

#Unique indices of days to calculate
ids_to_calc <- unique(event_data_ordered$day_id)

#General functions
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
#End of functions

##############################
#START OF FEATURE EXTRACTION##
##############################

#/------------------------------------
{#SPECIFIC FOR MEAN TEMPERATURE
#/-------------------------------------
##Location of daily rasters
loc_tmp_avg <- file.path(era5_dir, "Tmean")
#Set some starting parameters
		list_daily_rasters_Tp <- list.files(path=loc_tmp_avg, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_Tp <- mixedsort(list_daily_rasters_Tp, na.last=TRUE) #From gtools sort numericaly. File names should be given accordingly (e.g., Tmean_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
for (i in 1:NROW(ids_to_calc)){ #one iteration per unique id

	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		#Feature computation specific for MEAN TEMPERATURE
		#Full stack (i.e. n = 365) for time period		
		SpatR_MET <- rast(list_daily_rasters_Tp[(day_index-364):(day_index)])
		#SpatR_MET <- crop(SpatR_MET, geo_extent) #optional

		#Start feature calculation
		#Averages
		MET_1to2 <- app(SpatR_MET[[363:364]], cores= Cores_use, fun=mean)
		MET_1to5 <- app(SpatR_MET[[360:364]], cores= Cores_use, fun=mean)		
		MET_5to10 <- app(SpatR_MET[[355:359]], cores= Cores_use, fun=mean)			
		MET_11to15 <- app(SpatR_MET[[350:354]], cores= Cores_use, fun=mean)	
		MET_16to20 <- app(SpatR_MET[[345:349]], cores= Cores_use, fun=mean)	
		MET_21to30 <- app(SpatR_MET[[335:344]], cores= Cores_use, fun=mean)
		MET_31to40 <- app(SpatR_MET[[325:334]], cores= Cores_use, fun=mean)
		MET_41to50 <- app(SpatR_MET[[315:324]], cores= Cores_use, fun=mean)
		MET_51to60 <- app(SpatR_MET[[305:314]], cores= Cores_use, fun=mean)
		MET_m1 <- app(SpatR_MET[[336:365]], cores= Cores_use, fun=mean)
		MET_m2 <- app(SpatR_MET[[306:335]], cores= Cores_use, fun=mean)
		MET_m3 <- app(SpatR_MET[[276:305]], cores= Cores_use, fun=mean)
		MET_m4 <- app(SpatR_MET[[246:275]], cores= Cores_use, fun=mean)
		MET_m5 <- app(SpatR_MET[[216:245]], cores= Cores_use, fun=mean)
		MET_m6 <- app(SpatR_MET[[186:215]], cores= Cores_use, fun=mean)
		MET_tr4 <- app(SpatR_MET[[1:91]], cores= Cores_use, fun=mean)
		MET_tr3 <- app(SpatR_MET[[92:183]], cores= Cores_use, fun=mean)
		MET_sm2 <- app(SpatR_MET[[1:183]], cores= Cores_use, fun=mean)
		MET_year <- app(SpatR_MET[[1:365]], cores= Cores_use, fun=mean)
		
		#Cumulative sum of temperature above/below thresholds
		#Since Julian day 1
		SpatR_since_first_julian_day <- SpatR_MET[[abs(Julian_day-366): 365]] 
		SpatR_since_first_julian_dayCelsius <- SpatR_since_first_julian_day - 273.15
		
		#gdd0 julian
		SpatR_gdd0 <- SpatR_since_first_julian_dayCelsius
		SpatR_gdd0[SpatR_gdd0 <= 0] <- 0
		gdd0_j  <- if (dim(SpatR_gdd0)[3]==1) SpatR_gdd0 else app(SpatR_gdd0, cores= Cores_use, fun=sum)
		
		#gdd7 julian
		SpatR_gdd7 <- SpatR_since_first_julian_dayCelsius
		SpatR_gdd7[SpatR_gdd7 <= 7] <- 0
		gdd7_j  <- if (dim(SpatR_gdd7)[3]==1) SpatR_gdd7 else app(SpatR_gdd7, cores= Cores_use, fun=sum)
		
		#gdd15 julian
		SpatR_gdd15 <- SpatR_since_first_julian_dayCelsius
		SpatR_gdd15[SpatR_gdd15 <= 15] <- 0
		gdd15_j  <- if (dim(SpatR_gdd15)[3]==1) SpatR_gdd15 else app(SpatR_gdd15, cores= Cores_use, fun=sum)
		
		#cold5 julian
		SpatR_cum5 <- SpatR_since_first_julian_dayCelsius
		SpatR_cum5[SpatR_cum5 >= 5] <- 0
		SpatR_cum5 <- abs(SpatR_cum5)
		ccum5_j  <- if (dim(SpatR_cum5)[3]==1) SpatR_cum5 else app(SpatR_cum5, cores= Cores_use, fun=sum)
		
		#cold10 julian
		SpatR_cum10 <- SpatR_since_first_julian_dayCelsius
		SpatR_cum10[SpatR_cum10 >= 10] <- 0
		SpatR_cum10 <- abs(SpatR_cum10)
		ccum10_j  <- if (dim(SpatR_cum10)[3]==1) SpatR_cum10 else app(SpatR_cum10, cores= Cores_use, fun=sum)
			
		#past 90days 
		SpatR_90days <- SpatR_MET[[274:365]]
		Stack_90daysCelsius <- SpatR_90days - 273.15

		#past 60days 
		SpatR_60days <- SpatR_MET[[306:365]]
		Stack_60daysCelsius <- SpatR_60days - 273.15

		#past 30 days 
		SpatR_30days <- SpatR_MET[[336:365]]
		Stack_30daysCelsius <- SpatR_30days - 273.15

		#past 15 to 30 days 
		SpatR_15_30days <- SpatR_MET[[336:350]]
		Stack_15_30daysCelsius <- SpatR_15_30days - 273.15
		
		#past 15days 
		SpatR_15days <- SpatR_MET[[351:365]]
		Stack_15daysCelsius <- SpatR_15days - 273.15
		
		#past 7days 
		SpatR_7days <- SpatR_MET[[359:365]]
		Stack_7daysCelsius <- SpatR_7days - 273.15
	
		#gdd2_90days
		SpatR_gdd2_90 <- Stack_90daysCelsius
		SpatR_gdd2_90[SpatR_gdd2_90  <= 2] <- 0
		gdd2_90days <- app(SpatR_gdd2_90, cores= Cores_use, fun=sum)
		
		#gdd2_60days
		SpatR_gdd2_60 <- Stack_60daysCelsius
		SpatR_gdd2_60[SpatR_gdd2_60  <= 2] <- 0
		gdd2_60days <- app(SpatR_gdd2_60, cores= Cores_use, fun=sum)	
		
		#gdd2_30days
		SpatR_gdd2_30 <- Stack_30daysCelsius
		SpatR_gdd2_30[SpatR_gdd2_30 <= 2] <- 0
		gdd2_30days <- app(SpatR_gdd2_30, cores= Cores_use, fun=sum)
		
		#gdd2_15_30days
		SpatR_gdd2_1530 <- Stack_15_30daysCelsius
		SpatR_gdd2_1530[SpatR_gdd2_1530  <= 2] <- 0
		gdd2_1530days <- app(SpatR_gdd2_1530, cores= Cores_use, fun=sum)
		
		#gdd2_15days
		SpatR_gdd2_15 <- Stack_15daysCelsius
		SpatR_gdd2_15[SpatR_gdd2_15  <= 2] <- 0
		gdd2_15days <- app(SpatR_gdd2_15, cores= Cores_use, fun=sum)
		
		#gdd2_7days
		SpatR_gdd2_7 <- Stack_7daysCelsius
		SpatR_gdd2_7 [SpatR_gdd2_7  <= 2] <- 0
		gdd2_7days <- app(SpatR_gdd2_7, cores= Cores_use, fun=sum)
		
		#cold cum 5
		SpatR_ccum5_30 <- Stack_30daysCelsius
		SpatR_ccum5_30[SpatR_ccum5_30 > 5] <- 0
		SpatR_ccum5_30 <- abs(SpatR_ccum5_30)
		ccum5_30days <- app(SpatR_ccum5_30, cores= Cores_use, fun=sum)
			
	#stack of results
	Mtemp_features <- c(MET_1to2, MET_1to5, MET_5to10, MET_11to15, MET_16to20, MET_21to30, MET_31to40, MET_41to50, MET_51to60, MET_m1, MET_m2, MET_m3, MET_m4, MET_m5, MET_m6, MET_tr4, MET_tr3, MET_sm2, MET_year, gdd0_j, gdd7_j, gdd15_j, ccum5_j, ccum10_j, gdd2_90days, gdd2_60days, gdd2_30days, gdd2_1530days, gdd2_15days, gdd2_7days, ccum5_30days)
		
	#Give name to each result
	names(Mtemp_features) <- c('MET_1to2', 'MET_1to5', 'MET_5to10', 'MET_11to15', 'MET_16to20', 'MET_21to30', 'MET_31to40', 'MET_41to50', 'MET_51to60', 'MET_m1', 'MET_m2', 'MET_m3', 'MET_m4', 'MET_m5', 'MET_m6', 'MET_tr4', 'MET_tr3', 'MET_sm2', 'MET_year', 'gdd0_j', 'gdd7_j', 'gdd15_j', 'ccum5_j', 'ccum10_j', 'gdd2_90days', 'gdd2_60days', 'gdd2_30days', 'gdd2_1530days', 'gdd2_15days', 'gdd2_7days', 'ccum5_30days')
	
	#Extract and store features
	Mtemp_features_event <- extract(Mtemp_features, coords)
		
	#Circular transform of Julian day
	CosJday <- cos((Julian_day*6.283185307)/366)
	SinJday <- sin((Julian_day*6.283185307)/366)
	Mtemp_features_event  <- cbind(Julian_day, CosJday, SinJday, Mtemp_features_event)
		
	if (i==1) Mtemp_features_cum <-cbind(subset_coord_dates, Mtemp_features_event) else Mtemp_features_cum <-rbind(Mtemp_features_cum,cbind(subset_coord_dates, Mtemp_features_event ))
	
	#Remove results from memory
	rm(MET_1to2, MET_1to5, MET_5to10, MET_11to15, MET_16to20, MET_21to30, MET_31to40, MET_41to50, MET_51to60, MET_m1, MET_m2, MET_m3, MET_m4, MET_m5, MET_m6, MET_tr4, MET_tr3, MET_sm2, MET_year, gdd0_j, gdd7_j, gdd15_j, ccum5_j, ccum10_j, gdd2_90days, gdd2_60days, gdd2_30days, gdd2_1530days, gdd2_15days, gdd2_7days, ccum5_30days)
	
	tmpFiles(remove=TRUE)
		
	print("Temperature processing step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	
	gc() #clean memory
			} #end of for loop
			
}
##End of SPECIFICS FOR MEAN TEMPERATURE



#/------------------------------------
{#SPECIFICS FOR PRECIPITATION
#/-------------------------------------
##Location of daily rasters
loc_precip <- file.path(era5_dir, "Precip")
#Set some starting parameters
		list_daily_rasters_Pre <- list.files(path=loc_precip, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_Pre <- mixedsort(list_daily_rasters_Pre, na.last=TRUE) #From gtools sort numericaly. File names should be given accordingly (e.g., Pre_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
for (i in 1:NROW(ids_to_calc)){ #one iteration per unique id

	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #Subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		
		#Feature computation specific for Precipitation
		#Full stack (i.e. n = 365) for time period		
		SpatR_PRE <- rast(list_daily_rasters_Pre[(day_index-364):(day_index)])
		#SpatR_PRE <- crop(SpatR_PRE, geo_extent) #-optional

		#Precipitation sums
		PRE_1to2 <- app(SpatR_PRE[[363:364]], cores= Cores_use, fun=sum)	
		PRE_1to4 <- app(SpatR_PRE[[361:364]], cores= Cores_use, fun=sum)		
		PRE_5to8 <- app(SpatR_PRE[[357:360]], cores= Cores_use, fun=sum)			
		PRE_9to12 <- app(SpatR_PRE[[353:356]], cores= Cores_use, fun=sum)
		PRE_13to16 <- app(SpatR_PRE[[349:352]], cores= Cores_use, fun=sum)
		PRE_1to8 <- app(SpatR_PRE[[357:364]], cores= Cores_use, fun=sum)
		PRE_9to16 <- app(SpatR_PRE[[349:356]], cores= Cores_use, fun=sum)
		PRE_17to24 <- app(SpatR_PRE[[341:348]], cores= Cores_use, fun=sum)
		PRE_25to32 <- app(SpatR_PRE[[333:340]], cores= Cores_use, fun=sum)
		PRE_33to47 <- app(SpatR_PRE[[318:332]], cores= Cores_use, fun=sum)
		PRE_48to62 <- app(SpatR_PRE[[303:317]], cores= Cores_use, fun=sum)
		PRE_m1 <- app(SpatR_PRE[[336:365]], cores= Cores_use, fun=sum)
		PRE_m2 <- app(SpatR_PRE[[306:335]], cores= Cores_use, fun=sum)
		PRE_m3 <- app(SpatR_PRE[[276:305]], cores= Cores_use, fun=sum)
		PRE_m4 <- app(SpatR_PRE[[246:275]], cores= Cores_use, fun=sum)
		PRE_m5 <- app(SpatR_PRE[[216:245]], cores= Cores_use, fun=sum)
		PRE_m6 <- app(SpatR_PRE[[186:215]], cores= Cores_use, fun=sum)
		PRE_m7 <- app(SpatR_PRE[[156:185]], cores= Cores_use, fun=sum)
		PRE_tr4 <- app(SpatR_PRE[[1:91]], cores= Cores_use, fun=sum)
		PRE_tr3 <- app(SpatR_PRE[[92:183]], cores= Cores_use, fun=sum)
		PRE_sm2 <- app(SpatR_PRE[[1:183]], cores= Cores_use, fun=sum)
		PRE_year <- app(SpatR_PRE[[1:365]], cores= Cores_use, fun=sum)
		
	#Stack of results
	Mpre_features <- c(PRE_1to2,PRE_1to4,PRE_5to8, PRE_9to12, PRE_13to16, PRE_1to8, PRE_9to16, PRE_17to24, PRE_25to32, PRE_33to47, PRE_48to62, PRE_m1, PRE_m2,PRE_m3,  PRE_m4, PRE_m5, PRE_m6, PRE_m7, PRE_tr4, PRE_tr3, PRE_sm2, PRE_year)
		
	#Give name to each result
	names(Mpre_features) <- c('PRE_1to2','PRE_1to4','PRE_5to8', 'PRE_9to12', 'PRE_13to16', 'PRE_1to8', 'PRE_9to16', 'PRE_17to24', 'PRE_25to32', 'PRE_33to47', 'PRE_48to62', 'PRE_m1', 'PRE_m2','PRE_m3',  'PRE_m4', 'PRE_m5', 'PRE_m6', 'PRE_m7', 'PRE_tr4', 'PRE_tr3', 'PRE_sm2', 'PRE_year')
	
	#Extract and store features
	Mpre_features_event <- extract(Mpre_features, coords)
		
	if (i==1) Mpre_features_cum <-cbind(subset_coord_dates, Mpre_features_event ) else Mpre_features_cum <-rbind(Mpre_features_cum, cbind(subset_coord_dates, Mpre_features_event))
	
	#remove results from memory
	rm(SpatR_PRE, PRE_1to2,PRE_1to4,PRE_5to8, PRE_9to12, PRE_13to16, PRE_1to8, PRE_9to16, PRE_17to24, PRE_25to32, PRE_33to47, PRE_48to62, PRE_m1, PRE_m2,PRE_m3,  PRE_m4, PRE_m5, PRE_m6, PRE_m7, PRE_tr4, PRE_tr3, PRE_sm2, PRE_year)
	
	tmpFiles(remove=TRUE)
	
	print("Precipitation processing step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	
	gc() 
			} #end of loop
			
}


#/------------------------------------
{#SPECIFIC FOR MINIMUM TEMPERATURE
#/-------------------------------------
##Location of daily rasters
loc_mit <- file.path(era5_dir, "Tmin")
#Set some starting parameters
		list_daily_rasters_Mit <- list.files(path=loc_mit, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_Mit <- mixedsort(list_daily_rasters_Mit, na.last=TRUE) #From gtools sort numericaly. File names should be given accordingly (e.g., Tmin_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
for (i in 1:NROW(ids_to_calc)){ #One iteration per unique id

	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #Subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		#Feature computation specific for minimum temperature
		# 30 previous days stack 	
		SpatR_MIT<- rast(list_daily_rasters_Mit[(day_index-30):(day_index)])
		#SpatR_MIT <- crop(SpatR_MIT, geo_extent) #-optional

		#Start feature calculation MIT
		#Means
		MIT_1to7 <- app(SpatR_MIT[[24:30]], cores= Cores_use, fun=mean)	
		MIT_8to14 <- app(SpatR_MIT[[17:23]], cores= Cores_use, fun=mean)		
		MIT_15to21 <- app(SpatR_MIT[[10:16]], cores= Cores_use, fun=mean)	

	#stack of results
	Mit_features <- c(MIT_1to7, MIT_8to14, MIT_15to21)
		
	#Give name to each result
	names(Mit_features) <- c('MIT_1to7','MIT_8to14', 'MIT_15to21')

	#Extract and store features
	Mit_features_event <- extract(Mit_features, coords)
		
	if (i==1) Mit_features_cum <-cbind(subset_coord_dates, Mit_features_event) else Mit_features_cum <-rbind(Mit_features_cum, cbind(subset_coord_dates, Mit_features_event))
	
	#Remove results from memory
	rm(MIT_1to7, MIT_8to14, MIT_15to21)
	
	tmpFiles(remove=TRUE)
	
	print("Minimum temperature step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	
	gc() 
	
	} #end of loop
			
}


#/------------------------------------
{#SPECIFIC FOR MAXIMUM TEMPERATURE
#/-------------------------------------
##Location of daily rasters
loc_mat <- file.path(era5_dir, "Tmax")
#Set some starting parameters
		list_daily_rasters_Mat <- list.files(path=loc_mat, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_Mat <- mixedsort(list_daily_rasters_Mat, na.last=TRUE) #from gtools sort numericaly. File names should be given accordingly (e.g., Tmax_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
	for (i in 1:NROW(ids_to_calc)){ #One iteration per unique id
	
	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #Subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		#Feature computation specific for maximum temperature
		#Full stack (i.e. n = 365) for time period		
		SpatR_MAT<- rast(list_daily_rasters_Mat[(day_index-30):(day_index)])
		#SpatR_MAT <- crop(SpatR_MAT, geo_extent)#-optional

		#Start feature calculation MAT
		#Means
		MAT_1to7 <- app(SpatR_MAT[[24:30]], cores= Cores_use, fun=mean)
		MAT_8to14 <- app(SpatR_MAT[[17:23]], cores= Cores_use, fun=mean)		
		MAT_15to21 <- app(SpatR_MAT[[10:16]], cores= Cores_use, fun=mean)			
		
		#stack of results
		Mat_features <- c(MAT_1to7, MAT_8to14, MAT_15to21)
		
		#Give name to each result
		names(Mat_features) <- c('MAT_1to7', 'MAT_8to14', 'MAT_15to21')
	
		#Extract and store features
		Mat_features_event <- extract(Mat_features, coords)
		
		if (i==1) Mat_features_cum <-cbind(subset_coord_dates, Mat_features_event) else Mat_features_cum <-rbind(Mat_features_cum, cbind(subset_coord_dates, Mat_features_event))
	
	#remove results from memory
	rm(MAT_1to7, MAT_8to14, MAT_15to21)

	tmpFiles(remove=TRUE)
	
	print("Maximum temperature step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	
	gc() 
	} #end of loop
			
}



#/-------------------
{#SPECIFIC FOR WIND
#/-------------------
##Location of daily rasters
loc_wind <- file.path(era5_dir, "Wind")
#Set some starting parameters
		list_daily_rasters_wind <- list.files(path=loc_wind, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_wind <- mixedsort(list_daily_rasters_wind, na.last=TRUE) #From gtools sort numericaly.File names should be given accordingly (e.g., Wind_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
for (i in 1:NROW(ids_to_calc)){ #One iteration per unique id
	
	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #Subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		#Feature computation specific for wind
		#Full stack (i.e. n = 365) for time period		
		SpatR_WIND	<- rast(list_daily_rasters_wind[(day_index-15):(day_index)])
		#SpatR_WIND <- crop(SpatR_WIND, geo_extent)#-optional

		#Start feature calculation WIND
		#Means
		WIND_1to3 <- app(SpatR_WIND[[12:14]], cores= Cores_use, fun=mean)	
		WIND_1to7 <- app(SpatR_WIND[[8:14]], cores= Cores_use, fun=mean)
		WIND_8to14 <- app(SpatR_WIND[[1:7]], cores= Cores_use, fun=mean)

		#Stack of results
		Wind_features <- c(WIND_1to3, WIND_1to7, WIND_8to14)
				
		#Give name to each result
		names(Wind_features) <- c('WIND_1to3', 'WIND_1to7', 'WIND_8to14')

		#Extract and store features
		Wind_features_event <- extract(Wind_features, coords)
		
		if (i==1) Wind_features_cum <-cbind(subset_coord_dates, Wind_features_event) else Wind_features_cum <-rbind(Wind_features_cum, cbind(subset_coord_dates, Wind_features_event))
	
	#Remove results from memory
	rm(WIND_1to3, WIND_1to7, WIND_8to14)
	
	tmpFiles(remove=TRUE)
	
	print("Wind step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	gc() 
	} #end of loop
			
}


#/-------------------
{#SPECIFIC FOR SNOWC
#/-------------------
##Location of daily rasters
loc_snow <- file.path(era5_dir, "Snow")
#Set some starting parameters
		list_daily_rasters_snow <- list.files(path=loc_snow, pattern =".tif$", full.names=TRUE)
		list_daily_rasters_snow <- mixedsort(list_daily_rasters_snow, na.last=TRUE) #From gtools sort numericaly. File names should be given accordingly (e.g., Snow_yyyymmdd)
		
##################################
#ITERATE TROUGH DAYS WITH RECORDS#
##################################
	for (i in 1:NROW(ids_to_calc)){ #One iteration per unique id
	
	#(re)starting parameters for iteration
		subset_coord_dates <- subset(event_data_ordered, day_id == ids_to_calc[i]) #subset all records for corresponding day only
		day_index <- ids_to_calc[i]
		Julian_day <- Jday(as.Date(subset_coord_dates$dates[1]))
		coords <- vect(cbind(as.numeric(as.character(subset_coord_dates$longitude)),as.numeric(as.character(subset_coord_dates$latitude))))

		#Feature computation specific for snow
		#Full stack (i.e. n = 365) for time period		
		SpatR_SNOW	<- rast(list_daily_rasters_snow[(day_index-30):(day_index)])
		#SpatR_SNOW <- crop(SpatR_SNOW, geo_extent)#-optional

		#Start feature calculation SNOW
		#Means
		SNOW_1to5 <- app(SpatR_SNOW[[26:30]], cores= Cores_use, fun=mean)
		SNOW_1to15 <- app(SpatR_SNOW[[16:30]], cores= Cores_use, fun=mean)
		SNOW_15to30 <- app(SpatR_SNOW[[1:15]], cores= Cores_use, fun=mean)
	
		#stack of results
		Snow_features <- c(SNOW_1to5, SNOW_1to15, SNOW_15to30)
				
		#Give name to each result
		names(Snow_features) <- c('SNOW_1to5', 'SNOW_1to15', 'SNOW_15to30')

		#Extract and store features
		Snow_features_event <- extract(Snow_features, coords)
		
		if (i==1) Snow_features_cum <-cbind(subset_coord_dates, Snow_features_event) else Snow_features_cum <-rbind(Snow_features_cum, cbind(subset_coord_dates, Snow_features_event))
	
	#Remove results from memory
	rm(SNOW_1to5, SNOW_1to15, SNOW_15to30)
	
	tmpFiles(remove=TRUE)
	
	print("Snow step:")
	print(i)
	print("Of total:")
	print(NROW(ids_to_calc))
	gc() 
			} #end of loop
			
}

#Assemble dataset having all extracted features
all_features <- cbind(Mtemp_features_cum, Mpre_features_cum, Mit_features_cum, Mat_features_cum, Wind_features_cum, Snow_features_cum) 
#Merge all tables storing extracted features
all_features_round <- round_df(all_features, 3) #Round all numeric values to three decimal places
#Save as '.csv'
write.table(all_features_round, file=file_to_save, sep=",", row.names = FALSE)
