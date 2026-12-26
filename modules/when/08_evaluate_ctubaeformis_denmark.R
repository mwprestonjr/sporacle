#when/08_evaluate_ctubaeformis_denmark.R: C. tubaeformis model evaluation in Denmark
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(here("figures", "C_tubaeformis_when_evaluation_denmark.pdf")) }

library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(raster)
library(caret)
library(dismo)
library(lubridate)

#Aim: isolate observations in region of validation and extract continuous features in locations of observations, for full-year prediction. Here is used C. tubaeformis data in Denmark.

#Load initial observation data (withouth spatial or temporal corrections) to identify regions of occurrence
setwd(here("data"))
Ctubaeformis_events  <- read.table("0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv", header=TRUE, sep = ",")


#Plot records over map for visual checking 
Denmark_map <- getData("GADM",country="Denmark",level=0)
plot(Denmark_map)
points(Ctubaeformis_events$longitude, Ctubaeformis_events$latitude, pch =19, col ='red')

#Create spatial points from event observation data
xy <- data.frame(Ctubaeformis_events$longitude, Ctubaeformis_events $latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Denmark_map)
		
#Add country name to points
Spatial_intersect <- over(events_sp, Denmark_map) #from package sp
sum(Spatial_intersect$NAME_0=="Denmark", na.rm=T)
Ctubaeformis_events$denmark <- Spatial_intersect$NAME_0
		
#Subset Denmark only data
denmark_event_data <- subset(Ctubaeformis_events, denmark == "Denmark")

#View global
map("world")
points(denmark_event_data$longitude, denmark_event_data$latitude, pch =19, col ='red')

#View country
plot(Denmark_map)
points(denmark_event_data$longitude, denmark_event_data$latitude, pch =19, col ='red')

#Identify matching raster cels to use for extraction of continuous features
#Load raster to use as spatial reference
reference_raster <- raster(here("data", "Example_reference_raster_025deg_resolution.tif")) 

#Create raster files having longitude and latitude values of grid cells in reference raster 
lon <- init(reference_raster, 'x')
lat <- init(reference_raster, 'y')
#plot
plot(lon)
plot(lat)
	
#Create spatial points from event observation data
xy <- data.frame(denmark_event_data$longitude, denmark_event_data$latitude)
events_denmark <- SpatialPoints(xy)
crs(events_denmark) <- crs(Denmark_map)
		
#For each point extract longitude and latitude as found in reference raster
denmark_event_data$cellLong <- extract(lon, events_denmark, method='simple')
denmark_event_data$cellLat <- extract(lat, events_denmark, method='simple')

#Count observation records per year in focus region data
denmark_event_data$count <- 1
aggregate(denmark_event_data$count, by=list(Category=denmark_event_data$year), FUN=sum)

#Consider only data from 2017 to 2021 (previous years n<10)
Subset_fields_and_years <- subset(denmark_event_data, year>=2017, select = c("cellLong", "cellLat", "year"))
Subset_fields_and_years <- Subset_fields_and_years[!duplicated(Subset_fields_and_years), ] #no duplicates
	
#Create continuous sequence of dates for each year and cell for feature extraction
for (i in 1:NROW(Subset_fields_and_years)){
	#One iteration per unique id
	event_record <-  Subset_fields_and_years[i,]
	start_date <- paste0(event_record$year,'/01/01')
	end_date <- paste0(event_record$year,'/12/31')
	all_days_in_year <- seq(as.Date(start_date), as.Date(end_date), by="day")
	all_days_in_year <- data.frame(all_days_in_year)
	all_days_in_year$latitude <- event_record$cellLat
	all_days_in_year$longitude <- event_record$cellLong		
	if (i==1) store_days <- all_days_in_year else store_days <- rbind(store_days, all_days_in_year)
}

#Add additional fields to data
store_days$day <- day(store_days$all_days_in_year) 
store_days$month <- month(store_days$all_days_in_year) 
store_days$year <- year(store_days$all_days_in_year)
#Remove field
store_days$all_days_in_year <- NULL
#Add identifier to rows
store_days$Species <- "Ctubaeformis_Denmark_for_continuous_extraction"

#Save data set and use it in the feature extraction script.
setwd(here("results"))
write.table(store_days, file="Ctubaeformis__for_continuous_feature_extraction_Denmark_2017_2021.csv", sep=",", row.names = FALSE)


#########################################################################
#After feature extraction, fit models using all data except from Denmark#
#########################################################################

rm(list = ls())
#Load libraries
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(raster)
library(caret)
library(phenesse)
library(dismo)
library(lubridate)
library(randomForest)

#Load dataset with extracted features
setwd(here("results"))
Ctubaeformis_spatiotemporal_corrected  <- read.table("...csv", header=TRUE, sep = ",")

#Get map of Denmark
Denmark_map <- getData("GADM",country="Denmark",level=0)

#Create spatial points from event observation data
xy <- data.frame(Ctubaeformis_spatiotemporal_corrected$longitude, Ctubaeformis_spatiotemporal_corrected$latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Denmark_map)
	
#Extract ID's of cells to points
Spatial_intersect <- over(events_sp, Denmark_map) #from package sp
sum(Spatial_intersect$NAME_0=="Denmark", na.rm=T)
Ctubaeformis_spatiotemporal_corrected$denmark <- Spatial_intersect$NAME_0

#Subset of all except Denmark
not_denmark_feature_data <- Ctubaeformis_spatiotemporal_corrected[is.na(Ctubaeformis_spatiotemporal_corrected$denmark),]
map("world")
points(not_denmark_feature_data$longitude, not_denmark_feature_data$latitude, pch =19, col ='red')

#Check nb of records
NROW(not_denmark_feature_data)
not_denmark_feature_data$denmark <- NULL #remove NAs
sum(!complete.cases(not_denmark_feature_data)) #number of rows with NAs

#Remove all rows with NAs - if any
event_and_predictors_data_not_denmark <- not_denmark_feature_data[complete.cases(not_denmark_feature_data), ]

#Identify and remove highly correlated predictors
#Define names of predictors to use
predictors_to_use <- c('longitude', 'latitude', 'MET_1to2', 'MET_1to5', 'MET_5to10', 'MET_11to15', 'MET_16to20', 'MET_21to30', 'MET_31to40', 'MET_41to50', 'MET_51to60', 'MET_m1', 'MET_m2', 'MET_m3', 'MET_m4', 'MET_m5', 'MET_m6', 'MET_tr4', 'MET_tr3', 'MET_sm2', 'MET_year', 'gdd0_j', 'gdd7_j', 'gdd15_j', 'ccum5_j', 'ccum10_j', 'gdd2_90days', 'gdd2_60days', 'gdd2_30days', 'gdd2_1530days', 'gdd2_15days', 'gdd2_7days', 'ccum5_30days', 'PRE_1to2','PRE_1to4','PRE_5to8', 'PRE_9to12', 'PRE_13to16', 'PRE_1to8', 'PRE_9to16', 'PRE_17to24', 'PRE_25to32', 'PRE_33to47', 'PRE_48to62', 'PRE_m1', 'PRE_m2','PRE_m3',  'PRE_m4', 'PRE_m5', 'PRE_m6', 'PRE_m7', 'PRE_tr4', 'PRE_tr3', 'PRE_sm2', 'PRE_year', 'MIT_1to7','MIT_8to14', 'MIT_15to21', 'MAT_1to7', 'MAT_8to14', 'MAT_15to21', 'WIND_1to3', 'WIND_1to7', 'WIND_8to14', 'SNOW_1to5', 'SNOW_1to15', 'SNOW_15to30')
	
#Subset accordingly
predictors_not_denmark <- subset(event_and_predictors_data_not_denmark, select = predictors_to_use)
	
#Calculate pairwise correlations and remove highly correlated predictors
correlations <- cor(predictors_not_denmark)
highCorr <- findCorrelation(correlations, cutoff = 0.8, exact = TRUE)
predictors_not_denmark[,highCorr] <- list(NULL)

#Bind dependent variable and predictors
dependent <- event_and_predictors_data_not_denmark$dependent
dependent_and_predictors_not_denmark <- cbind(dependent, predictors_not_denmark)

#Prepare data for BRT model
#Calculate the case weights (down-weighted or equal weights)
prNum <- NROW(subset(dependent_and_predictors_not_denmark, dependent == "1")) # number of presences
bgNum <- NROW(subset(dependent_and_predictors_not_denmark, dependent == "0")) # number of backgrounds
wt <- ifelse(dependent_and_predictors_not_denmark$dependent == 1, 1, prNum / bgNum)

#BRT calibration
GBM.model <- gbm.step(data=dependent_and_predictors_not_denmark, gbm.x=2:NCOL(dependent_and_predictors_not_denmark), gbm.y = 1, tree.complexity = 3, learning.rate = 0.005, n.folds = 4, bag.fraction = 66, family = "bernoulli", site.weights = wt, max.trees = 7500, plot.main = TRUE)
	
#Prepare data for RF model
#Convert dependent to factor to obtain probabilities
dependent_and_predictors_not_denmark$dependent <- as.factor(dependent_and_predictors_not_denmark$dependent)
 
#Number of event observation records
EventNum <- (NROW(subset(dependent_and_predictors_not_denmark, dependent == "1")))
samplesize <- c("0" = EventNum, "1" = EventNum)
     
#RF calibration
mod_rf <- randomForest(dependent ~ ., data = dependent_and_predictors_not_denmark, ntree = 2000, sampsize = samplesize, replace = TRUE)
 
#Load data for continuous prediction
Ctubaeformis_continuous_features_denmark  <- read.table("...csv", header=TRUE, sep = ",")
		
#Test for the presence of NAs
sum(!complete.cases(Ctubaeformis_continuous_features_denmark))
	
#Remove rows with NA's
Ctubaeformis_continuous_features_denmark <- na.omit(Ctubaeformis_continuous_features_denmark)
		
#Calculate individual and ensemble predictions
predict_GBM <- predict(GBM.model, Ctubaeformis_continuous_features_denmark , n.trees=GBM.model$n.trees, type="response")
predict_RF <- predict(mod_rf, Ctubaeformis_continuous_features_denmark , type="prob")
	
#Continuous predictions
Ctubaeformis_continuous_features_denmark$rforest <- predict_RF[,2]
Ctubaeformis_continuous_features_denmark$brt <- predict_GBM
Ctubaeformis_continuous_features_denmark$ensemble <- (predict_RF[,2]+predict_GBM)/2
		
#Year to evaluate 
year_evaluate = 2017 #one of 2017, 2018, 2019, 2020 or 2021 (change accordingly)
				
#Calculate average daily prediction across locations represented in selected year  
Ctubaeformis_continuous_features_denmark_subset_year <- subset(Ctubaeformis_continuous_features_denmark, year == year_evaluate, select = c("latitude",  "longitude", "Julian_day", "day", "month", "year", "rforest", "brt", "ensemble"))
	
#Calculate daily means of prediction values
group_mean_rforest <- aggregate(rforest ~ Julian_day, data = Ctubaeformis_continuous_features_denmark_subset_year, mean) 
group_mean_brt <- aggregate(brt ~ Julian_day, data = Ctubaeformis_continuous_features_denmark_subset_year, mean) 
group_mean_ensemble <- aggregate(ensemble ~ Julian_day, data = Ctubaeformis_continuous_features_denmark_subset_year, mean) 
		
#Load Ctubaeformis observations - withouth spatial or temporal corrections, i.e., raw records
setwd(here("data"))
Ctubaeformis_events  <- read.table("0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv", header=TRUE, sep = ",")

#Plot records over map for visual checking 
Denmark_map <- getData("GADM",country="Denmark",level=0)
plot(Denmark_map)
points(Ctubaeformis_events$longitude, Ctubaeformis_events$latitude, pch =19, col ='red')

#Create spatial points from event observation data
xy <- data.frame(Ctubaeformis_events$longitude, Ctubaeformis_events$latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Denmark_map)
								
#Add country name to points
Spatial_intersect <- over(events_sp, Denmark_map) #from package sp
sum(Spatial_intersect$NAME_0 == "Denmark", na.rm=T)
Ctubaeformis_events$denmark <- Spatial_intersect$NAME_0
								
#Keep Denmark only data
denmark_event_data <- subset(Ctubaeformis_events, denmark == "Denmark")

denmark_event_data$longitude <- round(denmark_event_data$longitude, 3) #round to 3 decimal places ~111 m precision
denmark_event_data$latitude <- round(denmark_event_data$latitude, 3) #round to 3 decimal places ~111 m precision
	
#Remove duplicates after rounding to ~111 m resolution (above) in order to avoid multiple records of the same observation. 
denmark_event_data <- denmark_event_data[!duplicated(denmark_event_data), ]
	
#Subset events of selected year 
Ctubaeformis_in_denmark_subset_year <- subset(denmark_event_data, year == year_evaluate)

#Julian day function to create the plot of continuous days
Jday <- function(DATE) {
   WS <- as.Date("2012-01-01", format = "%Y-%m-%d")
   #Convert dates from any year to 2012 dates
    d <- as.Date(strftime(DATE, format="2012-%m-%d"))
	(as.numeric(d) - as.numeric(WS))+1
	}

#Add date field
Ctubaeformis_in_denmark_subset_year$date <- make_date(year = Ctubaeformis_in_denmark_subset_year$year, month = Ctubaeformis_in_denmark_subset_year$month, day = Ctubaeformis_in_denmark_subset_year$day)

#Add Julian day
Ctubaeformis_in_denmark_subset_year$Julian_day <- Jday(as.Date(Ctubaeformis_in_denmark_subset_year$date))
#Encode as '1'
Ctubaeformis_in_denmark_subset_year$Obs <- 1

#Plot predictions and observations 
plot(group_mean_rforest$rforest, type = "l", col="darkgrey", lty = 2,ylim=c(0,1), cex.axis = 1.7)
lines(group_mean_ensemble$ensemble, type = "l", col="darkgrey", lty = 4)
lines(group_mean_brt$brt, type = "l", col="darkgrey", lty = 3)
#Add points
points(Ctubaeformis_in_denmark_subset_year$Julian_day, y= rep(0.0, NROW(Ctubaeformis_in_denmark_subset_year$Julian_day)), cex=1.7)

#Calculate Point Biserial correlations. Use one of rforest, brt or ensemble (change accordingly) 
results_ensemble <-merge(x=group_mean_ensemble,y=Ctubaeformis_in_denmark_subset_year,by="Julian_day",all.x=TRUE)
results_ensemble <- subset(results_ensemble , select=c("Julian_day","ensemble", "Obs"))
results_ensemble[is.na(results_ensemble)] <- 0
	
#Group in 10 days intervals
results_ensemble$group <- floor(results_ensemble$Julian_day/10)
		
#Aggregate #one of rforest, brt or ensemble (change accordingly)
agg_ens <- aggregate(ensemble ~ group, data = results_ensemble, mean) 
agg_obs <- aggregate(Obs ~ group, data = results_ensemble, max)
	
#Calculate correlation value
cor(agg_obs$Obs,agg_ens$ensemble)
