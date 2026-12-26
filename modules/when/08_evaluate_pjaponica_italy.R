#when/08_evaluate_pjaponica_italy.R: P. japonica model evaluation in Italy
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(here("figures", "P_japonica_when_evaluation_italy.pdf")) }

library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(raster)
library(caret)
library(dismo)
library(lubridate)

#Aim: isolate observations in region of validation and extract continuous features in locations of observations, for full-year prediction. Here is used Lombardia, Italy and P. japonica data.

#Load initial observation data (withouth spatial or temporal corrections) to identify regions of occurrence
setwd(here("data"))
Pjaponica_events  <- read.table("0_Pjaponica_visually_checked_but_no_automated_cleaning.csv", header=TRUE, sep = ",")

#Plot records over map for visual checking 
Italy_map <- getData("GADM", country="Italy", level=0) #Select country
plot(Italy_map)
points(Pjaponica_events$longitude, Pjaponica_events$latitude, pch =19, col ='red')

#Create spatial point data from event observation data
xy <- data.frame(Pjaponica_events$longitude, Pjaponica_events$latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Italy_map)
		
#Add country name to points
Spatial_intersect <- over(events_sp, Italy_map) #From package sp
sum(Spatial_intersect$NAME_0=="Italy", na.rm=T)
Pjaponica_events$italy <- Spatial_intersect$NAME_0
		
#Subset records in Italy
italy_event_data <- subset(Pjaponica_events, italy == "Italy")

#Exclude records outside focus area
italy_event_data <- subset(italy_event_data,longitude < 9.5)

#View global
map("world")
points(italy_event_data$longitude, italy_event_data$latitude, pch =19, col ='red')

#View country
plot(Italy_map)
points(italy_event_data$longitude, italy_event_data$latitude, pch =19, col ='red')

#Identify matching raster cels to use for extraction of continuous features
#Load raster to use as spatial reference
reference_raster <- raster(here("data", "Example_reference_raster_025deg_resolution.tif")) 

#Create raster files having longitude and latitude values of grid cells in reference raster 
lon <- init(reference_raster, 'x')
lat <- init(reference_raster, 'y')
#Plot
plot(lon)
plot(lat)
	
#Create spatial point data from event observation data
xy <- data.frame(italy_event_data$longitude, italy_event_data$latitude)
events_italy <- SpatialPoints(xy)
crs(events_italy) <- crs(Italy_map)
		
#For each point extract longitude and latitude as found in reference raster
italy_event_data$cellLong <- extract(lon, events_italy, method='simple')
italy_event_data$cellLat <- extract(lat, events_italy, method='simple')

#Count observation records per year for focus data
italy_event_data$count <- 1
aggregate(italy_event_data$count, by=list(Category=italy_event_data$year), FUN=sum)

#Consider only data from 2019 to 2021 (previous years n<10)
Subset_fields_and_years <- subset(italy_event_data, year>=2019, select = c("cellLong", "cellLat", "year"))
Subset_fields_and_years <- Subset_fields_and_years[!duplicated(Subset_fields_and_years), ] #No duplicates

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
store_days$Species <- "Pjaponica_Italy_for_continuous_extraction"

#Save data set and use it in the feature extraction script.
setwd(here("results"))
write.table(store_days, file="Pjaponica_for_continuous_feature_extraction_italy_2019_2021.csv", sep=",", row.names = FALSE)


#######################################################################
#After feature extraction, fit models using all data except from Italy#
#######################################################################
rm(list = ls())
#Load libraries
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(raster)
library(caret)
library(dismo)
library(lubridate)
library(randomForest)

#Load dataset with extracted features
setwd(here("results"))
Pjaponica_spatiotemporal_corrected  <- read.table("...csv", header=TRUE, sep = ",")

#Get map of Italy 
Italy_map <- getData("GADM",country="Italy",level=0)

#Create spatial points from event observation data
xy <- data.frame(Pjaponica_spatiotemporal_corrected$longitude, Pjaponica_spatiotemporal_corrected$latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Italy_map)
		
#Extract ID's of cells to points
Spatial_intersect <- over(events_sp, Italy_map) #from package sp
sum(Spatial_intersect$NAME_0=="Italy", na.rm=T)
Pjaponica_spatiotemporal_corrected$italy <- Spatial_intersect$NAME_0

#Subset of all except Italy
not_italy_feature_data <- Pjaponica_spatiotemporal_corrected[is.na(Pjaponica_spatiotemporal_corrected$italy),]
map("world")
points(not_italy_feature_data$longitude, not_italy_feature_data$latitude, pch =19, col ='red')

#Check number of records
NROW(not_italy_feature_data)
not_italy_feature_data$italy <- NULL #remove NAs
which(is.na(not_italy_feature_data)) #test for the presence of NAs

#Remove rows with NAs - if any
event_and_predictors_data_not_italy <- not_italy_feature_data[complete.cases(not_italy_feature_data), ]

#Identify and remove highly correlated predictors
#Define names of predictors to use
predictors_to_use <- c('longitude', 'latitude', 'MET_1to2', 'MET_1to5', 'MET_5to10', 'MET_11to15', 'MET_16to20', 'MET_21to30', 'MET_31to40', 'MET_41to50', 'MET_51to60', 'MET_m1', 'MET_m2', 'MET_m3', 'MET_m4', 'MET_m5', 'MET_m6', 'MET_tr4', 'MET_tr3', 'MET_sm2', 'MET_year', 'gdd0_j', 'gdd7_j', 'gdd15_j', 'ccum5_j', 'ccum10_j', 'gdd2_90days', 'gdd2_60days', 'gdd2_30days', 'gdd2_1530days', 'gdd2_15days', 'gdd2_7days', 'ccum5_30days', 'PRE_1to2','PRE_1to4','PRE_5to8', 'PRE_9to12', 'PRE_13to16', 'PRE_1to8', 'PRE_9to16', 'PRE_17to24', 'PRE_25to32', 'PRE_33to47', 'PRE_48to62', 'PRE_m1', 'PRE_m2','PRE_m3',  'PRE_m4', 'PRE_m5', 'PRE_m6', 'PRE_m7', 'PRE_tr4', 'PRE_tr3', 'PRE_sm2', 'PRE_year', 'MIT_1to7','MIT_8to14', 'MIT_15to21', 'MAT_1to7', 'MAT_8to14', 'MAT_15to21', 'WIND_1to3', 'WIND_1to7', 'WIND_8to14', 'SNOW_1to5', 'SNOW_1to15', 'SNOW_15to30')
	
#Subset accordingly
predictors_not_italy <- subset(event_and_predictors_data_not_italy, select = predictors_to_use)
	
#Calculate pairwise correlations and remove highly correlated predictors
correlations <- cor(predictors_not_italy)
highCorr <- findCorrelation(correlations, cutoff = 0.8, exact = TRUE)
predictors_not_italy[,highCorr] <- list(NULL)

#Bind dependent variable and predictors
dependent <- event_and_predictors_data_not_italy$dependent
dependent_and_predictors_not_italy <- cbind(dependent, predictors_not_italy)

#Prepare data for BRT model
#Calculate the case weights (down-weighted or equal weights)
prNum <- NROW(subset(dependent_and_predictors_not_italy, dependent == "1")) # number of presences
bgNum <- NROW(subset(dependent_and_predictors_not_italy, dependent == "0")) # number of backgrounds
wt <- ifelse(dependent_and_predictors_not_italy$dependent == 1, 1, prNum / bgNum)

#BRT calibration
GBM.model <- gbm.step(data=dependent_and_predictors_not_italy, gbm.x=2:NCOL(dependent_and_predictors_not_italy), gbm.y = 1, tree.complexity = 3, learning.rate = 0.005, n.folds = 4, bag.fraction = 66, family = "bernoulli", site.weights = wt, max.trees = 7500, plot.main = TRUE)
	
#Prepare data for RF model
#Convert dependent to factor to obtain probabilities
dependent_and_predictors_not_italy$dependent<- as.factor(dependent_and_predictors_not_italy$dependent)
	 
#Number of event observation records
EventNum <- (NROW(subset(dependent_and_predictors_not_italy, dependent == "1")))
samplesize <- c("0" = EventNum, "1" = EventNum)
    
#RF calibration
mod_rf <- randomForest(dependent ~ ., data = dependent_and_predictors_not_italy, ntree = 2000, sampsize = samplesize, replace = TRUE)
 
#Load data for continuous prediction
Pjaponica_continuous_features_italy  <- read.table("...csv", header=TRUE, sep = ",")
	
#Test for the presence of NAs
which(is.na(Pjaponica_continuous_features_italy))
		
#Calculate individual and ensemble predictions
predict_GBM <- predict(GBM.model, Pjaponica_continuous_features_italy, n.trees=GBM.model$n.trees, type="response")
predict_RF <- predict(mod_rf, Pjaponica_continuous_features_italy, type="prob")

Pjaponica_continuous_features_italy$rforest <- predict_RF[,2]
Pjaponica_continuous_features_italy$brt <- predict_GBM
Pjaponica_continuous_features_italy$ensemble <- (predict_RF[,2]+predict_GBM)/2
		
#Year to evaluate 
year_evaluate = 2019 #one of 2019, 2020 or 2021 (change accordingly)
				
#Calculate average daily prediction across locations represented in selected year  
Pjaponica_continuous_features_italy_subset_year <- subset(Pjaponica_continuous_features_italy, year == year_evaluate, select = c("latitude",  "longitude", "Julian_day", "day", "month", "year", "ensemble"))
		
#Calculate daily means of prediction values #one of rforest, brt or ensemble (change accordingly)
group_mean <- aggregate(ensemble ~ Julian_day, data = Pjaponica_continuous_features_italy_subset_year, mean) 
		
#Load Pjaponica observations - withouth spatial or temporal corrections, i.e., raw records
setwd(here("data"))
Pjaponica_events  <- read.table("0_Pjaponica_visually_checked_but_no_automated_cleaning.csv", header=TRUE, sep = ",")

#Plot records over map for visual checking 
Italy_map <- getData("GADM",country="Italy",level=0)
plot(Italy_map)
points(Pjaponica_events$longitude, Pjaponica_events$latitude, pch =19, col ='red')

#Create spatial points from event observation data
xy <- data.frame(Pjaponica_events$longitude, Pjaponica_events$latitude)
events_sp <- SpatialPoints(xy)
crs(events_sp) <- crs(Italy_map)
								
#Add country name to points
Spatial_intersect <- over(events_sp, Italy_map) #from package sp
sum(Spatial_intersect$NAME_0=="Italy", na.rm=T)
Pjaponica_events$italy <- Spatial_intersect$NAME_0
								
#Keep Italy only data
italy_event_data <- subset(Pjaponica_events, italy == "Italy")
	
#Drop two records outside focus area - longitude > 9.5 (as above)
italy_event_data <- subset(italy_event_data,longitude < 9.5)

italy_event_data$longitude <- round(italy_event_data$longitude, 3) #round to 3 decimal places ~111 m precision
italy_event_data$latitude <- round(italy_event_data$latitude, 3) #round to 3 decimal places ~111 m precision
	
#Remove duplicates after rounding to ~111 m resolution (above) in order to avoid multiple records of the same observation. 
italy_event_data <- italy_event_data[!duplicated(italy_event_data), ] 
	
#Subset events of selected year 
Pjaponica_in_italy_subset_year <- subset(italy_event_data, year == year_evaluate)
		
#Julian day function to create the plot of continuous days
Jday <- function(DATE) {
	WS <- as.Date("2012-01-01", format = "%Y-%m-%d")
	#Convert dates from any year to 2012 dates
    d <- as.Date(strftime(DATE, format="2012-%m-%d"))
	(as.numeric(d) - as.numeric(WS))+1
	}

#Add date field
Pjaponica_in_italy_subset_year$date <- make_date(year = Pjaponica_in_italy_subset_year$year, month = Pjaponica_in_italy_subset_year$month, day = Pjaponica_in_italy_subset_year$day)

#Add Julian day
Pjaponica_in_italy_subset_year$Julian_day <- Jday(as.Date(Pjaponica_in_italy_subset_year$date))

#Encode as '1'
Pjaponica_in_italy_subset_year$Obs <- 1
	
#Plot predictions and observations. Use one of rforest, brt or ensemble (change accordingly) #See CTuabeformis plot for three models.
plot(group_mean$ensemble, type = "l", col="darkgrey", lty = 3,ylim=c(0,(max(group_mean$ensemble)+0.1)))
#Add points
points(Pjaponica_in_italy_subset_year$Julian_day, y= rep(0.0, NROW(Pjaponica_in_italy_subset_year$Julian_day), col='red', pch=16))

#Calculate Point Biserial correlations. Use one of rforest, brt or ensemble (change accordingly) 
results <- merge(x=group_mean, y = Pjaponica_in_italy_subset_year, by="Julian_day", all.x=TRUE)
results <- subset(results, select=c("Julian_day","ensemble", "Obs"))
results[is.na(results)] <- 0
	
#Group in 10 days intervals
results$group <- floor(results$Julian_day/10)
	
#Aggregate #one of rforest, brt or ensemble (change accordingly)
agg_ens <- aggregate(ensemble ~ group, data = results, mean) 
agg_obs <- aggregate(Obs ~ group, data = results, max)
	
#Calculate correlation value
cor(agg_obs$Obs,agg_ens$ensemble)
