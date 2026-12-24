#Script 5. Generate table to use for feature extraction
rm(list = ls())
#Load libraries
library(here) #Paths are relative to the project root
library(lubridate)

#Set random seed
set.seed(0) 

#Load bechmarck observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
setwd(here("results"))

event_data <- read.table("C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv", header=TRUE, sep = ",") #Could be instead the datasets with temporal bias removal.

#Generate records having random dates and coordinates of observation records to represent available weather conditions
for (i in 1:NROW(event_data)) {
	#Generate 12 random dates per record
	event_record <-  event_data[i,]
	start_date <- paste0(event_record$year,'/01/01')
	end_date <- paste0(event_record$year,'/12/31')
	random_days_in_year <- sample(seq(as.Date(start_date), as.Date(end_date), by="day"),  12)
	random_days_as_rows <- data.frame(random_days_in_year)

	#Add same coordinates
	random_days_as_rows$latitude <- event_record$latitude
	random_days_as_rows$longitude <- event_record$longitude

	#Create fields with day, month and year
	random_days_as_rows$day <- day(random_days_as_rows$random_days_in_year) 
	random_days_as_rows$month <- month(random_days_as_rows$random_days_in_year) 
	random_days_as_rows$year <- year(random_days_as_rows$random_days_in_year)
		
	if (i==1) store_random_days <- random_days_as_rows else store_random_days <- rbind(store_random_days, random_days_as_rows)
}

#Subset to relevant fields of observations dataset 
event_data_fields <- subset(event_data, select = c('latitude', 'longitude' , 'day', 'month', 'year'))

#Add field to use as dependent variable  (1 = observation of the event)
event_data_fields$dependent <- 1

#Add field to use as dependent variable for random dates (0 = available weather example)
store_random_days$dependent <- 0
store_random_days$random_days_in_year <- NULL
colnames(store_random_days) <- c('latitude', 'longitude' , 'day', 'month', 'year', 'dependent')

#Row bind the two sets of data
Events_and_random_dates <- rbind(event_data_fields, store_random_days)

#Save the joint data 
write.table(Events_and_random_dates, file="C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled_prepared_for_features_extraction.csv", sep=",", row.names = FALSE)

