#Script 2. Remove spatial bias by downsampling number of recods in upper outlier regions in terms of number of event records. 
#Load libraries
library(here) #Paths are relative to the project root

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(here("figures", "Sc2.pdf")) }

library(raster) 
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(sp)

#Set random seed
set.seed(0) 

#Load event observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
setwd(here("results"))
event_data <- read.table("C_tubaeformis_no_spacetime_duplicates.csv", header=TRUE, sep = ",")

#Load reference 250x250km grid in shapefile format
reference_shape <- shapefile(here("data", "reference_250km_grid/Grid_250km.shp"))

#Plot for visual checking
plot(reference_shape)
map("world", add=TRUE)
points(event_data$longitude, event_data$latitude, pch =19, col ='red')

#Create spatial points from event observation data
xy <- data.frame(event_data$longitude, event_data$latitude)
	data_num_xy <- as.data.frame(apply(xy, 2, as.numeric))
	events_sp <- SpatialPoints(data_num_xy)
	crs(events_sp) <- crs(reference_shape)
	
#Extract ID's of cells to points
Spatial_intersect <- over(events_sp, reference_shape) #from package sp
event_data$CELLID <- Spatial_intersect$CELLID

#Identify outliers
event_data$count <- 1
sums_per_cell <- aggregate(event_data$count, by=list(event_data$CELLID), FUN=sum)

#Measure quartiles, interquartile range and number of records for upper outliers
quartiles <- quantile(sums_per_cell$x, probs=c(.25, .75))
IQR <- IQR(sums_per_cell$x)
Upper <- round(quartiles[2] + 1.5*IQR)


#Identify IDs with records higher than threshold
Ids_for_sampling <- subset(sums_per_cell, x > Upper, select=c(Group.1, x))

#Sample number of records equal to thereshold in upper outlier IDs  
for (i in 1:NROW(Ids_for_sampling)) {
	Subset_of_ID <-  subset(event_data, CELLID == Ids_for_sampling[i, 1])
	sub_sample <- Subset_of_ID[sample(1:nrow(Subset_of_ID), Upper), ] 
			
	if (i==1) store_results <- sub_sample else store_results  <- rbind(store_results, sub_sample)
}

#Exclude from main data set records in 'oversampled' grid cells
event_data_base <- event_data[ ! event_data$CELLID %in% Ids_for_sampling$Group.1, ]

#Append subsampled records 
event_data_balanced <- rbind(event_data_base, store_results)

#Save event data with downsampling of 'oversampled' areas
write.table(event_data_balanced, file="C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv", sep=",", row.names = FALSE)



