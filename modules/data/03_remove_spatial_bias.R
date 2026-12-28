#data/03_remove_spatial_bias.R: Remove spatial bias by downsampling number of recods in upper outlier regions in terms of number of event records. 
#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(figure_file("data_spatial_bias"), width = 11, height = 7) }

library(raster) 
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)
library(sp)

#Set random seed
set.seed(seed) 

#Load event observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
event_data <- read.table(from_root(files$dedup), header=TRUE, sep = ",")

#Load reference 250x250km grid in shapefile format
reference_shape <- shapefile(from_root(grid_250km_file))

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
Upper <- round(quartiles[2] + outlier_iqr_multiplier*IQR)


#Identify IDs with records higher than threshold
Ids_for_sampling <- subset(sums_per_cell, x > Upper, select=c(Group.1, x))

#Sample number of records equal to thereshold in upper outlier IDs (none when no cell is an outlier)
store_results <- event_data[0, ]
for (i in seq_len(NROW(Ids_for_sampling))) {
	Subset_of_ID <-  subset(event_data, CELLID == Ids_for_sampling[i, 1])
	sub_sample <- Subset_of_ID[sample(1:nrow(Subset_of_ID), Upper), ]
	store_results <- rbind(store_results, sub_sample)
}

#Exclude from main data set records in 'oversampled' grid cells
event_data_base <- event_data[ ! event_data$CELLID %in% Ids_for_sampling$Group.1, ]

#Append subsampled records 
event_data_balanced <- rbind(event_data_base, store_results)

#Plot for visual checking: over-sampled grid cells (shaded), kept records (red dots) and removed records (dark crosses)
removed <- event_data[!rownames(event_data) %in% rownames(event_data_balanced), ]
map_xlim <- range(event_data$longitude, na.rm = TRUE) + c(-5, 5)
map_ylim <- range(event_data$latitude, na.rm = TRUE) + c(-5, 5)
map("world", xlim = map_xlim, ylim = map_ylim, fill = TRUE, col = "grey95", border = NA)
plot(reference_shape, border = "grey80", lwd = 0.3, add = TRUE)
plot(reference_shape[reference_shape$CELLID %in% Ids_for_sampling$Group.1, ], col = adjustcolor("orange", alpha.f = 0.35), border = "orange", lwd = 0.5, add = TRUE)
map("world", add = TRUE, col = "grey50", lwd = 0.5)
map.axes(cex.axis = 0.8)
points(event_data_balanced$longitude, event_data_balanced$latitude, pch = 19, cex = 0.5, col = adjustcolor("red", alpha.f = 0.4))
points(removed$longitude, removed$latitude, pch = 4, cex = 0.4, col = adjustcolor("grey10", alpha.f = 0.6))
title(main = sprintf("%s: %d of %d records kept; %d over-sampled 250 km cells (shaded) capped at %d records",
	species_name, NROW(event_data_balanced), NROW(event_data), NROW(Ids_for_sampling), Upper), cex.main = 1)
legend("bottomleft", legend = c("kept", "removed"), pch = c(19, 4), col = c("red", "grey10"), bg = "white", cex = 0.8)

#Save event data with downsampling of 'oversampled' areas
write.table(event_data_balanced, file=from_root(files$spatial), sep=",", row.names = FALSE)



