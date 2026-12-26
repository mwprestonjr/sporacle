#data/02_remove_duplicates.R: Exclude duplicate event records in both space (grid cell) and day of recording
#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(figure_file("data_duplicates"), width = 11, height = 7) }

library(raster) 
library(maps) #world outline for visual checks (replaces maptools, archived on CRAN)

#Load raster to use as spatial reference (either for ERA5 or GFS)
reference_raster <- raster(from_root(reference_raster_file)) #.25deg resolution

#Create raster files having longitude and latitude values of grid cells in reference raster 
lon <- init(reference_raster, 'x')
lat <- init(reference_raster, 'y')

#Load event observation data
#Expected headers: "ID", "Species",	"latitude",	"longitude", "day", "month", "year"
event_data <- read.table(from_root(observations_file), header=TRUE, sep = ",")


#Create spatial points from event observation data
xy <- data.frame(event_data$longitude, event_data$latitude)
	data_num_xy <- as.data.frame(apply(xy, 2, as.numeric))
	events_sp <- SpatialPoints(data_num_xy)

#For each point extract longitude and latitude as in reference raster
event_data$cellLong <- extract(lon, events_sp, method='simple')
event_data$cellLat <- extract(lat, events_sp, method='simple')

#Exclude duplicate events in time and space
unique.ev.data <- event_data[!duplicated(event_data[c("day","month", "year", "cellLong", "cellLat")]),]

#Plot kept records over a map for visual checking, zoomed to the records
map_xlim <- range(unique.ev.data$cellLong, na.rm = TRUE) + c(-5, 5)
map_ylim <- range(unique.ev.data$cellLat, na.rm = TRUE) + c(-5, 5)
map("world", xlim = map_xlim, ylim = map_ylim, fill = TRUE, col = "grey92", border = "grey60", lwd = 0.5)
map.axes(cex.axis = 0.8)
points(unique.ev.data$cellLong, unique.ev.data$cellLat, pch = 19, cex = 0.5, col = adjustcolor("red", alpha.f = 0.4))
title(main = sprintf("%s: %d records, %d kept after removing duplicates (same day and grid cell)",
	species_name, NROW(event_data), NROW(unique.ev.data)), cex.main = 1)

#Compare number of events before and after removal of duplicates
NROW(event_data) #Before duplicates removal
NROW(unique.ev.data) #After removal

#Save event data without duplicates
write.table(unique.ev.data, file=from_root(files$dedup), sep=",", row.names = FALSE)
