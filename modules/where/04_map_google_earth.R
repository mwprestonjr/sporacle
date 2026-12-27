#where/04_map_google_earth.R: Full-resolution habitat map for Google Earth
#Predicts where/02_train_model's final BRT on every 30" (~1 km) cell of the static layers (where/02_train_model's own map uses
#coarser cells), then writes the map as a Google Earth overlay to view over satellite imagery.
#Open results/where_<species>/google_earth/<species>_habitat.kml in Google Earth Pro; it loads the
#overlay (a tiled KMZ that sharpens as you zoom in), a legend and the record locations, from the
#same folder (see R/google_earth.R).
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(terra)
library(gbm)
source(here("R/google_earth.R")) #write_google_earth()

terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0)
out_dir <- from_root(files$where_dir)
ge_dir <- file.path(out_dir, "google_earth")

fit <- readRDS(file.path(out_dir, "brt_model.rds")) #saved by where/02_train_model: final BRT and its training data
brt_model <- fit$brt
predictor_names <- brt_model$gbm.call$predictor.names
static_layers <- rast(from_root(files$static_layers))[[predictor_names]]

##### PREDICT AT FULL RESOLUTION #####
cat(sprintf("Predicting the BRT on %d x %d cells of 30\"\n", nrow(static_layers), ncol(static_layers)))
suitability <- predict(static_layers, brt_model, n.trees = brt_model$gbm.call$best.trees, type = "response", na.rm = TRUE,
	filename = file.path(out_dir, "suitability_brt_30s.tif"), overwrite = TRUE, wopt = list(names = "brt", gdal = "COMPRESS=DEFLATE"))
#Natural habitat only (exclude_developed): leave out towns and cities (impervious surface from where/02_train_model)
if (exclude_developed) suitability <- mask(suitability, rast(file.path(out_dir, "impervious_30s.tif")) > developed_map_max_impervious,
	maskvalues = TRUE, filename = file.path(out_dir, "suitability_brt_30s_natural.tif"), overwrite = TRUE, wopt = list(gdal = "COMPRESS=DEFLATE"))

#Presence locations: the records where/02_train_model used
records <- read.table(file.path(out_dir, "presence_records.csv"), header = TRUE, sep = ",")

kml_file <- write_google_earth(suitability, extract(suitability, as.matrix(records[, c("longitude", "latitude")]))[, 1], records, where_map_quantiles,
	ge_dir = ge_dir, prefix = species, title = sprintf("%s habitat suitability", species_name), resolution_label = "~1 km",
	description = sprintf("Sporacle \"where\" model (BRT on the 30 arc-second static layers of the where module). Colours compare each cell with the cells of the %d records used to fit the model.", NROW(records)),
	preview_pdf = figure_file("where_map"))
cat("Wrote", kml_file, "\n")
