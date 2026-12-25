#Script 10C (extension). ~90 m habitat map of the map region for Google Earth
#Predicts Sc10B's final BRT on every 3" cell of fine_map_region (e.g. the southern California
#mountains) and writes it as a Google Earth overlay to view over satellite imagery (see
#scripts/google_earth.R). Open results/fine_<species>/google_earth/<species>_fine_habitat.kml in
#Google Earth Pro.
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config.R")) #Species, file names and settings
source(here("scripts", "google_earth.R"))
library(terra)
library(gbm)

terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0)
out_dir <- from_root(files$fine_dir_out)
fit <- readRDS(file.path(out_dir, "brt_model.rds")) #saved by Sc10B
brt_model <- fit$brt
predictor_names <- brt_model$gbm.call$predictor.names
map_layers <- crop(rast(from_root(files$fine_layers))[[predictor_names]], ext(fine_map_region))

cat(sprintf("Predicting the BRT on %d x %d cells of 3\"\n", nrow(map_layers), ncol(map_layers)))
suitability <- predict(map_layers, brt_model, n.trees = brt_model$gbm.call$best.trees, type = "response", na.rm = TRUE,
	filename = file.path(out_dir, "suitability_brt_3s.tif"), overwrite = TRUE, wopt = list(names = "brt", gdal = "COMPRESS=DEFLATE"))

#Colour classes from the suitability at all presence cells of the training region; the records
#shown are those in the map region
record_values <- predict(brt_model, fit$model_data[fit$model_data$dependent == 1, ], n.trees = brt_model$gbm.call$best.trees, type = "response")
records <- read.table(from_root(observations_file), header = TRUE, sep = ",")
records <- records[(is.na(records$uncertainty_m) | records$uncertainty_m <= fine_max_uncertainty_m) &
	records$longitude >= fine_map_region[1] & records$longitude <= fine_map_region[2] &
	records$latitude >= fine_map_region[3] & records$latitude <= fine_map_region[4], ]

species_name <- gsub("_", ". ", species)
kml_file <- write_google_earth(suitability, record_values, records, where_map_quantiles,
	ge_dir = file.path(out_dir, "google_earth"), prefix = paste0(species, "_fine"),
	title = sprintf("%s habitat suitability", species_name), resolution_label = "~90 m",
	description = sprintf("Sporacle fine-resolution \"where\" model (Sc10B BRT on the layers of Sc10A, 3 arc-seconds), trained on %d record cells in the training region. Colours compare each cell with those record cells.", NROW(fit$presence)),
	preview_pdf = figure_file("Sc10C"))
cat("Wrote", kml_file, "\n")
