#when/06_add_static_covariates.R: Add static covariates (topography, soil, trees) to the extracted weather features
#Each observation and its random-date pseudo-absences share a location, so static values are
#identical within each set: they cannot separate events from non-events on their own, but trees
#can use them to modify the weather effects (for example, later fruiting at higher elevation).
#when/07_train_models uses this file when when_static = TRUE (config/settings.R).
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(terra)

features <- read.table(from_root(files$features), header = TRUE, sep = ",")
static_layers <- rast(from_root(files$static_layers))

#Values at each record's 30" cell
static_values <- extract(static_layers, as.matrix(features[, c("longitude", "latitude")]))
cat("Rows without static values (sea or outside the layers):", sum(!complete.cases(static_values)), "of", NROW(static_values), "\n")

features_static <- cbind(features, static_values)
write.table(features_static, file = from_root(files$features_static), sep = ",", row.names = FALSE)
cat("Wrote", files$features_static, "\n")
