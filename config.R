# Sporacle settings. Every script in scripts/ sources this file, and the
# Makefile reads its file names (via `Rscript config.R`), so this is the one
# place to change the species, inputs and model settings.
#
# Paths are relative to the project root unless absolute. Base R only: no
# packages are needed to read this file.

## Species ---------------------------------------------------------------------
# Label used in every output file name (letters, digits and underscores)
species <- "C_tubaeformis"
# Observation records in data/, with columns ID, Species, latitude, longitude, day, month, year
observations_file <- "data/0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv"
# Bundled alternative:
# species <- "P_japonica"
# observations_file <- "data/0_Pjaponica_visually_checked_but_no_automated_cleaning.csv"

## Reference data --------------------------------------------------------------
reference_raster_file <- "data/Example_reference_raster_025deg_resolution.tif" # 0.25 deg grid for Sc1
grid_250km_file <- "data/reference_250km_grid/Grid_250km.shp"                  # spatial-bias grid for Sc2/Sc3

## Bias correction -------------------------------------------------------------
# Sc2/Sc3: 250 km cells with more records than Q3 + k * IQR are downsampled to that threshold
outlier_iqr_multiplier <- 1.5
# Sc5 input: FALSE = spatially corrected records (Sc2); TRUE = also temporally corrected (Sc3 + Sc4,
# which need AgERA5 rasters). The paper found little difference between the two.
use_temporal_correction <- FALSE
# Sc3 benchmark taxon for observation effort
benchmark_file <- "data/0_Pinus_cleaned.csv"
benchmark_min_latitude <- 0                        # keep benchmark records north of this latitude
benchmark_random_dates <- c("2015-01-01", "2021-12-31") # range for Sc3's random comparison dates

## Temporal pseudo-absences (Sc5) ----------------------------------------------
n_pseudo_absences <- 12 # random dates per observation, in the same year and place

## Weather ---------------------------------------------------------------------
# "power": NASA POWER point data, downloaded by Sc5B (light; not the paper's data)
# "era5":  AgERA5 rasters in era5_dir, as in the paper (see README)
weather_source <- "power"
power_dir <- "data/power"
era5_dir <- "data/era5"            # subfolders Tmean, Tmin, Tmax, Precip, Wind, Snow
era5_first_day <- "2014-01-01"     # date of the first raster in each era5_dir subfolder

## Models (Sc7) ----------------------------------------------------------------
correlation_cutoff <- 0.8 # drop predictors until no pair has |r| above this
brt <- list(              # dismo::gbm.step
  tree.complexity = 3,
  learning.rate = 0.005,
  n.folds = 4,
  bag.fraction = 66,      # as in the original code; the paper says 66%, i.e. 0.66 (see README)
  max.trees = 7500
)
rf_ntree <- 2000          # randomForest trees; each tree uses equal numbers of observations and pseudo-absences

## Computing -------------------------------------------------------------------
seed <- 0                 # random seed for Sc2-Sc7
model_cores <- max(1, parallel::detectCores() - 1) # Sc7 fits the held-out years in parallel on up to this many
                          # worker processes (capped at the number of years); 1 = sequential
cores_reserved <- 8       # Sc6 uses all CPU cores but this many (at least 1)
terra_memfrac <- 0.3      # share of RAM terra may use in Sc6


## File names (derived from the settings above; normally no need to edit) -------
run_name <- paste0(species, "_no_spacetime_duplicates_and_spatial_bias_downsampled",
                   if (use_temporal_correction) "_and_temporal_bias_corrected" else "")
files <- list(
  dedup = sprintf("results/%s_no_spacetime_duplicates.csv", species),                                    # Sc1
  spatial = sprintf("results/%s_no_spacetime_duplicates_and_spatial_bias_downsampled.csv", species),     # Sc2
  benchmark_corrected = "results/Benchmark_taxa_no_duplicates_and_spatial_bias_corrected.csv",          # Sc3
  benchmark_predictors = "results/Benchmark_taxa_with_predictors_of_observation_effort.csv",            # Sc3
  temporal = sprintf("results/%s_no_spacetime_duplicates_and_spatial_bias_downsampled_and_temporal_bias_corrected.csv", species), # Sc4
  prepared = sprintf("results/%s_prepared_for_features_extraction.csv", run_name),                      # Sc5
  power_index = sprintf("%s/cells_index_%s.csv", power_dir, run_name),                                  # Sc5B
  features = sprintf("results/Extracted_features_%s%s.csv", if (weather_source == "power") "POWER_" else "", run_name), # Sc6/Sc6B
  predictions_dir = sprintf("results/predictions_%s_%s", run_name, weather_source)                      # Sc7
)
files$sc5_input <- if (use_temporal_correction) files$temporal else files$spatial

if (!weather_source %in% c("power", "era5")) stop("config.R: weather_source must be \"power\" or \"era5\"")

# Absolute path for a project-relative setting (scripts call this after library(here))
from_root <- function(path) if (grepl("^([A-Za-z]:)?[/\\]", path)) path else here::here(path)
# Figure file for a script, e.g. figure_file("Sc1") -> figures/C_tubaeformis_Sc1.pdf
figure_file <- function(script) here::here("figures", sprintf("%s_%s.pdf", species, script))

# `Rscript config.R` prints the settings the Makefile needs, as make variables
if (sys.nframe() == 0) {
  make_vars <- c(
    OBSERVATIONS = observations_file, REFERENCE_RASTER = reference_raster_file, GRID_250KM = grid_250km_file,
    BENCHMARK = benchmark_file, WEATHER = weather_source, ERA5_DIR = era5_dir, POWER_DIR = power_dir,
    DEDUP = files$dedup, SPATIAL = files$spatial, TEMPORAL = files$temporal, SC5_INPUT = files$sc5_input,
    PREPARED = files$prepared, POWER_DONE = files$power_index, FEATURES = files$features)
  if (any(grepl(" ", make_vars))) stop("config.R: paths used by the Makefile must not contain spaces")
  cat(sprintf("%s := %s\n", names(make_vars), make_vars), sep = "")
}
