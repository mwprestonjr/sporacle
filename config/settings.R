# Sporacle settings. Every script in modules/ sources this file, and the Makefile
# reads its file names (via `Rscript config/settings.R`). It holds the settings shared
# by all species; each species has its own file in config/species/, read at the end,
# which can also override any setting here for that species.
#
# Paths are relative to the project root unless absolute. Base R only: no
# packages are needed to read this file.

## Species ---------------------------------------------------------------------
# Species to run, by the name of its file in config/species/ (letters, digits and
# underscores; used in every output file name). `make ... SPECIES=M_snyderi` sets it.
species <- Sys.getenv("SPORACLE_SPECIES", "C_tubaeformis")
# Defaults for the per-species settings (see config/species/README.md)
gbif_download <- FALSE               # download the records from GBIF (data module, 01_download_gbif.R)
gbif_region <- c(-170, -50, 15, 75)  # lon min, lon max, lat min, lat max: North America, which
                                     # Little's host-tree maps cover
gbif_country <- character(0)         # if set, only records from these countries (ISO 3166 codes, e.g. "US")
host_trees <- character(0)           # candidate host trees: codes of Little's range maps (see README)
species_modules <- c("data")         # modules `make <module>` runs this species in when SPECIES is not given
riparian_layers <- FALSE             # add the riparian layers (streams, soil flooding, flood zones) to the where models
exclude_developed <- FALSE           # where model: train on natural habitat only (no mulch beds in towns; see Natural habitat below)

## GBIF observations (data module) ----------------------------------------------
gbif_years <- c(2014, 2025)       # observation years to download (NASA POWER covers them all)
gbif_max_uncertainty_m <- 30000   # drop records with a larger stated coordinate uncertainty (keeps
                                  # iNaturalist's obscured locations, fine for ~55 km weather cells)

## Reference data --------------------------------------------------------------
reference_raster_file <- "data/Example_reference_raster_025deg_resolution.tif" # 0.25 deg grid (duplicates)
grid_250km_file <- "data/reference_250km_grid/Grid_250km.shp"                  # 250 km grid (spatial bias, benchmark)

## Bias correction -------------------------------------------------------------
# Spatial bias (data module) and benchmark (when module): 250 km cells with more records than
# Q3 + k * IQR are downsampled to that threshold
outlier_iqr_multiplier <- 1.5
# Input of the when module: FALSE = spatially corrected records (data module); TRUE = also temporally
# corrected (when/01_benchmark_observation_effort.R + when/02_remove_temporal_bias.R,
# which need AgERA5 rasters). The paper found little difference between the two.
use_temporal_correction <- FALSE
# Benchmark taxon for observation effort (when/01_benchmark_observation_effort.R)
benchmark_file <- "data/0_Pinus_cleaned.csv"
benchmark_min_latitude <- 0                        # keep benchmark records north of this latitude
benchmark_random_dates <- c("2015-01-01", "2021-12-31") # range for the benchmark's random comparison dates

## Temporal pseudo-absences (when module) -------------------------------------
n_pseudo_absences <- 12 # random dates per observation, in the same year and place

## Weather ---------------------------------------------------------------------
# "power": NASA POWER point data, downloaded by the when module (light; not the paper's data)
# "era5":  AgERA5 rasters in era5_dir, as in the paper (see README)
weather_source <- "power"
power_dir <- "data/power"
era5_dir <- "data/era5"            # subfolders Tmean, Tmin, Tmax, Precip, Wind, Snow
era5_first_day <- "2014-01-01"     # date of the first raster in each era5_dir subfolder

## Static covariates (where module; optionally the when model) -----------------
# Topography, soil, climate and trees on a 30 arc-second (~1 km) grid over the records plus a buffer
static_dir <- "data/static"
static_buffer_deg <- 1
soil_variables <- c("phh2o", "soc", "nitrogen", "clay", "sand") # SoilGrids: pH, organic carbon, nitrogen, clay, sand
soil_depth <- "5-15cm"            # one of 0-5cm, 5-15cm, 15-30cm, 30-60cm, 60-100cm, 100-200cm
# Climate (both where models): annual mean temperature, December-February and March-May precipitation,
# and the share of precipitation falling in months with mean temperature <= snow_threshold_c (rain vs
# snow). From WorldClim 2.1 normals at 1 km (where) and PRISM 1991-2020 normals at 800 m (fine).
climate_layers <- c("tmean_annual", "precip_winter", "precip_spring", "snow_share")
snow_threshold_c <- 0
# Predictors the where models keep whatever the correlation filter says: other predictors that
# correlate above correlation_cutoff with one of these are dropped instead
where_keep_predictors <- c("precip_winter", "precip_spring")
# Snowpack (fine model only; SNODAS covers the conterminous US): mean April 1 snow water equivalent
snodas_years <- 2004:2024
# Riparian layers (R/riparian.R; species with riparian_layers <- TRUE): height above, distance to, and size of the
# nearest stream and the tree cover of its catchment; soil flooding frequency and drainage class (gNATSGO); fraction
# in FEMA's 1% annual chance flood zone and in GFPLAIN's floodplain. Soil and FEMA cover the conterminous US only,
# so set gbif_region to it. Streams start where the upslope area reaches stream_min_area_km2.
riparian_layer_names <- c("hand", "stream_dist", "stream_area", "upstream_forest", "flood_freq", "drainage_class",
  "fema_floodzone", "gfplain")
stream_min_area_km2 <- 2
# Names of the static layers, in file order (where/01_build_layers.R and fine/01_build_layers.R write them)
static_layer_names <- function(hosts = host_trees, snowpack = FALSE, riparian = riparian_layers) c(
  "elevation", "slope", "northness", "eastness", "tpi", "tri", "twi", paste0("soil_", soil_variables), "soil_fc", "soil_awc",
  climate_layers, if (snowpack) "snowpack_apr1",
  "tree_cover", if (length(hosts) > 0) c("host_n", paste0("host_", hosts)),
  if (riparian) riparian_layer_names)
# Add the static covariates to the "when" model. Same place, different dates, so they act
# only through interactions with the weather; FALSE reproduces the paper's predictor set.
when_static <- FALSE

## "When" model (when/07_train_models.R) --------------------------------------
# Weather predictors (when/05_extract_features_*.R) offered to the models, before the correlation filter
weather_predictors <- c('longitude', 'latitude', 'MET_1to2', 'MET_1to5', 'MET_5to10', 'MET_11to15', 'MET_16to20', 'MET_21to30', 'MET_31to40', 'MET_41to50', 'MET_51to60', 'MET_m1', 'MET_m2', 'MET_m3', 'MET_m4', 'MET_m5', 'MET_m6', 'MET_tr4', 'MET_tr3', 'MET_sm2', 'MET_year', 'gdd0_j', 'gdd7_j', 'gdd15_j', 'ccum5_j', 'ccum10_j', 'gdd2_90days', 'gdd2_60days', 'gdd2_30days', 'gdd2_1530days', 'gdd2_15days', 'gdd2_7days', 'ccum5_30days', 'PRE_1to2','PRE_1to4','PRE_5to8', 'PRE_9to12', 'PRE_13to16', 'PRE_1to8', 'PRE_9to16', 'PRE_17to24', 'PRE_25to32', 'PRE_33to47', 'PRE_48to62', 'PRE_m1', 'PRE_m2','PRE_m3',  'PRE_m4', 'PRE_m5', 'PRE_m6', 'PRE_m7', 'PRE_tr4', 'PRE_tr3', 'PRE_sm2', 'PRE_year', 'MIT_1to7','MIT_8to14', 'MIT_15to21', 'MAT_1to7', 'MAT_8to14', 'MAT_15to21', 'WIND_1to3', 'WIND_1to7', 'WIND_8to14', 'SNOW_1to5', 'SNOW_1to15', 'SNOW_15to30')
correlation_cutoff <- 0.8 # drop predictors until no pair has |r| above this
brt <- list(              # dismo::gbm.step
  tree.complexity = 3,
  learning.rate = 0.005,
  n.folds = 4,
  bag.fraction = 66,      # as in the original code; the paper says 66%, i.e. 0.66 (see README)
  max.trees = 7500
)
rf_ntree <- 2000          # randomForest trees; each tree uses equal numbers of observations and pseudo-absences

## Natural habitat (where module; species with exclude_developed <- TRUE) -------
# For species that also fruit on landscaping mulch and wood chips (R/developed.R). The where model then drops the
# records whose notes (GBIF occurrenceRemarks, e.g. iNaturalist descriptions) match substrate_pattern and those
# with more than developed_max_impervious % impervious surface (NLCD 2021, 30 m) within developed_radius_m; its
# background cells are tested the same way, and the maps leave out cells with a mean impervious surface above
# developed_map_max_impervious %. NLCD covers the conterminous US only.
developed_radius_m <- 100
developed_max_impervious <- 10
developed_map_max_impervious <- 20
substrate_pattern <- "mulch|wood ?chips?|woodchip|chip ?drop|flower ?bed|garden|landscap|lawn|\\byard\\b"
nlcd_dir <- "data/static/nlcd"                # NLCD downloads, shared by all species
gbif_remarks_file <- "data/gbif/gbif_remarks.csv" # notes of GBIF records, fetched once

## "Where" model (where module, ~1 km) -----------------------------------------
# Observation locations vs random background locations, on the static covariates
where_max_uncertainty_m <- 1000 # presences: only records this precise (or with no stated uncertainty)
where_background <- 10000 # random background cells in the study area
where_folds <- 4          # spatial cross-validation folds (250 km cells assigned at random)
where_brt <- list(tree.complexity = 3, learning.rate = 0.005, n.folds = 4, bag.fraction = 0.66, max.trees = 7500)
where_rf_ntree <- 1000
where_map_aggregate <- 5  # map on 5 x 5 cells of 30" (~4 km) to keep prediction time reasonable
where_map_quantiles <- c(0.10, 0.25, 0.50, 0.75) # Google Earth maps: colour classes start at these quantiles of the
                          # BRT suitability at the record cells; cells below the first are not drawn

## Fine-resolution "where" model (fine module, ~90 m) ---------------------------
# Trains at 3 arc-seconds (~90 m) on the records in fine_train_region and maps fine_map_region
# (a species file can set its own). Regions are c(lon min, lon max, lat min, lat max).
fine_train_region <- c(-124.5, -114.1, 32.5, 42.0) # California (bounding box)
fine_map_region <- c(-119.6, -116.0, 32.6, 35.0)   # southern California mountains: Transverse and Peninsular Ranges
fine_max_uncertainty_m <- 100 # presences: only records this precise (or with no stated uncertainty)
fine_background <- 10000  # random background cells in the training region
fine_block_deg <- 0.5     # spatial cross-validation blocks (~50 km)
fine_folds <- 4
fine_min_transfer_presences <- 5 # transfer test (fit outside the map region, test inside) only with this many presence cells inside
fine_dir <- "data/static/fine" # downloads (DEM, tree cover, PRISM, SNODAS: about 3 GB for California) and the layers
hansen_version <- "GFC-2024-v1.12" # Hansen Global Forest Change release (tree cover 2000, loss to 2024)

## Computing -------------------------------------------------------------------
seed <- 0                 # random seed
model_cores <- as.integer(Sys.getenv("SPORACLE_CORES", max(1, parallel::detectCores() - 1))) # override: make CORES=4 or SPORACLE_CORES; the when model fits its held-out years (and the where models their folds) in parallel
                          # on up to this many worker processes; 1 = sequential
cores_reserved <- 8       # AgERA5 feature extraction uses all CPU cores but this many (at least 1)
terra_memfrac <- 0.3      # share of RAM terra may use


## Species file ------------------------------------------------------------------
# Read last, so that it can override any setting above for this species
project_root <- if (requireNamespace("here", quietly = TRUE)) here::here() else getwd()
species_file <- file.path(project_root, "config", "species", paste0(species, ".R"))
if (!file.exists(species_file)) stop(sprintf("config: no species file config/species/%s.R", species))
source(species_file, local = TRUE)
for (v in c("scientific_name", "observations_file")) if (!exists(v, inherits = FALSE)) stop(sprintf("config/species/%s.R must set %s", species, v))
# Species name for figure titles, e.g. "M. snyderi"
species_name <- sub("^(\\w)\\w* ", "\\1. ", scientific_name)

## File names (derived from the settings above; normally no need to edit) -------
run_name <- paste0(species, "_no_spacetime_duplicates_and_spatial_bias_downsampled",
                   if (use_temporal_correction) "_and_temporal_bias_corrected" else "")
files <- list(
  dedup = sprintf("results/%s_no_spacetime_duplicates.csv", species),                                    # data/02_remove_duplicates.R
  spatial = sprintf("results/%s_no_spacetime_duplicates_and_spatial_bias_downsampled.csv", species),     # data/03_remove_spatial_bias.R
  benchmark_corrected = "results/Benchmark_taxa_no_duplicates_and_spatial_bias_corrected.csv",          # when/01_benchmark_observation_effort.R
  benchmark_predictors = "results/Benchmark_taxa_with_predictors_of_observation_effort.csv",            # when/01_benchmark_observation_effort.R
  temporal = sprintf("results/%s_no_spacetime_duplicates_and_spatial_bias_downsampled_and_temporal_bias_corrected.csv", species), # when/02_remove_temporal_bias.R
  prepared = sprintf("results/%s_prepared_for_features_extraction.csv", run_name),                      # when/03_add_random_dates.R
  power_index = sprintf("%s/cells_index_%s.csv", power_dir, run_name),                                  # when/04_download_power_weather.R
  features = sprintf("results/Extracted_features_%s%s.csv", if (weather_source == "power") "POWER_" else "", run_name), # when/05_extract_features_*.R
  predictions_dir = sprintf("results/predictions_%s_%s%s", run_name, weather_source, if (when_static) "_static" else ""), # when/07_train_models.R
  static_layers = sprintf("%s/%s_static_layers.tif", static_dir, species),                              # where/01_build_layers.R
  where_dir = sprintf("results/where_%s", species),                                                    # where/02_train_model.R
  fine_layers = sprintf("%s/%s_fine_layers.tif", fine_dir, species),                                  # fine/01_build_layers.R
  fine_dir_out = sprintf("results/fine_%s", species)                                                   # fine/02_train_model.R
)
files$when_input <- if (use_temporal_correction) files$temporal else files$spatial
files$features_static <- sub("\\.csv$", "_static.csv", files$features)                                 # when/06_add_static_covariates.R
files$model_input <- if (when_static) files$features_static else files$features                         # when/07_train_models.R input

if (!weather_source %in% c("power", "era5")) stop("config: weather_source must be \"power\" or \"era5\"")

# Absolute path for a project-relative setting (scripts call this after library(here))
from_root <- function(path) if (grepl("^([A-Za-z]:)?[/\\]", path)) path else here::here(path)
# Figure file, e.g. figure_file("data_duplicates") -> figures/C_tubaeformis_data_duplicates.pdf
figure_file <- function(name) here::here("figures", sprintf("%s_%s.pdf", species, name))

# `Rscript config/settings.R` prints the settings the Makefile needs, as make variables;
# with --species-lists, the species each module runs when SPECIES is not given
if (sys.nframe() == 0 && "--species-lists" %in% commandArgs(trailingOnly = TRUE)) {
  species_modules_of <- function(f) { e <- new.env(); e$species_modules <- "data"; sys.source(f, e); e$species_modules }
  files_all <- list.files(file.path(project_root, "config", "species"), pattern = "\\.R$", full.names = TRUE)
  labels <- sub("\\.R$", "", basename(files_all))
  member <- lapply(files_all, species_modules_of)
  for (m in c("data", "when", "where", "fine"))
    cat(sprintf("SPECIES_%s := %s\n", m, paste(labels[sapply(member, function(x) m %in% x)], collapse = " ")))
} else if (sys.nframe() == 0) {
  make_vars <- c(
    OBSERVATIONS = observations_file, REFERENCE_RASTER = reference_raster_file, GRID_250KM = grid_250km_file,
    BENCHMARK = benchmark_file, WEATHER = weather_source, ERA5_DIR = era5_dir, POWER_DIR = power_dir,
    DEDUP = files$dedup, SPATIAL = files$spatial, TEMPORAL = files$temporal, WHEN_INPUT = files$when_input,
    PREPARED = files$prepared, POWER_DONE = files$power_index, FEATURES = files$features,
    GBIF = if (gbif_download) "yes" else "no", STATIC_LAYERS = files$static_layers,
    FEATURES_STATIC = files$features_static, MODEL_INPUT = files$model_input,
    WHEN_DONE = file.path(files$predictions_dir, "AUC.csv"),
    WHERE_DONE = file.path(files$where_dir, "brt_model.rds"),
    WHERE_RESPONSE = file.path(files$where_dir, "response_summary.csv"),
    WHERE_MAP = file.path(files$where_dir, "google_earth", paste0(species, "_habitat.kml")),
    FINE_LAYERS = files$fine_layers,
    FINE_DONE = file.path(files$fine_dir_out, "brt_model.rds"),
    FINE_MAP = file.path(files$fine_dir_out, "google_earth", paste0(species, "_fine_habitat.kml")))
  if (any(grepl(" ", make_vars))) stop("config: paths used by the Makefile must not contain spaces")
  cat(sprintf("%s := %s\n", names(make_vars), make_vars), sep = "")
}
