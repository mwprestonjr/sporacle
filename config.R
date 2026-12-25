# Sporacle settings. Every script in scripts/ sources this file, and the
# Makefile reads its file names (via `Rscript config.R`), so this is the one
# place to change the species, inputs and model settings.
#
# Paths are relative to the project root unless absolute. Base R only: no
# packages are needed to read this file.

## Species ---------------------------------------------------------------------
# Observation records for each species label (letters, digits and underscores; used in
# every output file name), with columns ID, Species, latitude, longitude, day, month, year.
observation_files <- c(
  C_tubaeformis = "data/0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv", # bundled
  P_japonica = "data/0_Pjaponica_visually_checked_but_no_automated_cleaning.csv",       # bundled
  M_snyderi = "data/gbif/0_M_snyderi_GBIF.csv",    # downloaded from GBIF by Sc0 (see gbif_species)
  M_americana = "data/gbif/0_M_americana_GBIF.csv",
  C_californicus = "data/gbif/0_C_californicus_GBIF.csv",
  B_rexveris = "data/gbif/0_B_rexveris_GBIF.csv"
)
# Species to run. `make ... SPECIES=M_snyderi` overrides it for one run.
species <- Sys.getenv("SPORACLE_SPECIES", "C_tubaeformis")
if (!species %in% names(observation_files)) stop(sprintf("config.R: no observation file for species \"%s\"", species))
observations_file <- observation_files[[species]]

## GBIF observations (Sc0) -----------------------------------------------------
# Species downloaded from GBIF rather than bundled, with their scientific names
gbif_species <- c(M_snyderi = "Morchella snyderi", M_americana = "Morchella americana",
                  C_californicus = "Cantharellus californicus", B_rexveris = "Boletus rex-veris")
# Species name for figure titles: "M. snyderi" from the GBIF scientific name, else from the label
species_name <- if (species %in% names(gbif_species)) sub("^(\\w)\\w* ", "\\1. ", gbif_species[[species]]) else gsub("_", ". ", species)
gbif_years <- c(2014, 2025)       # observation years to download (NASA POWER covers them all)
# Region to download for each, as lon_min, lon_max, lat_min, lat_max: North America, which
# Little's host-tree maps cover (a few M. americana records are from Europe)
gbif_regions <- list(M_snyderi = c(-170, -50, 15, 75), M_americana = c(-170, -50, 15, 75),
                     C_californicus = c(-170, -50, 15, 75), B_rexveris = c(-170, -50, 15, 75))
gbif_max_uncertainty_m <- 30000   # drop records with a larger stated coordinate uncertainty (keeps
                                  # iNaturalist's obscured locations, fine for ~55 km weather cells)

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

## Static covariates (Sc5C, Sc6C, Sc9) -----------------------------------------
# Topography, soil, climate and trees on a 30 arc-second (~1 km) grid over the records plus a buffer
static_dir <- "data/static"
static_buffer_deg <- 1
soil_variables <- c("phh2o", "soc", "nitrogen", "clay", "sand") # SoilGrids: pH, organic carbon, nitrogen, clay, sand
soil_depth <- "5-15cm"            # one of 0-5cm, 5-15cm, 15-30cm, 30-60cm, 60-100cm, 100-200cm
# Climate (both where models): annual mean temperature, December-February and March-May precipitation,
# and the share of precipitation falling in months with mean temperature <= snow_threshold_c (rain vs
# snow). From WorldClim 2.1 normals at 1 km (Sc5C) and PRISM 1991-2020 normals at 800 m (Sc10A).
climate_layers <- c("tmean_annual", "precip_winter", "precip_spring", "snow_share")
snow_threshold_c <- 0
# Predictors the where models keep whatever the correlation filter says: other predictors that
# correlate above correlation_cutoff with one of these are dropped instead
where_keep_predictors <- c("precip_winter", "precip_spring")
# Snowpack (fine model only; SNODAS covers the conterminous US): mean April 1 snow water equivalent
snodas_years <- 2004:2024
# Candidate host trees per species: codes of Little's range maps (see README). Edit freely.
host_trees <- list(
  M_snyderi = c("pseumenz", "pinupond", "abiegran", "abieconc", "lariocci"),  # Douglas-fir, ponderosa pine, grand fir, white fir, western larch
  M_americana = c("ulmuamer", "ulmurubr", "fraxamer", "fraxpenn", "lirituli", "popudelt", "platocci"), # elms, ashes, tulip tree, cottonwood, sycamore
  C_californicus = c("queragri", "querloba", "querdoug", "querwisl", "querchry", "querkell", "querenge"), # coast live, valley, blue, interior live, canyon live, black and Engelmann oak
  B_rexveris = c("abieconc", "abiemagn", "pinupond", "pinujeff", "pinulamb") # white and red fir; ponderosa, Jeffrey and sugar pine
)
# Names of the static layers, in file order (Sc5C writes them; Sc6C, Sc7 and Sc9 read them)
static_layer_names <- function(hosts = host_trees[[species]], snowpack = FALSE) c(
  "elevation", "slope", "northness", "eastness", "tpi", "tri", paste0("soil_", soil_variables),
  climate_layers, if (snowpack) "snowpack_apr1",
  "tree_cover", if (length(hosts) > 0) c("host_n", paste0("host_", hosts)))
# Add the static covariates to the "when" model (Sc7). Same place, different dates, so they act
# only through interactions with the weather; FALSE reproduces the paper's predictor set.
when_static <- FALSE

## Models (Sc7) ----------------------------------------------------------------
# Weather predictors (Sc6/Sc6B) offered to the models, before the correlation filter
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

## "Where" model (Sc9) ---------------------------------------------------------
# Observation locations vs random background locations, on the static covariates
where_max_uncertainty_m <- 1000 # presences: only records this precise (or with no stated uncertainty)
where_background <- 10000 # random background cells in the study area
where_folds <- 4          # spatial cross-validation folds (250 km cells assigned at random)
where_brt <- list(tree.complexity = 3, learning.rate = 0.005, n.folds = 4, bag.fraction = 0.66, max.trees = 7500)
where_rf_ntree <- 1000
where_map_aggregate <- 5  # map on 5 x 5 cells of 30" (~4 km) to keep prediction time reasonable
where_map_quantiles <- c(0.10, 0.25, 0.50, 0.75) # Sc9C Google Earth map: colour classes start at these quantiles of the
                          # BRT suitability at the record cells; cells below the first are not drawn

## Fine-resolution "where" model (Sc10A-Sc10C) -----------------------------------
# Trains at 3 arc-seconds (~90 m) on the records in fine_train_region and maps the species' region
# in fine_map_regions.
# Regions are c(lon min, lon max, lat min, lat max). Meant for California species (M_snyderi,
# C_californicus, B_rexveris).
fine_train_region <- c(-124.5, -114.1, 32.5, 42.0) # California (bounding box)
fine_map_regions <- list(    # region to map, per species; species not listed get "default"
  default = c(-119.6, -116.0, 32.6, 35.0),   # southern California mountains: Transverse and Peninsular Ranges
  B_rexveris = c(-121.5, -117.5, 35.5, 40.5) # Sierra Nevada (no B. rex-veris records in southern California)
)
fine_map_region <- if (species %in% names(fine_map_regions)) fine_map_regions[[species]] else fine_map_regions$default
fine_max_uncertainty_m <- 100 # presences: only records this precise (or with no stated uncertainty)
fine_background <- 10000  # random background cells in the training region
fine_block_deg <- 0.5     # spatial cross-validation blocks (~50 km)
fine_folds <- 4
fine_min_transfer_presences <- 5 # transfer test (fit outside the map region, test inside) only with this many presence cells inside
fine_dir <- "data/static/fine" # downloads (DEM, tree cover, PRISM, SNODAS: about 3 GB for California) and the layers
hansen_version <- "GFC-2024-v1.12" # Hansen Global Forest Change release (tree cover 2000, loss to 2024)

## Computing -------------------------------------------------------------------
seed <- 0                 # random seed for Sc2-Sc7
model_cores <- as.integer(Sys.getenv("SPORACLE_CORES", max(1, parallel::detectCores() - 1))) # override: make CORES=4 or SPORACLE_CORES; Sc7 fits the held-out years (and Sc9 its folds) in parallel
                          # on up to this many worker processes; 1 = sequential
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
  predictions_dir = sprintf("results/predictions_%s_%s%s", run_name, weather_source, if (when_static) "_static" else ""), # Sc7
  static_layers = sprintf("%s/%s_static_layers.tif", static_dir, species),                              # Sc5C
  where_dir = sprintf("results/where_%s", species),                                                    # Sc9
  fine_layers = sprintf("%s/%s_fine_layers.tif", fine_dir, species),                                  # Sc10A
  fine_dir_out = sprintf("results/fine_%s", species)                                                   # Sc10B
)
files$sc5_input <- if (use_temporal_correction) files$temporal else files$spatial
files$features_static <- sub("\\.csv$", "_static.csv", files$features)                                 # Sc6C
files$model_input <- if (when_static) files$features_static else files$features                         # Sc7 input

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
    PREPARED = files$prepared, POWER_DONE = files$power_index, FEATURES = files$features,
    GBIF = if (species %in% names(gbif_species)) "yes" else "no", STATIC_LAYERS = files$static_layers,
    FEATURES_STATIC = files$features_static, MODEL_INPUT = files$model_input,
    WHERE_DONE = file.path(files$where_dir, "brt_model.rds"),
    WHERE_RESPONSE = file.path(files$where_dir, "response_summary.csv"),
    WHERE_MAP = file.path(files$where_dir, "google_earth", paste0(species, "_habitat.kml")),
    FINE_LAYERS = files$fine_layers,
    FINE_DONE = file.path(files$fine_dir_out, "brt_model.rds"),
    FINE_MAP = file.path(files$fine_dir_out, "google_earth", paste0(species, "_fine_habitat.kml")))
  if (any(grepl(" ", make_vars))) stop("config.R: paths used by the Makefile must not contain spaces")
  cat(sprintf("%s := %s\n", names(make_vars), make_vars), sep = "")
}
