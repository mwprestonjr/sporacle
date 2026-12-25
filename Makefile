# Sporacle pipeline. Run from the project root.
#   make install   add the CRAN-only packages (cran-packages.txt) to the active R
#   make test      check packages and run the steps that work on the bundled data (Sc1, Sc2, Sc5)
#   make weather   Sc5B: download NASA POWER point weather for the records
#   make features  Sc6B features from NASA POWER, or Sc6 from AgERA5 rasters
#   make train     Sc7 model training and evaluation
#   make pipeline  full workflow: Sc1 -> Sc2 -> (Sc3+Sc4) -> Sc5 -> (Sc5B) -> Sc6/Sc6B -> Sc7
#
# Extension (static covariates and the "where" model):
#   make observations  Sc0: download the species' records from GBIF (GBIF species only)
#   make static        Sc5C: topography, soil and tree layers for the study area
#   make where         Sc9: "where" model on the static layers
#   make where-response  Sc9B: partial dependence of the where model (ideal value of each covariate)
#   make where-map     Sc9C: ~1 km habitat map as a Google Earth overlay
#   make fine-map      Sc10A-C: ~90 m model trained on California, mapped on the species's region in fine_map_regions
#   make morels        pipeline, where model, its partial dependence and Google Earth map for both morels
#
# Settings (species, weather source, temporal correction, model parameters)
# live in config.R. Editing it reruns the steps that depend on it.
# SPECIES=<label> runs another species from config.R without editing it,
# e.g. make where SPECIES=M_snyderi
# CORES=<n> sets how many worker processes Sc7 and Sc9 use (model_cores), e.g. make morels CORES=4
#
# Activate the conda environment first (conda activate sporacle), or point
# RSCRIPT at another R, e.g. make test RSCRIPT="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"

RSCRIPT ?= Rscript

# Species override, passed to config.R
ifneq ($(SPECIES),)
export SPORACLE_SPECIES := $(SPECIES)
endif
# Worker-process override for Sc7 and Sc9 (model_cores in config.R)
ifneq ($(CORES),)
export SPORACLE_CORES := $(CORES)
endif

# Git Bash sets TMPDIR to a /c/... path that native Windows R cannot use; R then
# falls back to TMP/TEMP, which MSYS converts back to Windows paths.
ifeq ($(OS),Windows_NT)
unexport TMPDIR
endif

# File names and settings from config.R (regenerated whenever config.R changes).
# Defines OBSERVATIONS, REFERENCE_RASTER, GRID_250KM, BENCHMARK, WEATHER, ERA5_DIR,
# POWER_DIR, DEDUP, SPATIAL, TEMPORAL, SC5_INPUT, PREPARED, POWER_DONE, FEATURES, GBIF,
# STATIC_LAYERS, FEATURES_STATIC, MODEL_INPUT and WHERE_DONE. One file per SPECIES override.
CONFIG_MK := results/.config$(if $(SPECIES),_$(SPECIES)).mk
include $(CONFIG_MK)
$(CONFIG_MK): config.R
	"$(RSCRIPT)" config.R > $@.tmp && mv $@.tmp $@

ifeq ($(WEATHER),era5)
WEATHER_CHECK := era5-check
FEATURE_INPUTS := $(PREPARED) | era5-check
FEATURE_SCRIPT := scripts/Sc6.Extract_features_for_each_data_point.R
else
WEATHER_CHECK :=
FEATURE_INPUTS := $(PREPARED) $(POWER_DONE)
FEATURE_SCRIPT := scripts/Sc6B.Extract_features_from_point_weather.R
endif

.PHONY: all help install check test observations dedup spatial temporal prepare weather features train pipeline static static-features where where-response where-map fine-layers fine-where fine-map morels era5-check clean

all: help

help:
	@sed -n '2,/^$$/p' Makefile

install:
	"$(RSCRIPT)" install.R

check:
	"$(RSCRIPT)" install.R --check

# Step 0 (GBIF species only): download the observation records. Runs only when the
# file is missing; delete it to download again.
observations: $(OBSERVATIONS)
ifeq ($(GBIF),yes)
$(OBSERVATIONS):
	"$(RSCRIPT)" "scripts/Sc0.Download_observations_GBIF.R"
endif

# Step 1: remove space-time duplicates
dedup: $(DEDUP)
$(DEDUP): $(OBSERVATIONS) $(REFERENCE_RASTER) config.R
	"$(RSCRIPT)" "scripts/Sc1.Removal_of_duplicates_from_event_observation_data.R"

# Step 2: downsample spatially over-recorded 250 km cells
spatial: $(SPATIAL)
$(SPATIAL): $(DEDUP) $(GRID_250KM) config.R
	"$(RSCRIPT)" "scripts/Sc2.Remove_spatial_bias.R"

# Steps 3+4 (optional, use_temporal_correction in config.R): temporal bias correction.
# Run in one R session because Sc4 uses the GLM (Bench_log) fitted by Sc3. Needs AgERA5 rasters.
temporal: $(TEMPORAL)
$(TEMPORAL): $(SPATIAL) $(BENCHMARK) config.R | era5-check
	"$(RSCRIPT)" -e 'source("scripts/Sc3.Benchmark_baseline_for_temporal_observation_effort (optional).R"); source("scripts/Sc4.Remove_temporal_bias (optional).R")'

# Step 5: add random-date pseudo-absences to each observation
prepare: $(PREPARED)
$(PREPARED): $(SC5_INPUT) config.R
	"$(RSCRIPT)" "scripts/Sc5.Generate_dataset_of_events_and_random_dates_for_extracting_values_of_weather_predictors.R"

# Step 5B: download NASA POWER daily weather for each grid cell with records.
# Cached per cell in POWER_DIR/cells, so a rerun only fetches what is missing.
weather: $(POWER_DONE)
$(POWER_DONE): $(PREPARED) config.R
	"$(RSCRIPT)" "scripts/Sc5B.Download_point_weather_NASA_POWER.R"

# Step 6: extract weather features (Sc6B from NASA POWER, or Sc6 from AgERA5 rasters)
features: $(FEATURES)
$(FEATURES): $(FEATURE_INPUTS)
	"$(RSCRIPT)" "$(FEATURE_SCRIPT)"

# Step 5C (extension): static layers (topography, soil, trees) for the study area
static: $(STATIC_LAYERS)
$(STATIC_LAYERS): $(DEDUP) config.R scripts/static_helpers.R
	"$(RSCRIPT)" "scripts/Sc5C.Build_static_layers.R"

# Step 6C (extension): add the static covariates to the weather features (used when when_static = TRUE)
static-features: $(FEATURES_STATIC)
$(FEATURES_STATIC): $(FEATURES) $(STATIC_LAYERS)
	"$(RSCRIPT)" "scripts/Sc6C.Add_static_covariates.R"

# Step 7: leave-one-year-out BRT, RF and ensemble models
train: $(MODEL_INPUT)
	"$(RSCRIPT)" "scripts/Sc7.Train predictive models.R"

# Full workflow. Checks packages (and AgERA5 rasters when needed) before running
# anything, then builds every step that is missing or out of date.
pipeline: check $(WEATHER_CHECK)
	$(MAKE) train

# Step 9 (extension): "where" model, observation locations vs random background
where: $(WHERE_DONE)
$(WHERE_DONE): $(SPATIAL) $(STATIC_LAYERS) config.R
	"$(RSCRIPT)" "scripts/Sc9.Train_where_model.R"

# Step 9B (extension): partial dependence of the where model's final BRT
where-response: $(WHERE_RESPONSE)
$(WHERE_RESPONSE): $(WHERE_DONE)
	"$(RSCRIPT)" "scripts/Sc9B.Where_partial_dependence.R"

# Step 9C (extension): the final BRT predicted on every 30" cell, as a Google Earth overlay
where-map: $(WHERE_MAP)
$(WHERE_MAP): $(WHERE_DONE)
	"$(RSCRIPT)" "scripts/Sc9C.Map_where_Google_Earth.R"

# Steps 10A-10C (extension): fine-resolution where model (fine_* settings in config.R)
fine-layers: $(FINE_LAYERS)
$(FINE_LAYERS): config.R scripts/static_helpers.R
	"$(RSCRIPT)" "scripts/Sc10A.Build_fine_layers.R"
fine-where: $(FINE_DONE)
$(FINE_DONE): $(FINE_LAYERS) $(OBSERVATIONS) config.R
	"$(RSCRIPT)" "scripts/Sc10B.Train_fine_where_model.R"
fine-map: $(FINE_MAP)
$(FINE_MAP): $(FINE_DONE)
	"$(RSCRIPT)" "scripts/Sc10C.Map_fine_Google_Earth.R"

# Both morels: "when" model (pipeline) and "where" model
morels: check
	$(MAKE) train where where-response where-map SPECIES=M_snyderi
	$(MAKE) train where where-response where-map SPECIES=M_americana

era5-check:
	@for v in Tmean Tmin Tmax Precip Wind Snow; do \
	  [ -d "$(ERA5_DIR)/$$v" ] || { echo "Missing $(ERA5_DIR)/$$v - set era5_dir in config.R to your AgERA5 raster folder (see README)"; exit 1; }; \
	done

# Smoke test: packages load, then the steps that need only the bundled data
test: check $(PREPARED)
	"$(RSCRIPT)" -e 'f <- c("$(DEDUP)", "$(SC5_INPUT)", "$(PREPARED)"); for (x in f) { d <- read.csv(x); stopifnot(nrow(d) > 0); cat(sprintf("%6d rows  %s\n", nrow(d), x)) }; d <- read.csv(f[3]); stopifnot(setequal(unique(d$$dependent), 0:1)); cat("test passed\n")'

clean:
	find results -mindepth 1 ! -name .gitkeep -delete
	rm -rf figures Rplots.pdf
