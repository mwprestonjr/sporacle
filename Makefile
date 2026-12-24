# Sporacle pipeline. Run from the project root.
#   make install   add the CRAN-only packages (cran-packages.txt) to the active R
#   make test      check packages and run the steps that work on the bundled data (Sc1, Sc2, Sc5)
#   make weather   Sc5B: download NASA POWER point weather for the records (WEATHER=power)
#   make features  Sc6B features from NASA POWER, or Sc6 from AgERA5 rasters with WEATHER=era5
#   make train     Sc7 model training and evaluation
#   make pipeline  full workflow: Sc1 -> Sc2 -> Sc5 -> (Sc5B) -> Sc6/Sc6B -> Sc7
#
# WEATHER=power (default) uses NASA POWER point data, downloaded on demand;
# WEATHER=era5 uses AgERA5 rasters in ERA5_DIR (see README).
#
# Activate the conda environment first (conda activate sporacle), or point
# RSCRIPT at another R, e.g. make test RSCRIPT="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"

RSCRIPT ?= Rscript
WEATHER ?= power
ERA5_DIR ?= data/era5
POWER_DIR ?= data/power
export ERA5_DIR POWER_DIR

# Git Bash sets TMPDIR to a /c/... path that native Windows R cannot use; R then
# falls back to TMP/TEMP, which MSYS converts back to Windows paths.
ifeq ($(OS),Windows_NT)
unexport TMPDIR
endif

PREFIX  := results/C_tubaeformis_no_spacetime_duplicates
DEDUP   := $(PREFIX).csv
SPATIAL := $(PREFIX)_and_spatial_bias_downsampled.csv
TEMPORAL := $(PREFIX)_and_spatial_bias_downsampled_and_temporal_bias_corrected.csv
PREPARED := $(PREFIX)_and_spatial_bias_downsampled_prepared_for_features_extraction.csv
POWER_DONE := $(POWER_DIR)/cells_index.csv
FEATURES_ERA5  := results/Extracted_features_C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv
FEATURES_POWER := results/Extracted_features_POWER_C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv

ifeq ($(WEATHER),era5)
FEATURES := $(FEATURES_ERA5)
WEATHER_CHECK := era5-check
else ifeq ($(WEATHER),power)
FEATURES := $(FEATURES_POWER)
WEATHER_CHECK :=
else
$(error WEATHER must be power or era5, not '$(WEATHER)')
endif
# Sc7 reads this file from results/
export FEATURES_FILE := $(notdir $(FEATURES))

.PHONY: all help install check test dedup spatial temporal prepare weather features train pipeline era5-check clean

all: help

help:
	@sed -n '2,/^$$/p' Makefile

install:
	"$(RSCRIPT)" install.R

check:
	"$(RSCRIPT)" install.R --check

# Step 1: remove space-time duplicates
dedup: $(DEDUP)
$(DEDUP): data/0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv data/Example_reference_raster_025deg_resolution.tif
	"$(RSCRIPT)" "scripts/Sc1.Removal_of_duplicates_from_event_observation_data.R"

# Step 2: downsample spatially over-recorded 250 km cells
spatial: $(SPATIAL)
$(SPATIAL): $(DEDUP) data/reference_250km_grid/Grid_250km.shp
	"$(RSCRIPT)" "scripts/Sc2.Remove_spatial_bias.R"

# Steps 3+4 (optional): temporal bias correction. Run in one R session because
# Sc4 uses the GLM (Bench_log) fitted by Sc3. Needs ERA5 Tmean/Precip/Wind.
temporal: $(TEMPORAL)
$(TEMPORAL): $(SPATIAL) data/0_Pinus_cleaned.csv | era5-check
	"$(RSCRIPT)" -e 'source("scripts/Sc3.Benchmark_baseline_for_temporal_observation_effort (optional).R"); source("scripts/Sc4.Remove_temporal_bias (optional).R")'

# Step 5: add 12 random-date pseudo-absences per observation
prepare: $(PREPARED)
$(PREPARED): $(SPATIAL)
	"$(RSCRIPT)" "scripts/Sc5.Generate_dataset_of_events_and_random_dates_for_extracting_values_of_weather_predictors.R"

# Step 5B: download NASA POWER daily weather for each grid cell with records.
# Cached per cell in $(POWER_DIR)/cells, so a rerun only fetches what is missing.
weather: $(POWER_DONE)
$(POWER_DONE): $(PREPARED)
	"$(RSCRIPT)" "scripts/Sc5B.Download_point_weather_NASA_POWER.R"

# Step 6: extract weather features
features: $(FEATURES)
# ...from AgERA5 rasters (needs all six variables in ERA5_DIR)
$(FEATURES_ERA5): $(PREPARED) | era5-check
	"$(RSCRIPT)" "scripts/Sc6.Extract_features_for_each_data_point.R"
# ...from NASA POWER point weather
$(FEATURES_POWER): $(PREPARED) $(POWER_DONE)
	"$(RSCRIPT)" "scripts/Sc6B.Extract_features_from_point_weather.R"

# Step 7: leave-one-year-out BRT, RF and ensemble models
train: $(FEATURES)
	"$(RSCRIPT)" "scripts/Sc7.Train predictive models.R"

# Full workflow. Checks packages (and ERA5 data when WEATHER=era5) before running
# anything, then builds every step that is missing or out of date. Sc3/Sc4 are left
# out because Sc5 reads the spatially corrected file; run `make temporal` for them.
pipeline: check $(WEATHER_CHECK)
	$(MAKE) train

era5-check:
	@for v in Tmean Tmin Tmax Precip Wind Snow; do \
	  [ -d "$(ERA5_DIR)/$$v" ] || { echo "Missing $(ERA5_DIR)/$$v - set ERA5_DIR to your ERA5 raster folder (see README)"; exit 1; }; \
	done

# Smoke test: packages load, then the steps that need only the bundled data
test: check $(PREPARED)
	"$(RSCRIPT)" -e 'f <- c("$(DEDUP)", "$(SPATIAL)", "$(PREPARED)"); for (x in f) { d <- read.csv(x); stopifnot(nrow(d) > 0); cat(sprintf("%6d rows  %s\n", nrow(d), x)) }; d <- read.csv(f[3]); stopifnot(setequal(unique(d$$dependent), 0:1)); cat("test passed\n")'

clean:
	find results -type f ! -name .gitkeep -delete
	rm -rf figures Rplots.pdf
