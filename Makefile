# Sporacle pipeline. Run from the project root.
#   make data      GBIF download, duplicate removal, spatial-bias downsampling (modules/data)
#   make when      the paper's timing model: random dates, weather, features, training (modules/when)
#   make where     ~1 km habitat model: layers, model, partial dependence, Google Earth map (modules/where)
#   make fine      ~90 m habitat model: layers, model, Google Earth map (modules/fine)
#   make install   add the CRAN-only packages (cran-packages.txt) to the active R
#   make check     check that the packages load
#   make test      run the steps that work on the bundled data (C_tubaeformis)
#   make clean     delete results/ and figures/
#
# SPECIES=<label> runs one species or several (config/species/<label>.R), e.g.
#   make where SPECIES=M_snyderi    make fine SPECIES="C_californicus B_rexveris"
# Without SPECIES, a module runs every species whose file lists it in species_modules.
# CORES=<n> sets the worker processes of the model fits (model_cores), e.g. make when CORES=4
# Each module runs only the steps whose inputs changed.
#
# Activate the conda environment first (conda activate sporacle), or point
# RSCRIPT at another R, e.g. make test RSCRIPT="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"

RSCRIPT ?= Rscript
SETTINGS := config/settings.R
MODULES := data when where fine

# Worker-process override (model_cores in config/settings.R)
ifneq ($(CORES),)
export SPORACLE_CORES := $(CORES)
endif

# Git Bash sets TMPDIR to a /c/... path that native Windows R cannot use; R then
# falls back to TMP/TEMP, which MSYS converts back to Windows paths.
ifeq ($(OS),Windows_NT)
unexport TMPDIR
endif

# The commands below need a Unix shell. On Windows, make uses sh.exe if one is on PATH and cmd.exe
# otherwise, where $0 is not expanded: stop with a clear message instead of failing on mv or sed.
ifeq ($(OS),Windows_NT)
ifeq ($(shell echo $$0),$$0)
$(error make found no Unix shell (sh.exe) on PATH. Install the Windows tools into the environment: conda env update -n sporacle -f environment-windows.yml, then activate it again (or run make from Git Bash))
endif
endif

.PHONY: all help install check test clean era5-check $(MODULES)

all: help

help:
	@sed -n '2,/^$$/p' Makefile

install:
	"$(RSCRIPT)" install.R

check:
	"$(RSCRIPT)" install.R --check

clean:
	find results -mindepth 1 ! -name .gitkeep -delete
	rm -rf figures Rplots.pdf

ifneq ($(words $(SPECIES)),1)
# No species or several: run each module once per species
SPECIES_MK := results/.species.mk
include $(SPECIES_MK)
$(SPECIES_MK): $(SETTINGS) $(wildcard config/species/*.R)
	"$(RSCRIPT)" $(SETTINGS) --species-lists > $@.tmp && mv $@.tmp $@

$(MODULES):
	@for sp in $(or $(SPECIES),$(SPECIES_$@)); do echo "== make $@ SPECIES=$$sp"; $(MAKE) --no-print-directory $@ SPECIES=$$sp || exit 1; done

test:
	$(MAKE) --no-print-directory test SPECIES=C_tubaeformis

else
# One species ----------------------------------------------------------------------
export SPORACLE_SPECIES := $(SPECIES)
SPECIES_FILE := config/species/$(SPECIES).R
CONFIG := $(SETTINGS) $(SPECIES_FILE)

# File names and settings for this species (regenerated whenever its settings change):
# OBSERVATIONS, DEDUP, SPATIAL, PREPARED, FEATURES, WHEN_DONE, STATIC_LAYERS, WHERE_DONE, ...
CONFIG_MK := results/.config_$(SPECIES).mk
include $(CONFIG_MK)
$(CONFIG_MK): $(CONFIG)
	"$(RSCRIPT)" $(SETTINGS) > $@.tmp && mv $@.tmp $@

ifeq ($(WEATHER),era5)
FEATURE_INPUTS := $(PREPARED) | era5-check
FEATURE_SCRIPT := modules/when/05_extract_features_era5.R
else
FEATURE_INPUTS := $(PREPARED) $(POWER_DONE)
FEATURE_SCRIPT := modules/when/05_extract_features_power.R
endif

data: $(SPATIAL)
when: check $(WHEN_DONE)
where: $(WHERE_RESPONSE) $(WHERE_MAP)
fine: $(FINE_MAP)

## data ---------------------------------------------------------------------------
# GBIF species only: download the records when the file is missing (delete it to download again)
ifeq ($(GBIF),yes)
$(OBSERVATIONS):
	"$(RSCRIPT)" modules/data/01_download_gbif.R
endif
$(DEDUP): $(OBSERVATIONS) $(REFERENCE_RASTER) $(CONFIG)
	"$(RSCRIPT)" modules/data/02_remove_duplicates.R
$(SPATIAL): $(DEDUP) $(GRID_250KM) $(CONFIG)
	"$(RSCRIPT)" modules/data/03_remove_spatial_bias.R

## when ---------------------------------------------------------------------------
# Optional temporal bias correction (use_temporal_correction; needs AgERA5 rasters). One R
# session, because 02_remove_temporal_bias.R uses the GLM that 01_benchmark_observation_effort.R fits.
$(TEMPORAL): $(SPATIAL) $(BENCHMARK) $(CONFIG) | era5-check
	"$(RSCRIPT)" -e 'source("modules/when/01_benchmark_observation_effort.R"); source("modules/when/02_remove_temporal_bias.R")'
$(PREPARED): $(WHEN_INPUT) $(CONFIG)
	"$(RSCRIPT)" modules/when/03_add_random_dates.R
# NASA POWER weather, cached per cell in POWER_DIR/cells, so a rerun only fetches what is missing
$(POWER_DONE): $(PREPARED) $(CONFIG)
	"$(RSCRIPT)" modules/when/04_download_power_weather.R
$(FEATURES): $(FEATURE_INPUTS)
	"$(RSCRIPT)" $(FEATURE_SCRIPT)
# Static covariates added to the features (when_static = TRUE)
$(FEATURES_STATIC): $(FEATURES) $(STATIC_LAYERS)
	"$(RSCRIPT)" modules/when/06_add_static_covariates.R
$(WHEN_DONE): $(MODEL_INPUT) $(CONFIG)
	"$(RSCRIPT)" modules/when/07_train_models.R

## where --------------------------------------------------------------------------
$(STATIC_LAYERS): $(DEDUP) $(CONFIG) R/layers.R R/riparian.R R/priority_flood.c
	"$(RSCRIPT)" modules/where/01_build_layers.R
$(WHERE_DONE): $(SPATIAL) $(STATIC_LAYERS) $(CONFIG) R/developed.R
	"$(RSCRIPT)" modules/where/02_train_model.R
$(WHERE_RESPONSE): $(WHERE_DONE)
	"$(RSCRIPT)" modules/where/03_partial_dependence.R
$(WHERE_MAP): $(WHERE_DONE)
	"$(RSCRIPT)" modules/where/04_map_google_earth.R

## fine ---------------------------------------------------------------------------
$(FINE_LAYERS): $(CONFIG) R/layers.R R/riparian.R R/priority_flood.c
	"$(RSCRIPT)" modules/fine/01_build_layers.R
$(FINE_DONE): $(FINE_LAYERS) $(OBSERVATIONS) $(CONFIG)
	"$(RSCRIPT)" modules/fine/02_train_model.R
$(FINE_MAP): $(FINE_DONE)
	"$(RSCRIPT)" modules/fine/03_map_google_earth.R

# Smoke test: packages load, then the steps that need only the bundled data
test: check $(PREPARED)
	"$(RSCRIPT)" -e 'f <- c("$(DEDUP)", "$(WHEN_INPUT)", "$(PREPARED)"); for (x in f) { d <- read.csv(x); stopifnot(nrow(d) > 0); cat(sprintf("%6d rows  %s\n", nrow(d), x)) }; d <- read.csv(f[3]); stopifnot(setequal(unique(d$$dependent), 0:1)); cat("test passed\n")'
endif

era5-check:
	@for v in Tmean Tmin Tmax Precip Wind Snow; do \
	  [ -d "$(ERA5_DIR)/$$v" ] || { echo "Missing $(ERA5_DIR)/$$v - set era5_dir in config/settings.R to your AgERA5 raster folder (see README)"; exit 1; }; \
	done
