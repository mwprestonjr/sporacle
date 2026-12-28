# Sporacle

The mushroom oracle.

## Summary

Sporacle predicts the timing of ecological events, such as mushroom fruiting, at a given place, using citizen-science observations and daily weather. It is an R pipeline that:

1. cleans observation records (removes space-time duplicates, then spatial and optionally temporal sampling bias),
2. pairs each observation with random dates in the same year at the same spot. These dates stand for the weather conditions available that year,
3. extracts about 70 weather features (temperature, growing degree-days, precipitation, wind, snow) over the days and months before each date, from daily weather: NASA POWER point data (default, downloaded automatically) or the AgERA5 rasters used in the paper,
4. trains boosted regression trees (BRT), random forests (RF) and their ensemble, leaving one year out at a time to measure how well each model predicts,
5. optionally checks the models in a region they were not trained on.

An extension adds static covariates (topography, soil, climate and trees) and a separate "where" model of habitat, at ~1 km for North America and ~90 m for California, for species downloaded from GBIF: two morels (*Morchella snyderi*, *M. americana*), the California golden chanterelle (*Cantharellus californicus*) and the spring king bolete (*Boletus rex-veris*). See [Extension](#extension-static-covariates-and-the-where-model).

The bundled examples are *Craterellus tubaeformis* (winter chanterelle, the default throughout) and *Popillia japonica* (Japanese beetle), with *Pinus* records as a benchmark of observation effort.

## Layout

```
config/settings.R    settings shared by all species: weather source, bias correction, model parameters
config/species/      one file per species: records, GBIF name, host trees, modules (see its README)
modules/data/        records: GBIF download, duplicates, spatial bias
modules/when/        the paper's timing model: random dates, weather, features, training, evaluation
modules/where/       ~1 km habitat model: layers, model, partial dependence, Google Earth map
modules/fine/        ~90 m habitat model for California: layers, model, Google Earth map
R/                   functions the modules share (layer downloads, climate, flow routing in C, riparian layers, Google Earth output)
data/                inputs: observation records, reference raster and 250 km grid
results/, figures/   tables and plots the modules write (git-ignored)
Makefile             runs the modules
environment.yml      conda environment (R and most packages)
cran-packages.txt    packages installed from CRAN on top of it
install.R            installs cran-packages.txt; `--check` verifies everything loads
```

Each module's scripts are numbered in the order they run. The paper's scripts were numbered Sc1–Sc8 and the extension's Sc0, Sc5C, Sc6C and Sc9–Sc10C:

| Script | Step | Weather data | Was |
|---|---|---|---|
| `data/01_download_gbif.R` | Download a species' records from GBIF | — | Sc0 |
| `data/02_remove_duplicates.R` | Remove duplicate records within the same 0.25° cell and day | — | Sc1 |
| `data/03_remove_spatial_bias.R` | Downsample over-recorded 250 km grid cells (spatial bias) | — | Sc2 |
| `when/01_benchmark_observation_effort.R` (optional) | Fit a GLM of observation effort on the *Pinus* benchmark records | AgERA5 | Sc3 |
| `when/02_remove_temporal_bias.R` (optional) | Resample events by inverse observation effort (temporal bias) | AgERA5 | Sc4 |
| `when/03_add_random_dates.R` | Add 12 random-date pseudo-absences per observation | — | Sc5 |
| `when/04_download_power_weather.R` | Download NASA POWER daily weather for the grid cells with records | NASA POWER | Sc5B |
| `when/05_extract_features_era5.R` | Extract weather features for every record from raster stacks | AgERA5 | Sc6 |
| `when/05_extract_features_power.R` | Extract the same features from NASA POWER point series | NASA POWER | Sc6B |
| `when/06_add_static_covariates.R` | Add the static covariates to the weather features (`when_static`) | — | Sc6C |
| `when/07_train_models.R` | Train and evaluate BRT, RF and ensemble models, leaving one year out | — | Sc7 |
| `when/08_evaluate_*.R` | Regional evaluation: *C. tubaeformis* in Denmark and *P. japonica* in Italy | — | Sc8A, Sc8B |
| `where/01_build_layers.R` | Build topography, soil, climate and tree layers for the study area (~1 km) | — | Sc5C |
| `where/02_train_model.R` | "Where" model: observation locations vs random background, on the static covariates | — | Sc9 |
| `where/03_partial_dependence.R` | Partial dependence: the values of each covariate the model favours (e.g. how much soil clay) | — | Sc9B |
| `where/04_map_google_earth.R` | The BRT predicted on every 30" (~1 km) cell, as a Google Earth overlay | — | Sc9C |
| `fine/01_build_layers.R` | Layers at 3" (~90 m) for California: Copernicus DEM, SoilGrids 250 m, PRISM climate, SNODAS snowpack, Hansen canopy cover | — | Sc10A |
| `fine/02_train_model.R` | Fine where model (BRT) on precise records, with block cross-validation and a transfer test to the map region | — | Sc10B |
| `fine/03_map_google_earth.R` | The fine model mapped on the species' map region at ~90 m, for Google Earth | — | Sc10C |

All paths are relative to the project root, through the [`here`](https://here.r-lib.org/) package and the `.here` marker file. Scripts work from any working directory.

## Requirements

The project runs in a conda environment. It holds its own R (4.6), its own package library and `make`, so nothing touches your system R.

**1. Create the environment** (once; takes a few minutes):

```sh
conda env create -f environment.yml
conda env update -n sporacle -f environment-windows.yml   # Windows only
conda activate sporacle
```

On Windows, the second line adds the Unix shell and tools the Makefile's commands need ([environment-windows.yml](environment-windows.yml): `sh`, `mv`, `rm`, `find`, `sed`), so `make` then works from PowerShell, cmd or any terminal with the environment active. Without them, `make` stops with a message saying so.

**Optional (Windows only): use Rtools if Smart App Control blocks the compiler**

If `make where` or `make fine` stops with `cannot execute ...as.exe` or `Could not compile R/priority_flood.c`, Windows Smart App Control is probably blocking conda's assembler (the compiled code computes the wetness index and stream layers). [Rtools45](https://cran.r-project.org/bin/windows/Rtools/), which conda doesn't have, can compile it instead. Install it once:

```powershell
winget install --id RProject.Rtools -e --source winget
```

Then, in each PowerShell window, after `conda activate sporacle`:

```powershell
$env:Path += ";C:\rtools45\x86_64-w64-mingw32.static.posix\bin"
$env:BINPREF = "x86_64-w64-mingw32.static.posix-"
```

**2. Add the CRAN-only packages:**

```sh
make install
```

`raster`, `terra` and `dismo` have no current conda-forge build for Windows, and `phenesse` isn't on conda-forge at all. `make install` installs these four from CRAN (listed in [cran-packages.txt](cran-packages.txt)) into the environment's library. On Windows it also points R at the environment's time-zone database. Running it again does nothing.

**3. Check it works:**

```sh
make test
```

**To update** the environment after `environment.yml` changes, run `conda env update -f environment.yml --prune`, then (on Windows) `conda env update -n sporacle -f environment-windows.yml`, since `--prune` removes the Windows tools, then `make install`. **To start over**, run `conda env remove -n sporacle`.

On macOS and Linux, CRAN only offers source packages, and `terra` needs GDAL to build from source. Install conda-forge's builds before `make install`, which then skips them:

```sh
conda install -c conda-forge r-raster r-terra r-dismo
```

**Without conda**, any R ≥ 4.3 works: install the packages in `environment.yml` (minus the `r-` prefix) and run `make install RSCRIPT=/path/to/Rscript`. On Windows you also need [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for `make`.

## Configuration

Settings shared by all species live in [config/settings.R](config/settings.R), which every script sources and the Makefile reads. The main ones:

| Setting | Default | What it does |
|---|---|---|
| `species` | `C_tubaeformis` | Which species to run, by the name of its file in `config/species/`. The label goes into every output file name, so species don't overwrite each other. `make ... SPECIES=<label>` sets it. |
| `weather_source` | `"power"` | `"power"` for NASA POWER point data or `"era5"` for AgERA5 rasters (see Inputs) |
| `use_temporal_correction` | `FALSE` | Whether the when module uses temporally corrected records (runs `when/01` + `when/02`, needs AgERA5) |
| `n_pseudo_absences` | `12` | Random dates per observation |
| `brt`, `rf_ntree`, `correlation_cutoff` | paper's values | Settings of the when model (the cutoff also applies to the where models) |
| `climate_layers`, `where_keep_predictors` | 4 layers; winter and spring precipitation | Climate layers of the where models, and predictors the correlation filter must keep |
| `seed`, `cores_reserved`, `terra_memfrac` | `0`, `8`, `0.3` | Random seed, and the CPU and memory use of AgERA5 feature extraction |
| `when_static` | `FALSE` | Add the static covariates to the "when" model (see Extension) |
| `model_cores` | all cores but one | The when model fits its held-out years in parallel, one R worker process per year, up to this many (at most 7 for 2015–2021); `1` runs them one after another; `make ... CORES=4` (or the `SPORACLE_CORES` environment variable) overrides it. Each year gets its own random stream, so results do not depend on this value. The where models run their cross-validation folds and final fit the same way |

It also holds input paths (`reference_raster_file`, `grid_250km_file`, `benchmark_file`, `era5_dir`, `power_dir`), the outlier rule for spatial bias and the benchmark filters. Output file names are derived from these settings at the bottom of the file.

**Species** each have a file in [config/species/](config/species/) with their records, scientific name, whether to download them from GBIF, candidate host trees, and the modules they run in (`species_modules`); see [its README](config/species/README.md). A species file is read after the shared settings, so it can also override any of them for that species. To add a species, copy a file and edit it.

Editing the settings or a species file makes `make` rerun the steps that depend on them. Settings that change file names (`species`, `use_temporal_correction`, `weather_source`) write new files next to the old ones instead of overwriting them.

## Inputs

**Observation records** in `data/`. These are CSVs with the columns `ID, Species, latitude, longitude, day, month, year` (WGS84), covering 2015–2021:

| File | Records | Used by |
|---|---|---|
| `0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv` | 3,057 | data module, `when/08_evaluate_ctubaeformis_denmark.R` |
| `0_Pjaponica_visually_checked_but_no_automated_cleaning.csv` | 15,529 | data module, `when/08_evaluate_pjaponica_italy.R` |
| `0_Pinus_cleaned.csv` | 317,709 | `when/01_benchmark_observation_effort.R` (benchmark taxon) |

**Spatial references** in `data/`:
- `Example_reference_raster_025deg_resolution.tif`: the 0.25° grid that matches the AgERA5 rasters
- `reference_250km_grid/Grid_250km.shp`: the 250 km grid used for spatial-bias correction

**Daily weather** comes from one of two sources, chosen with `weather_source` in `config/settings.R`. Both provide the six variables the features need: mean, minimum and maximum temperature, precipitation, wind speed and snow depth, for 2014–2021 (each record needs the 365 days before it).

*NASA POWER (default).* [NASA POWER](https://power.larc.nasa.gov/) serves daily point time series from the MERRA-2 reanalysis through a free API with no account. `when/04_download_power_weather.R` downloads one series per 0.5° × 0.625° POWER grid cell that holds records: 691 requests and about 25 minutes for the bundled chanterelle data. The series are cached in `data/power/cells/`, so an interrupted download resumes and later runs reuse them. `when/05_extract_features_power.R` then computes the same 67 features as the AgERA5 version, with the same day windows and column names, so the model step runs unchanged.

This is a lighter stand-in, not what the paper used. MERRA-2 is coarser than AgERA5 (0.5° × 0.625° instead of 0.1° resampled to 0.25°), so nearby records can share one weather series, and model results will differ from the paper's.

*AgERA5 rasters (the paper's data).* The paper used AgERA5 (*Agrometeorological indicators from 1979 to present derived from reanalysis*, dataset `sis-agrometeorological-indicators` on the [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/)), resampled from 0.1° to 0.25°. These aren't included and must be downloaded and prepared yourself (a free account is needed). Put them in `data/era5/`, or set `era5_dir` in `config/settings.R` to your copy, with one subfolder per variable:

```
<era5_dir>/Tmean  Tmin  Tmax  Precip  Wind  Snow
```

- `when/05_extract_features_era5.R` sorts the `.tif` files in each folder by name and indexes them by day, counting `era5_first_day` (2014-01-01) as day 1. Each folder must therefore hold one raster per day, in order and without gaps, starting on that day.
- `when/01` and `when/02` look up files by date: `Tmean/ERA5AG_tmean_YYYY_MM_DD.tif`, `Precip/ERA5AG_Precip_YYYY_MM_DD.tif` and `Wind/ERA5AG_wind_YYYY_MM_DD.tif`. They have no NASA POWER version.
- Temperatures are in kelvin (the AgERA5 version subtracts 273.15 for the degree-day features). The POWER version converts POWER's °C to kelvin so both paths give features in the same units.

## Usage

Run every command from the project root, with the environment active (`conda activate sporacle`).

```sh
make install                    # add the CRAN-only packages
make test                       # check the packages load, then run the data module and random dates on the bundled data
make data SPECIES=M_snyderi     # records: GBIF download, duplicates, spatial bias
make when SPECIES=C_tubaeformis # timing model: data → random dates → weather → features → training
make where SPECIES=M_snyderi    # ~1 km habitat model, partial dependence and Google Earth map
make fine SPECIES=B_rexveris    # ~90 m habitat model and Google Earth map
make where SPECIES="C_californicus B_rexveris"  # several species, one after another
make where                      # every species whose file lists "where" in species_modules
make clean                      # delete everything in results/ and figures/
```

Each module runs the earlier steps it needs (e.g. `make where` runs the data module first), and make reruns a step only when its inputs have changed: after editing only map settings, `make where` redraws the map without refitting the model.

`make when` follows the settings: it uses the NASA POWER or AgERA5 scripts depending on `weather_source`, and adds the temporal-bias steps when `use_temporal_correction` is `TRUE`. Before it starts, it checks that the R packages load and, when AgERA5 is needed, that the rasters exist, so a missing input stops it right away instead of partway through. The regional evaluations (`when/08_*`) are not included because they need edits first (see Known limitations).

To use an R outside the environment, set `RSCRIPT`:

```sh
make test RSCRIPT="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"
```

The scripts can also be run on their own, for example `SPORACLE_SPECIES=M_snyderi Rscript modules/data/02_remove_duplicates.R`, or line by line in RStudio. Many steps draw plots for visual checking. Under `Rscript` they are saved to `figures/<species>_<name>.pdf` (for example `figures/C_tubaeformis_data_duplicates.pdf`). In an interactive session they appear on screen.

## Outputs

Everything is written to `results/`, with `<species>` the species label:

| Script | File |
|---|---|
| `data/02_remove_duplicates.R` | `<species>_no_spacetime_duplicates.csv` |
| `data/03_remove_spatial_bias.R` | `<species>_no_spacetime_duplicates_and_spatial_bias_downsampled.csv` |
| `when/01_benchmark_observation_effort.R` | `Benchmark_taxa_no_duplicates_and_spatial_bias_corrected.csv`, `Benchmark_taxa_with_predictors_of_observation_effort.csv` |
| `when/02_remove_temporal_bias.R` | `..._and_temporal_bias_corrected.csv` |
| `when/03_add_random_dates.R` | `..._prepared_for_features_extraction.csv`. The `dependent` column is 1 for an observation and 0 for a random date. |
| `when/05_extract_features_era5.R` | `Extracted_features_<species>_...csv`: one row per record, with the weather features |
| `when/05_extract_features_power.R` | `Extracted_features_POWER_<species>_...csv`: the same, from NASA POWER |
| `when/07_train_models.R` | A folder `predictions_<species>_..._<weather>/` with `GBM_pred_<year>.csv`, `RF_pred_<year>.csv`, `Ensemble_pred_<year>.csv` (predictions for each held-out year) and `AUC.csv` (AUC per year and model, also printed to the console) |
| `when/08_evaluate_*.R` | `*_for_continuous_feature_extraction_*.csv`: daily location grids for regional prediction |
| where module | `where_<species>/`: cross-validation AUCs, variable importance, the suitability map, the final BRT (`brt_model.rds`), `partial_dependence.csv`, `response_summary.csv`, the full-resolution map `suitability_brt_30s.tif` and a `google_earth/` folder |
| fine module | `fine_<species>/`: AUCs, variable importance, `brt_model.rds`, `suitability_brt_3s.tif` and a `google_earth/` folder |

Plots go to `figures/<species>_<name>.pdf`: `data_duplicates`, `data_spatial_bias`, `when_benchmark`, `when_model_<year>` (one per held-out year), `where_layers`, `where_model`, `where_partial_dependence`, `where_map`, `fine_layers` and `fine_map`.

The NASA POWER weather cache goes to `data/power/` (git-ignored); `make clean` keeps it. The extension's downloads go to `data/gbif/` and `data/static/` (also git-ignored and kept by `make clean`).

On the bundled data, `make test` produces 2,757 records after duplicate removal, 1,726 after the spatial-bias step and 22,438 with random dates for *C. tubaeformis*, and 12,823, 10,308 and 134,004 for *P. japonica*. The counts after the spatial-bias step match the paper's (1,726 and 10,308).

## Extension: static covariates and the "where" model

The paper's design compares each observation with random dates at the same place. That isolates timing, but it means anything constant at a place (elevation, soil, forest) is identical for an observation and its pseudo-absences, so on its own it cannot tell them apart. The extension therefore splits the question in two:

- **"When"** (when module, as in the paper): is the weather right for fruiting today, here? Static covariates can be added with `when_static <- TRUE`. They then act only through interactions, e.g. fruiting needs more warmth at higher elevation.
- **"Where"** (where and fine modules, new): is this a place the species occurs? Observation locations are compared with 10,000 random background locations in the study area, using the static covariates, with BRT, RF and their ensemble. Evaluation is by spatial block cross-validation: the 250 km cells of the spatial-bias grid are assigned to 4 folds, so test locations are far from training locations. The models are then refitted on all data and mapped.

**Species.** The data module downloads records from GBIF's occurrence API for species whose file sets `gbif_download <- TRUE`: *Morchella snyderi* (western montane morel), *M. americana* (eastern yellow morel), *Cantharellus californicus* (California golden chanterelle) and *Boletus rex-veris* (spring king bolete), 2014–2025, with coordinates, a full date and no geospatial issues. Most records come from iNaturalist. Many morel observers obscure their locations, which iNaturalist records as an uncertainty of about 30 km. Those records are kept for the "when" model, whose weather cells are ~55 km (`gbif_max_uncertainty_m`, 30 km). The "where" model keeps only records within 1 km (`where_max_uncertainty_m`), or with no stated uncertainty. The download also writes `<file>_datasets.csv` with record counts per GBIF dataset. For publication, GBIF asks for a citable download DOI from [gbif.org](https://www.gbif.org/) instead of API results.

**Static layers** (`where/01_build_layers.R`), on a 30 arc-second (~1 km) grid over the records plus 1°, in `data/static/<species>_static_layers.tif`. The global sources are read remotely and only the study area is transferred, about 2 minutes and 170 MB for *M. snyderi*. Rerunning with the same area and layers reuses the file.

| Type | Layers | Source |
|---|---|---|
| Topography | `elevation` (m), `slope` (°), `northness` and `eastness` (cosine and sine of aspect), `tpi` (topographic position), `tri` (ruggedness), `twi` (topographic wetness index, ln(upslope area per unit contour width / tan slope): high in valley floors and hollows, low on ridges and steep slopes) | WorldClim 2.1 elevation, from SRTM; derived with `terra::terrain`; for `twi`, depressions are filled first (Priority-Flood) and flow routed to the steepest neighbour (D8), in `R/priority_flood.c`, compiled on first use |
| Soil | `soil_phh2o` (pH), `soil_soc` (organic carbon), `soil_nitrogen`, `soil_clay`, `soil_sand` at 5–15 cm (`soil_variables`, `soil_depth`); `soil_fc` (water content at field capacity, volume %) and `soil_awc` (available water: field capacity minus wilting point). The wilting point alone is mostly texture (r ≈ 0.8 with clay and sand), so it is not a layer of its own | SoilGrids 2.0 (ISRIC), aggregated to 30" by the geodata project; water content aggregated to 1 km by ISRIC |
| Climate | `tmean_annual` (°C), `precip_winter` (December–February, mm), `precip_spring` (March–May, mm), `snow_share` (share of the year's precipitation falling in months with mean temperature ≤ 0 °C, `snow_threshold_c`: rain vs snow) (`climate_layers`) | WorldClim 2.1 monthly normals, 1970–2000, from the geodata project's 30° tiles (cached in `data/static/worldclim/`) |
| Trees | `tree_cover` (fraction); `host_<code>`, 1 inside the mapped range of each candidate host tree; `host_n`, the number of hosts whose range covers the cell | ESA WorldCover 2020 via geodata; Little's *Atlas of United States Trees* range maps (USGS, public domain; [GitHub copy](https://github.com/wpetry/USTreeAtlas)) |
| Riparian (species with `riparian_layers <- TRUE`) | Streams: `hand` (height above the nearest stream, m), `stream_dist` (distance to it along the flow path, m), `stream_area` (its size: log10 upslope area, km²), `upstream_forest` (mean tree cover of its catchment: wood supply). Floods: `flood_freq` (soil flooding frequency, 0 none to 5 very frequent, the most frequent class among the map unit's components), `drainage_class` (1 excessively to 7 very poorly drained), `fema_floodzone` (fraction in the 1% annual chance flood zone), `gfplain` (fraction in the geomorphic floodplain) | Streams: the wetness index's flow routing; a stream starts where the upslope area reaches `stream_min_area_km2` (2). Soil: gNATSGO map units from SoilWeb's grid service (UC Davis) at 90 m and their `muaggatt` attributes from USDA Soil Data Access. Flood zones: FEMA's National Flood Hazard Layer, from Esri's Living Atlas copy ("USA Flood Hazard Reduced Set"; FEMA's servers refuse automated clients), by 1° tile. Floodplains: GFPLAIN250m (Nardi et al. 2019, *Sci. Data* 6:180309, CC BY 4.0). Cached in `data/static/riparian/` and shared by all species and both scales |

The riparian layers are for species of stream banks and floodplains, such as wood-decay fungi on flood-buried wood. The soil and FEMA layers cover the conterminous US only (NA elsewhere, so cells outside it drop out of training): set such a species' `gbif_region` to the US. FEMA's maps are incomplete in rural areas, where an unstudied stream counts as outside the zone; the soil flooding frequency covers those streams, and is the more direct measure of how often a place floods. At 1 km the soil and flood-zone layers are averaged from 90 m, so `flood_freq` becomes a mean class and `fema_floodzone` a fraction. The first download for the eastern US takes hours (FEMA: ~30 s per 1° tile); later runs read the cache. The stream routing needs about 65 bytes per cell at 90 m, e.g. 9 GB for a region the size of California.

**Natural habitat only.** Some species also fruit on landscaping mulch and wood chips in towns, which says little about their natural habitat. With `exclude_developed <- TRUE` (`R/developed.R`), the where model drops records whose notes mention mulch, wood chips, gardens or yards (`substrate_pattern`, matched against GBIF's `occurrenceRemarks` and `habitat`, which carry iNaturalist's descriptions) and records with more than `developed_max_impervious` (10) % impervious surface within `developed_radius_m` (100 m), from NLCD 2021 at 30 m (MRLC's web coverage service). Background cells are tested the same way at a random point in each, so that both sides of the model come from natural land, and the maps leave out cells whose mean impervious surface is above `developed_map_max_impervious` (20) %: towns and cities, where the model does not apply. `results/where_<species>/natural_habitat_filter.csv` lists every record with its impervious surface, notes and the decision; the first page of `figures/<species>_where_model.pdf` maps them. Only about a fifth of records have notes, so the impervious surface does most of the work; the two catch different records (wood chips beside a rural stream, a yard at a wood line). NLCD covers the conterminous US only.

The candidate hosts are set in each species file's `host_trees`, as codes from Little's atlas (`Little_datatable.csv` in the GitHub copy). They are a starting point from the morel literature: Douglas-fir, ponderosa pine, grand and white fir and western larch for *M. snyderi*; elms, ashes, tulip tree, eastern cottonwood and sycamore for *M. americana*; California's oaks (coast live, valley, blue, interior live, canyon live, black and Engelmann) for *C. californicus*; white and red fir and ponderosa, Jeffrey and sugar pine for *B. rex-veris*. Edit them freely. Little's maps cover the USA, Canada and northern Mexico, and outside that area a 0 means "not mapped".

**Running it.** The GBIF download needs `jsonlite`, which an environment created before the extension lacks: run `conda env update -f environment.yml` once.

```sh
make where SPECIES=M_snyderi     # data module, then layers → model → partial dependence → Google Earth map
make when SPECIES=M_snyderi      # "when" model: data module → random dates → NASA POWER weather → features → training
make fine SPECIES=M_snyderi      # ~90 m model for California, mapped on the species' region
make where                       # the where module for every species that lists it
```

To add static covariates to the "when" model, set `when_static <- TRUE`. `make when` then runs `when/06_add_static_covariates.R` and writes its predictions to a folder ending in `_static`, next to the weather-only results.

**Results** (2026-12-25, NASA POWER weather, default settings in `config/settings.R`). The where-model rows include the climate layers, except for *M. americana* (†: 2026-12-24, before they were added; rerun with `make where SPECIES=M_americana`). The "when" model was run for the morels only; its `when_static` row comes from an earlier run with faster test settings (BRT learning rate 0.02 and 2,000 trees at most, 100 RF trees).

| | *M. snyderi* | *M. americana* | *C. californicus* | *B. rex-veris* |
|---|---|---|---|---|
| GBIF records (North America, 2014–2025, ≤ 30 km uncertainty) | 906 | 5,173 | 1,306 | 577 |
| After duplicate removal / spatial bias | 668 / 557 | 4,551 / 3,190 | 1,126 / 762 | 501 / 451 |
| "Where": presence cells (≤ 1 km) | 241 | 1,716 † | 273 | 218 |
| "Where": spatial-block AUC, mean of 4 folds, BRT / RF / ensemble | 0.938 / 0.947 / 0.947 | 0.921 / 0.925 / 0.927 † | 0.955 / 0.966 / 0.967 ‡ | 0.919 / 0.925 / 0.927 |
| "Where": ensemble AUC, range over folds | 0.927–0.964 | 0.923–0.936 † | 0.943–0.984 ‡ | 0.874–0.976 |
| "Where": top predictors (BRT) | winter precipitation, soil sand and clay, tree cover | slippery-elm range, tree cover, soil pH † | coast-live-oak range, tree cover, elevation, winter precipitation | number of host ranges, soil sand, slope, winter precipitation |
| "When": leave-one-year-out AUC, mean of 2014–2025, BRT / RF / ensemble | 0.920 / 0.925 / 0.924 | 0.947 / 0.948 / 0.949 | | |
| "When" ensemble with `when_static = TRUE` (test settings) | 0.922 | | | |

‡ *C. californicus* lives almost entirely in coastal California, so two of its four folds hold only 2 presence cells each: read its 1 km AUC as rough.

Adding static covariates to the "when" model changed *M. snyderi*'s AUC by 0.001: timing is carried by the weather, as the design predicts, and the static layers belong in the "where" model. The *M. snyderi* habitat map picks out the Sierra Nevada, Cascades, Klamath Mountains and northern Rockies; the *M. americana* map, the eastern deciduous forest from the Great Lakes to the Ozarks and Appalachians. Host-tree ranges also act as a proxy for broad geography (e.g. eastern vs western North America), which their large influence for *M. americana* (43% for slippery elm) and *C. californicus* (34% for coast live oak) partly reflects. With the climate layers, winter precipitation became *M. snyderi*'s strongest predictor and its mean AUC rose from 0.934 to 0.947.

**What the "where" model favours** (partial dependence, `where/03_partial_dependence.R`, *M. snyderi*, with the climate layers). "Rise" is the highest partial suitability over the lowest, across the central 98% of the data:

| Predictor | Favoured values | Rise | Presence cells, middle half | Study area, median |
|---|---|---|---|---|
| Winter precipitation (Dec–Feb) | rises with precipitation, highest above ~650 mm | 14.5× | 225–491 mm | 72 mm |
| Soil sand | above 60 %, highest at 65–70 % | 1.4× | 42–59 % | 39 % |
| Soil clay (5–15 cm) | 9–12 % (peak 11 %) | 2.0× | 10–15 % | 23 % |
| Tree cover | above 0.9 of the 1 km cell | 5.2× | 0.87–0.99 | 0.01 |
| Annual mean temperature | above ~6 °C | 1.3× | 5.5–8.2 °C | 7.2 °C |
| White-fir range (Little) | inside | 2.0× | 47 % of cells inside | 5 % inside |
| Spring precipitation (Mar–May) | 160–180 mm | 1.5× | 160–258 mm | 95 mm |
| TPI | valley bottoms and lower slopes (below −100 m) | 5.0× | −48 to +9 m | −1 m |
| Slope | under 7° | 1.7× | 2–7° | 2° |

That is wet-winter, sandy, low-clay soil under closed forest within white fir's range, on gentle ground in valley bottoms and lower slopes. These are associations at 1 km: valley bottoms and gentle slopes are also where observers walk.

**Google Earth map.** `where/04_map_google_earth.R` predicts the final BRT on every 30" cell (`where/02_train_model.R`'s own map uses ~4.6 km cells for speed; about 4 minutes for *M. snyderi*) and writes `results/where_<species>/google_earth/`. Open `<species>_habitat.kml` in Google Earth Pro, or in Google Earth on the web (Projects → Open → Import KML file), keeping the folder's three files together. It shows the map over satellite imagery as a tiled overlay that sharpens to 1 km as you zoom in, a legend, and the records used to fit the model (cyan dots, named by date). Colours rank each cell against the cells where the species was recorded: a cell in the 75–100 percentile class scores at least as high as three quarters of them, one in the 10–25 class higher than only 10–25 % of them (`where_map_quantiles`); cells below the 10th percentile are left transparent. The map is BRT only: RF at full resolution would take hours for *M. americana*.

**Correlation filter.** Both where models drop predictors until no pair correlates above `correlation_cutoff` (0.8), except those in `where_keep_predictors` (winter and spring precipitation), which always stay; a predictor correlated above the cutoff with one of them is dropped instead. Winter and spring precipitation correlate at about 0.96 with each other in California, so the model splits their influence between them.

### Fine model: California at ~90 m (fine module)

Southern California has too few precise records to train a model on its own (9 presence cells at 90 m for *M. snyderi*), so the fine model is trained on all of California (`fine_train_region`) and mapped on one region per species (`fine_map_region`, which a species file can set): the southern California mountains (Transverse and Peninsular Ranges) by default, and the Sierra Nevada for *B. rex-veris*, which has no records in southern California.

**Layers** (`fine/01_build_layers.R`), on a 3 arc-second grid aligned with the Copernicus DEM, in `data/static/fine/<species>_fine_layers.tif` (about 4.4 GB, plus 2.5 GB of cached downloads in `data/static/fine/`; the first run takes about 40 minutes, mostly downloads):

| Type | Layers | Source |
|---|---|---|
| Topography | as at 1 km | Copernicus GLO-90 DEM (AWS open data) |
| Soil | as at 1 km | SoilGrids 2.0 at 250 m, read from ISRIC's native files and projected to the grid; water content only exists at 1 km, so `soil_fc` and `soil_awc` are smooth at this scale |
| Climate | as at 1 km, plus `snowpack_apr1`: mean April 1 snow water equivalent (mm), 2004–2024 (`snodas_years`) | PRISM 1991–2020 monthly normals at 800 m; NOAA SNODAS (NSIDC G02158) |
| Trees | `tree_cover`: canopy cover in 2000 with pixels lost since then set to 0, averaged from 30 m; host ranges as at 1 km | Hansen Global Forest Change v1.12; Little's range maps |

**Model** (`fine/02_train_model.R`): GBIF records in the training region within 100 m (`fine_max_uncertainty_m`) or with no stated uncertainty, one per 3" cell, against 10,000 background cells. Evaluation is by 0.5° spatial blocks in 4 folds, plus a transfer test: a model trained outside the map region is tested on the records inside it. The transfer test is skipped when the map region holds fewer than 5 presence cells (`fine_min_transfer_presences`). Writes `results/fine_<species>/` (AUC.csv, variable_importance.csv, brt_model.rds).

**Map** (`fine/03_map_google_earth.R`): the final BRT predicted on every 3" cell of the map region (2,880 × 4,319 cells for southern California), in `results/fine_<species>/suitability_brt_3s.tif` and `google_earth/<species>_fine_habitat.kml` for Google Earth Pro. Colours are as in the 1 km map; the records shown are the precise ones in the map region.

**Results** (2026-12-25). Records in California within 100 m (or with no stated uncertainty), one per 90 m cell:

| | *M. snyderi* | *C. californicus* | *B. rex-veris* |
|---|---|---|---|
| Map region | southern California | southern California | Sierra Nevada |
| Presence cells (in the map region) | 170 (9) | 413 (14) | 134 (91) |
| Block cross-validation AUC, 4 folds | 0.960–0.981 | 0.990–0.992 | 0.972–0.983 |
| Transfer test AUC (trained outside the map region) | 0.968 | 0.938 | 0.955 |
| Map-region records score above this share of the region's background | 84–100 % (median 99 %) | 84–100 % (median 95 %) | 78–100 % (median 97 %) |
| Top predictors (BRT relative influence, %) | April 1 snowpack 15.7, soil sand 13.8, ruggedness (TRI) 12.6, winter precipitation 11.1, tree cover 9.8, white-fir range 9.1 | coast-live-oak range 34.2, tree cover 33.5, winter precipitation 6.5, April 1 snowpack 5.2, mean temperature 5.0 | ruggedness 20.4, tree cover 14.8, elevation 12.4, April 1 snowpack 11.7, soil sand 9.1, white-fir range 8.4 |

The southern California transfer tests rest on 9 and 14 records, so they show that the models rank known sites highly, not how precise the maps are. The *B. rex-veris* test is stronger: two thirds of its presence cells are in the Sierra Nevada, so the transfer model learned from the 43 outside it and still ranked the Sierra records highly. The snowmelt species (*M. snyderi*, *B. rex-veris*) lean on snowpack and mountain terrain, the rain-season chanterelle on its oak host and winter rain. Some layers are dropped by the correlation filter, depending on the species: e.g. elevation tracks mean temperature (r = −0.86), and soil organic carbon tracks precipitation.

## Known limitations

- **The regional evaluations (`when/08_*`) need edits before they run.** They read two feature files whose names were never filled in (`read.table("...csv")`). They also call `raster::getData()`, which has been removed from `raster`. Use `geodata::gadm()` instead. They don't use the settings either: they're specific to one species and region each, and still hard-code their file names.
- **`when/02_remove_temporal_bias.R` needs the GLM from `when/01_benchmark_observation_effort.R`.** It uses the `Bench_log` model that the benchmark script fits, so both must run in the same R session. `make when` does this when `use_temporal_correction` is `TRUE`.
- **The when module skips the temporal correction by default.** It reads the spatially corrected file. Set `use_temporal_correction <- TRUE` in `config/settings.R` to use the temporally corrected file instead. The paper ran both versions and found little difference: yearly AUCs with and without the temporal correction were within about 0.02 of each other (Capinha et al. 2024, Table 1).
- **The when model's `bag.fraction` is 66, not 0.66.** `gbm.step` expects a proportion; the paper describes "a bag fraction of 66%". The settings keep the original code's value; change `brt$bag.fraction` to `0.66` to match the paper's description.
- **The when model uses one worker process per year.** Each worker loads its own copy of the training data, so memory use grows with `model_cores`; lower it (e.g. `make when CORES=4`) if the machine runs short.
- **The "where" model learns observer behaviour as well as habitat.** Its background is random across the study area, but iNaturalist observations cluster near roads, towns and trails, so tree cover or soil near settlements can stand in for observer access. Background drawn from other fungi observations (target-group background) would correct for this, and is the natural next step. Its AUC is therefore likely optimistic.
- **Static layers are ~1 km.** Slope and aspect at this scale are smoothed, which matters for montane species such as *M. snyderi*. The fine module uses 90 m layers, for California only.
- **The wetness index's catchments end at the edge of the layers.** Rivers that enter from outside the study area (or, at 90 m, from outside California) get too low a value. Closed basins (the Great Basin, Death Valley) are filled to their spill point, so they drain across the filled flat in straight lines; their values are high everywhere, as on any valley floor.
- **The models in `results/` predate `twi`, `soil_fc` and `soil_awc`.** The next `make where` or `make fine` rebuilds the layers and retrains; the results tables above are from the earlier layer set.
- **The climate layers are long-term normals** (WorldClim 1970–2000, PRISM 1991–2020): they describe where a species can occur, not a given year. Year-to-year weather is the "when" model's job. `snow_share` is a monthly proxy: a month averaging just above 0 °C can still bring much of its precipitation as snow.
- **AgERA5 feature extraction needs a lot of memory.** It uses all CPU cores but `cores_reserved` (8; at least one), and terra's temporary files go to R's session temp folder.

## Acknowledgments

This work builds on Capinha et al., *BioScience*, 2024.

- [Data repository](https://zenodo.org/records/11124605)
- [Manuscript](https://academic.oup.com/bioscience/article/74/6/383/7709548)

César Capinha, Ana Ceia-Hasse, Sergio de-Miguel, Carlos Vila-Viçosa, Miguel Porto, Ivan Jarić, Patricia Tiago, Néstor Fernández, Jose Valdez, Ian McCallum, Henrique Miguel Pereira. Using citizen science data for predicting the timing of ecological phenomena across regions. *BioScience*, Volume 74, Issue 6, June 2024, Pages 383–392. https://doi.org/10.1093/biosci/biae041
