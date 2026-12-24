# Sporacle

The mushroom oracle.

## Summary

Sporacle predicts the timing of ecological events, such as mushroom fruiting, at a given place, using citizen-science observations and daily weather. It is an R pipeline that:

1. cleans observation records (removes space-time duplicates, then spatial and optionally temporal sampling bias),
2. pairs each observation with random dates in the same year at the same spot. These dates stand for the weather conditions available that year,
3. extracts about 70 weather features (temperature, growing degree-days, precipitation, wind, snow) over the days and months before each date, from daily weather: NASA POWER point data (default, downloaded automatically) or the AgERA5 rasters used in the paper,
4. trains boosted regression trees (BRT), random forests (RF) and their ensemble, leaving one year out at a time to measure how well each model predicts,
5. optionally checks the models in a region they were not trained on (Sc8).

The bundled examples are *Craterellus tubaeformis* (winter chanterelle, the default throughout) and *Popillia japonica* (Japanese beetle), with *Pinus* records as a benchmark of observation effort.

## Layout

```
data/       inputs: observation records, reference raster and 250 km grid
scripts/    pipeline scripts Sc1–Sc8, run in numeric order
results/    tables the scripts write (git-ignored)
figures/    plots the scripts write (git-ignored)
Makefile    runs the pipeline steps
environment.yml     conda environment (R and most packages)
cran-packages.txt   packages installed from CRAN on top of it
install.R           installs cran-packages.txt; `--check` verifies everything loads
```

| Script | Step | Weather data |
|---|---|---|
| Sc1 | Remove duplicate records within the same 0.25° cell and day | — |
| Sc2 | Downsample over-recorded 250 km grid cells (spatial bias) | — |
| Sc3 (optional) | Fit a GLM of observation effort on the *Pinus* benchmark records | AgERA5 |
| Sc4 (optional) | Resample events by inverse observation effort (temporal bias) | AgERA5 |
| Sc5 | Add 12 random-date pseudo-absences per observation | — |
| Sc5B | Download NASA POWER daily weather for the grid cells with records | NASA POWER |
| Sc6 | Extract weather features for every record from raster stacks | AgERA5 |
| Sc6B | Extract the same features from NASA POWER point series | NASA POWER |
| Sc7 | Train and evaluate BRT, RF and ensemble models, leaving one year out | — |
| Sc8A / Sc8B | Regional evaluation: *C. tubaeformis* in Denmark and *P. japonica* in Italy | — |

All paths are relative to the project root, through the [`here`](https://here.r-lib.org/) package and the `.here` marker file. Scripts work from any working directory.

## Requirements

The project runs in a conda environment. It holds its own R (4.6), its own package library and `make`, so nothing touches your system R.

**1. Create the environment** (once; takes a few minutes):

```sh
conda env create -f environment.yml
conda activate sporacle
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

**On Windows, run `make` from Git Bash, not PowerShell or cmd.** The Makefile's recipes need a POSIX shell, which Git for Windows provides. Activate the environment in the same Git Bash window.

**To update** the environment after `environment.yml` changes, run `conda env update -f environment.yml --prune`, then `make install`. **To start over**, run `conda env remove -n sporacle`.

On macOS and Linux, CRAN only offers source packages, and `terra` needs GDAL to build from source. Install conda-forge's builds before `make install`, which then skips them:

```sh
conda install -c conda-forge r-raster r-terra r-dismo
```

**Without conda**, any R ≥ 4.3 works: install the packages in `environment.yml` (minus the `r-` prefix) and run `make install RSCRIPT=/path/to/Rscript`. On Windows you also need [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for `make`.

## Inputs

**Observation records** in `data/`. These are CSVs with the columns `ID, Species, latitude, longitude, day, month, year` (WGS84), covering 2015–2021:

| File | Records | Used by |
|---|---|---|
| `0_Ctubaeformis_visually_checked_but_no_automated_cleaning.csv` | 3,057 | Sc1, Sc8A |
| `0_Pjaponica_visually_checked_but_no_automated_cleaning.csv` | 15,529 | Sc8B |
| `0_Pinus_cleaned.csv` | 317,709 | Sc3 (benchmark taxon) |

**Spatial references** in `data/`:
- `Example_reference_raster_025deg_resolution.tif`: the 0.25° grid that matches the AgERA5 rasters
- `reference_250km_grid/Grid_250km.shp`: the 250 km grid used for spatial-bias correction

**Daily weather** comes from one of two sources, chosen with `WEATHER=` (see Usage). Both provide the six variables the features need: mean, minimum and maximum temperature, precipitation, wind speed and snow depth, for 2014–2021 (each record needs the 365 days before it).

*NASA POWER (default).* [NASA POWER](https://power.larc.nasa.gov/) serves daily point time series from the MERRA-2 reanalysis through a free API with no account. `make weather` (Sc5B) downloads one series per 0.5° × 0.625° POWER grid cell that holds records: about 740 requests and 15–25 minutes for the bundled data. The series are cached in `data/power/cells/`, so an interrupted download resumes and later runs reuse them. Sc6B then computes the same 67 features as Sc6, with the same day windows and column names, so Sc7 runs unchanged.

This is a lighter stand-in, not what the paper used. MERRA-2 is coarser than AgERA5 (0.5° × 0.625° instead of 0.1° resampled to 0.25°), so nearby records can share one weather series, and model results will differ from the paper's.

*AgERA5 rasters (the paper's data).* The paper used AgERA5 (*Agrometeorological indicators from 1979 to present derived from reanalysis*, dataset `sis-agrometeorological-indicators` on the [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/)), resampled from 0.1° to 0.25°. These aren't included and must be downloaded and prepared yourself (a free account is needed). Put them in `data/era5/` or point `ERA5_DIR` at your copy, with one subfolder per variable:

```
<ERA5_DIR>/Tmean  Tmin  Tmax  Precip  Wind  Snow
```

- Sc6 sorts the `.tif` files in each folder by name and indexes them by day, counting 2014-01-01 as day 1. Each folder must therefore hold one raster per day, in order and without gaps, starting on 2014-01-01.
- Sc3 and Sc4 look up files by date: `Tmean/ERA5AG_tmean_YYYY_MM_DD.tif`, `Precip/ERA5AG_Precip_YYYY_MM_DD.tif` and `Wind/ERA5AG_wind_YYYY_MM_DD.tif`. They have no NASA POWER version.
- Temperatures are in kelvin (Sc6 subtracts 273.15 for the degree-day features). Sc6B converts POWER's °C to kelvin so both paths give features in the same units.

## Usage

Run every command from the project root, with the environment active (`conda activate sporacle`).

```sh
make install     # add the CRAN-only packages
make test        # check the packages load, then run Sc1 → Sc2 → Sc5 on the bundled data
make pipeline    # full workflow: Sc1 → Sc2 → Sc5 → Sc5B → Sc6B → Sc7
make weather     # Sc5B only: download NASA POWER weather
make features    # Sc6B (or Sc6 with WEATHER=era5)
make train       # Sc7, runs the earlier steps first if their output is missing
make temporal    # optional Sc3 + Sc4, needs AgERA5 rasters
make clean       # delete everything in results/ and figures/
```

Make reruns a step only when its inputs have changed. To run a single step, use `make dedup`, `make spatial` or `make prepare`.

By default the pipeline uses NASA POWER weather. To use AgERA5 rasters instead, add `WEATHER=era5` to `make pipeline`, `make features` or `make train`. The two sources write different feature files, so switching doesn't overwrite the other's features; Sc7's prediction files are shared and are overwritten.

`make pipeline` checks that the R packages load (and, with `WEATHER=era5`, that the rasters exist) before it starts, so a missing input stops it right away instead of partway through. It leaves out the optional Sc3/Sc4 because Sc5 reads the spatially corrected file, not the temporally corrected one; run `make temporal` separately if you change that. Sc8 is not included because it needs edits first (see Known limitations).

To use an R outside the environment, or weather data stored somewhere else, override these variables:

```sh
make test RSCRIPT="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"
make train WEATHER=era5 ERA5_DIR=/path/to/era5
make weather POWER_DIR=/path/to/power-cache
```

The scripts can also be run on their own, for example `Rscript scripts/Sc1.Removal_of_duplicates_from_event_observation_data.R`, or line by line in RStudio. Many steps draw plots for visual checking. Under `Rscript` they are saved to `figures/<script>.pdf` (for example `figures/Sc1.pdf`). In an interactive session they appear on screen.

## Outputs

Everything is written to `results/`:

| Step | File |
|---|---|
| Sc1 | `C_tubaeformis_no_spacetime_duplicates.csv` |
| Sc2 | `C_tubaeformis_no_spacetime_duplicates_and_spatial_bias_downsampled.csv` |
| Sc4 | `..._and_temporal_bias_corrected.csv` |
| Sc5 | `..._prepared_for_features_extraction.csv`. The `dependent` column is 1 for an observation and 0 for a random date. |
| Sc6 | `Extracted_features_C_tubaeformis_...csv`: one row per record, with the weather features |
| Sc6B | `Extracted_features_POWER_C_tubaeformis_...csv`: the same, from NASA POWER |
| Sc7 | `GBM_pred_<year>.csv`, `RF_pred_<year>.csv` and `Ensemble_pred_<year>.csv`: predictions for each held-out year. The AUC for each year is printed to the console. |
| Sc8 | `*_for_continuous_feature_extraction_*.csv`: daily location grids for regional prediction |

Plots go to `figures/` (Sc1, Sc2, Sc3, Sc7, Sc8A and Sc8B each write one PDF).

Sc3 writes its benchmark tables (`Benchmark_taxa_*.csv`) to `data/`. Sc5B's weather cache goes to `data/power/` (git-ignored); `make clean` keeps it.

On the bundled data, `make test` produces 2,757 records after Sc1, 1,726 after Sc2 and 22,438 after Sc5.

## Known limitations

- **Sc8A and Sc8B need edits before they run.** They read two feature files whose names were never filled in (`read.table("...csv")`). They also call `raster::getData()`, which has been removed from `raster`. Use `geodata::gadm()` instead.
- **Sc4 needs the GLM from Sc3.** It uses the `Bench_log` model that Sc3 fits, so both must run in the same R session. `make temporal` does this.
- **Sc5 skips the temporal correction by default.** It reads the spatially corrected file. To use the temporally corrected file, change its input. The paper ran both versions and found little difference: yearly AUCs with and without the temporal correction were within about 0.02 of each other (Capinha et al. 2024, Table 1).
- **The scripts are not parameterized by species.** To run another species, change the input and output filenames in each script.
- **Sc6 needs a lot of memory.** It uses all CPU cores but 8 (at least one), and terra's temporary files go to R's session temp folder.

## Acknowledgments

This work builds on Capinha et al., *BioScience*, 2024.

- [Data repository](https://zenodo.org/records/11124605)
- [Manuscript](https://academic.oup.com/bioscience/article/74/6/383/7709548)

César Capinha, Ana Ceia-Hasse, Sergio de-Miguel, Carlos Vila-Viçosa, Miguel Porto, Ivan Jarić, Patricia Tiago, Néstor Fernández, Jose Valdez, Ian McCallum, Henrique Miguel Pereira. Using citizen science data for predicting the timing of ecological phenomena across regions. *BioScience*, Volume 74, Issue 6, June 2024, Pages 383–392. https://doi.org/10.1093/biosci/biae041
