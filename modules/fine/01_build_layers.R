#fine/01_build_layers.R: Static covariate layers at ~90 m (3 arc-seconds) for a training region
#The same covariates as where/01_build_layers, from finer sources, for the fine-resolution "where" model (fine/02_train_model)
#and its map (fine/03_map_google_earth). Region and settings: fine_* in config/settings.R. Downloads are cached in fine_dir.
#
#Sources:
#  Topography: Copernicus DEM GLO-90 (3 arc-seconds; ESA, (c) DLR e.V. 2010-2014 and (c) Airbus 2014-2018,
#              provided under COPERNICUS by the European Union and ESA), 1 x 1 degree tiles from its public
#              AWS bucket; slope, aspect, TPI, TRI and topographic wetness (TWI) derived here. The 90 m grid
#              is the DEM's own grid. TWI's catchments end at the edge of fine_train_region.
#  Soil:       SoilGrids 2.0 (ISRIC) at its native 250 m, read remotely and resampled (bilinear); water
#              content (field capacity, wilting point) exists only aggregated to 1 km, resampled the same way
#  Climate:    PRISM 1991-2020 monthly normals at 800 m (PRISM Climate Group, Oregon State University),
#              resampled (bilinear); April 1 snow water equivalent from SNODAS (NOAA NOHRSC, NSIDC
#              G02158), averaged over snodas_years
#  Trees:      canopy cover now = Hansen et al. Global Forest Change tree cover in 2000 (30 m), set to 0
#              where tree cover was lost since (fire, logging), averaged to 90 m; host-tree ranges from
#              Little's atlas, as in where/01_build_layers
#  Land:       SoilGrids' land mask (no soil value = water)
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(terra)
source(here("R/layers.R")) #fetch(), climate layers
source(here("R/riparian.R")) #riparian layers (species with riparian_layers <- TRUE)

terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0, todisk = TRUE)
out_file <- from_root(files$fine_layers)
cache_dir <- from_root(fine_dir)
for (d in file.path(cache_dir, c("dem", "hansen", "prism", "snodas"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
little_dir <- from_root(file.path(static_dir, "little"))
dir.create(little_dir, recursive = TRUE, showWarnings = FALSE)
hosts <- host_trees
layer_names <- static_layer_names(hosts, snowpack = TRUE)

#Grid: 3 arc-seconds, aligned with the Copernicus DEM (cell edges half a cell off whole degrees)
res_fine <- 1 / 1200
snap <- function(x, f) (f(x / res_fine + 0.5) - 0.5) * res_fine
region <- ext(snap(fine_train_region[1], floor), snap(fine_train_region[2], ceiling),
	snap(fine_train_region[3], floor), snap(fine_train_region[4], ceiling))
template <- rast(region, resolution = res_fine, crs = "EPSG:4326")
cat(sprintf("Training region %s: %d x %d cells of 3\"\n", paste(round(as.vector(region), 3), collapse = " "), nrow(template), ncol(template)))

#Reuse the layers if a previous run built them for the same region and settings
settings_file <- paste0(out_file, ".settings")
settings <- c(sprintf("extent: %.6f %.6f %.6f %.6f", xmin(region), xmax(region), ymin(region), ymax(region)),
	paste("layers:", paste(layer_names, collapse = " ")), paste("soil_depth:", soil_depth), paste("hansen:", hansen_version),
	paste("snow_threshold_c:", snow_threshold_c), paste("snodas_years:", paste(range(snodas_years), collapse = "-")),
	if (riparian_layers) paste("stream_min_area_km2:", stream_min_area_km2))
if (file.exists(out_file) && file.exists(settings_file) && identical(readLines(settings_file), settings)) {
	cat("Fine layers already built for this region and settings:", files$fine_layers, "\n")
	Sys.setFileTime(out_file, Sys.time()) #Up to date for make
	quit(save = "no")
}

##### TOPOGRAPHY #####
cat("Elevation: Copernicus GLO-90 tiles\n")
tile_lat <- floor(fine_train_region[3]):(ceiling(fine_train_region[4]) - 1)
tile_lon <- floor(fine_train_region[1]):(ceiling(fine_train_region[2]) - 1)
dem_files <- unlist(lapply(tile_lat, function(la) lapply(tile_lon, function(lo) {
	name <- sprintf("Copernicus_DSM_COG_30_%s%02d_00_%s%03d_00_DEM", if (la >= 0) "N" else "S", abs(la), if (lo >= 0) "E" else "W", abs(lo))
	fetch(sprintf("https://copernicus-dem-90m.s3.amazonaws.com/%s/%s.tif", name, name), file.path(cache_dir, "dem", paste0(name, ".tif")))
})))
dem_files <- dem_files[!is.na(dem_files)]
cat(sprintf("  %d tiles with land\n", length(dem_files)))
elevation <- resample(vrt(dem_files), template, method = "bilinear") #the grids match, so this keeps the DEM's values
names(elevation) <- "elevation"
terrain_layers <- terrain(elevation, v = c("slope", "aspect", "TPI", "TRI"), unit = "degrees")
aspect <- terrain_layers[["aspect"]] * pi / 180
topography <- c(elevation, terrain_layers[["slope"]], cos(aspect), sin(aspect), terrain_layers[["TPI"]], terrain_layers[["TRI"]],
	topographic_wetness(elevation)) #R/layers.R
names(topography) <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "twi")
topography[["northness"]] <- ifel(topography[["slope"]] == 0, 0, topography[["northness"]])
topography[["eastness"]] <- ifel(topography[["slope"]] == 0, 0, topography[["eastness"]])

##### SOIL #####
#SoilGrids units: pH x 10, soc dg/kg, nitrogen cg/kg, clay and sand g/kg; converted to pH, g/kg, g/kg, %, %
#as in the 30" layers of where/01_build_layers
soil_scale <- c(phh2o = 10, soc = 10, nitrogen = 100, clay = 10, sand = 10)
soil <- rast(lapply(soil_variables, function(v) {
	cat("Soil:", v, "\n")
	url <- sprintf("/vsicurl/https://files.isric.org/soilgrids/latest/data/%s/%s_%s_mean.vrt", v, v, soil_depth)
	for (attempt in 1:5) {
		r <- tryCatch({
			s <- rast(url)
			area <- ext(project(as.polygons(region, crs = "EPSG:4326"), crs(s))) + 2000 #m, a margin for resampling
			project(crop(s, area), template, method = "bilinear") / soil_scale[[v]]
		}, error = function(e) e)
		if (!inherits(r, "error")) return(setNames(r, paste0("soil_", v)))
		message(sprintf("  reading %s failed (%s), retry %d of 5", v, conditionMessage(r), attempt))
		Sys.sleep(2^attempt)
	}
	stop("Could not read SoilGrids ", v)
}))
cat("Soil: water content
")
soil <- c(soil, soil_water(template)) #field capacity and available water, from 1 km (R/layers.R)

##### CLIMATE #####
cat("Climate: PRISM 1991-2020 normals\n")
prism <- prism_monthly(file.path(cache_dir, "prism"))
climate_area <- region + 0.05 #a margin for resampling
climate <- derive_climate(crop(prism$tavg, climate_area), crop(prism$prec, climate_area))
climate <- resample(climate, template, method = "bilinear")
cat(sprintf("Snowpack: SNODAS April 1, %d-%d\n", min(snodas_years), max(snodas_years)))
snowpack <- resample(crop(snodas_april1(snodas_years, file.path(cache_dir, "snodas")), climate_area), template, method = "bilinear")

##### TREES #####
#Hansen tiles are 10 x 10 degrees, named by their north-west corner
cat("Tree cover: Hansen Global Forest Change", hansen_version, "\n")
tops <- seq(ceiling(fine_train_region[3] / 10) * 10, ceiling(fine_train_region[4] / 10) * 10, by = 10)
lefts <- seq(floor(fine_train_region[1] / 10) * 10, floor((fine_train_region[2] - 1e-9) / 10) * 10, by = 10)
hansen_tiles <- function(layer) unlist(lapply(tops, function(t) lapply(lefts, function(l) {
	name <- sprintf("Hansen_%s_%s_%02d%s_%03d%s.tif", hansen_version, layer, abs(t), if (t >= 0) "N" else "S", abs(l), if (l >= 0) "E" else "W")
	cat("  ", name, "\n")
	fetch(sprintf("https://storage.googleapis.com/earthenginepartners-hansen/%s/%s", hansen_version, name), file.path(cache_dir, "hansen", name))
})))
cover_2000 <- crop(vrt(hansen_tiles("treecover2000")), region + 0.01)
loss_year <- crop(vrt(hansen_tiles("lossyear")), region + 0.01)
cover_now <- lapp(c(cover_2000, loss_year), function(cover, loss) cover * (loss == 0), wopt = list(datatype = "INT1U"))
tree_cover <- resample(cover_now, template, method = "average") / 100 #fraction of the cell, as in where/01_build_layers
names(tree_cover) <- "tree_cover"

#Host-tree ranges (Little's atlas), as in where/01_build_layers
host_layers <- list()
for (code in hosts) {
	cat("Host-tree range:", code, "\n")
	f <- file.path(little_dir, paste0(code, ".geojson"))
	if (!file.exists(f)) {
		download.file(sprintf("https://raw.githubusercontent.com/wpetry/USTreeAtlas/main/geojson/%s.geojson", code), paste0(f, ".part"), mode = "wb", quiet = TRUE)
		file.rename(paste0(f, ".part"), f)
	}
	range_polygons <- project(vect(f), "EPSG:4326")
	code_field <- intersect(c("CODE", "code"), names(range_polygons))
	if (length(code_field) == 1) range_polygons <- range_polygons[range_polygons[[code_field]][[1]] == 1, ]
	host_layers[[paste0("host_", code)]] <- rasterize(range_polygons, template, field = 1, background = 0, touches = TRUE)
}
trees <- tree_cover
if (length(hosts) > 0) {
	host_stack <- rast(host_layers)
	trees <- c(trees, setNames(sum(host_stack), "host_n"), host_stack)
}

##### RIPARIAN #####
#Streams are routed on the DEM before the water mask: lakes and wide rivers still carry the flow
riparian <- if (riparian_layers) riparian_layers_for(elevation, tree_cover, file.path(from_root(static_dir), "riparian")) #R/riparian.R

##### SAVE #####
cat("Writing", files$fine_layers, "\n")
fine_layers <- mask(c(topography, soil, climate, snowpack, trees, riparian), soil[[1]]) #water: no soil value
if (!identical(names(fine_layers), layer_names)) stop("Layer names ", paste(names(fine_layers), collapse = " "), " differ from config/settings.R: ", paste(layer_names, collapse = " "))
writeRaster(fine_layers, paste0(out_file, ".part.tif"), overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "BIGTIFF=YES"))
invisible(file.rename(paste0(out_file, ".part.tif"), out_file))
writeLines(settings, settings_file)

#Figure: the layers, for checking
pdf(figure_file("fine_layers"), width = 11, height = 8.5)
plot(fine_layers, maxnl = nlyr(fine_layers), maxcell = 2e5)
invisible(dev.off())
