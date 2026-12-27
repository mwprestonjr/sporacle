#where/01_build_layers.R: Build the static covariate layers (topography, soil, trees) for the study area
#Writes one multi-layer GeoTIFF on a 30 arc-second (~1 km) grid covering the records plus
#static_buffer_deg (config/settings.R). when/06_add_static_covariates extracts it at the records ("when" model, optional)
#and where/02_train_model samples background points from it and maps predictions ("where" model).
#
#Sources (read remotely: only the study area is transferred, not the global files):
#  Topography: WorldClim 2.1 elevation, 30 arc-seconds (from SRTM); slope, aspect, TPI, TRI and topographic
#              wetness (TWI; catchments end at the edge of the study area) derived here
#  Soil:       SoilGrids 2.0 (ISRIC), aggregated to 30 arc-seconds by the geodata project; water content
#              (field capacity, wilting point) aggregated to 1 km by ISRIC, read remotely and resampled
#  Climate:    WorldClim 2.1 monthly normals (1970-2000), 30 arc-seconds, from the geodata project's
#              30-degree tiles (downloaded to static_dir/worldclim); climate_layers derived here
#  Trees:      ESA WorldCover 2020 tree-cover fraction, aggregated to 30 arc-seconds by the geodata project;
#              host-tree ranges from Little's "Atlas of United States Trees" (USGS digitization, public domain)
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(terra)
source(here("R/layers.R")) #climate layers
source(here("R/riparian.R")) #riparian layers (species with riparian_layers <- TRUE)

#todisk: keep every layer in a temporary file. terra judges each layer alone against memfrac, so
#for a large study area (about 400 MB per layer for M. americana) the 20+ layers held at once
#would otherwise exhaust memory
terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0, todisk = TRUE)
out_file <- from_root(files$static_layers)
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
cache_dir <- from_root(file.path(static_dir, "little"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

#Study area: extent of the deduplicated records plus a buffer, snapped to the 30" grid
records <- read.table(from_root(files$dedup), header = TRUE, sep = ",")
res30 <- 1 / 120
snap <- function(x, f) f(x / res30) * res30
study_area <- ext(
	snap(max(-180, min(records$longitude) - static_buffer_deg), floor),
	snap(min(180, max(records$longitude) + static_buffer_deg), ceiling),
	snap(max(-90, min(records$latitude) - static_buffer_deg), floor),
	snap(min(90, max(records$latitude) + static_buffer_deg), ceiling))
hosts <- host_trees
layer_names <- static_layer_names(hosts)

#Reuse the layers if a previous run built them for the same area and settings
#(recorded in a .settings file next to the layers)
settings_file <- paste0(out_file, ".settings")
settings <- c(sprintf("extent: %.6f %.6f %.6f %.6f", xmin(study_area), xmax(study_area), ymin(study_area), ymax(study_area)),
	paste("layers:", paste(layer_names, collapse = " ")), paste("soil_depth:", soil_depth), paste("snow_threshold_c:", snow_threshold_c),
	if (riparian_layers) paste("stream_min_area_km2:", stream_min_area_km2))
if (file.exists(out_file) && file.exists(settings_file) && identical(readLines(settings_file), settings)) {
	cat("Static layers already built for this area and settings:", files$static_layers, "\n")
	Sys.setFileTime(out_file, Sys.time()) #Up to date for make
	quit(save = "no")
}
cat("Study area (lon/lat):", as.vector(study_area), "\n")

#Crop a remote global raster to the study area (GDAL reads only the blocks it needs)
read_remote <- function(url, name) {
	for (attempt in 1:5) {
		r <- tryCatch(crop(rast(url), study_area), error = function(e) e)
		if (!inherits(r, "error")) { names(r) <- name; return(r) }
		message(sprintf("  reading %s failed (%s), retry %d of 5", name, conditionMessage(r), attempt))
		Sys.sleep(2^attempt)
	}
	stop("Could not read ", url)
}
geodata_url <- "https://geodata.ucdavis.edu"

##### TOPOGRAPHY #####
cat("Topography\n")
elevation <- read_remote(paste0("/vsizip//vsicurl/", geodata_url, "/climate/worldclim/2_1/base/wc2.1_30s_elev.zip/wc2.1_30s_elev.tif"), "elevation")
#Slope and aspect in degrees; terra accounts for cell size in metres on a lon/lat grid
terrain_layers <- terrain(elevation, v = c("slope", "aspect", "TPI", "TRI"), unit = "degrees")
aspect <- terrain_layers[["aspect"]] * pi / 180
topography <- c(elevation,
	terrain_layers[["slope"]],
	setNames(cos(aspect), "northness"), #1 = north-facing, -1 = south-facing
	setNames(sin(aspect), "eastness"),  #1 = east-facing, -1 = west-facing
	terrain_layers[["TPI"]],            #topographic position: + ridge, - valley
	terrain_layers[["TRI"]],            #terrain ruggedness
	topographic_wetness(elevation))     #wetness: + valley floors and hollows, - ridges and steep slopes
names(topography) <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "twi")
#Flat cells have no aspect: treat them as facing no direction
topography[["northness"]] <- ifel(topography[["slope"]] == 0, 0, topography[["northness"]])
topography[["eastness"]] <- ifel(topography[["slope"]] == 0, 0, topography[["eastness"]])

##### SOIL #####
cat("Soil\n")
soil <- rast(lapply(soil_variables, function(v)
	read_remote(sprintf("/vsicurl/%s/geodata/soil/soilgrids/%s_%s_mean_30s.tif", geodata_url, v, soil_depth),
		paste0("soil_", v))))
soil <- c(soil, soil_water(elevation)) #field capacity and available water (R/layers.R)

##### CLIMATE #####
cat("Climate: WorldClim 2.1 monthly normals\n")
worldclim <- worldclim_monthly(study_area, from_root(file.path(static_dir, "worldclim")))
climate <- derive_climate(worldclim$tavg, worldclim$prec)
if (!compareGeom(climate, elevation, stopOnError = FALSE)) climate <- resample(climate, elevation, method = "bilinear")

##### TREES #####
cat("Tree cover\n")
tree_cover <- read_remote(paste0("/vsicurl/", geodata_url, "/geodata/landuse/WorldCover_trees_30s.tif"), "tree_cover")

#Host-tree ranges: 1 inside the species' mapped range, 0 outside (the atlas covers the
#USA, Canada and northern Mexico; outside that area a 0 means "not mapped")
host_layers <- list()
for (code in hosts) {
	cat("Host-tree range:", code, "\n")
	f <- file.path(cache_dir, paste0(code, ".geojson"))
	if (!file.exists(f)) {
		download.file(sprintf("https://raw.githubusercontent.com/wpetry/USTreeAtlas/main/geojson/%s.geojson", code),
			paste0(f, ".part"), mode = "wb", quiet = TRUE)
		file.rename(paste0(f, ".part"), f)
	}
	range_polygons <- project(vect(f), "EPSG:4326")
	#Little's polygons include holes coded as absence; keep the presence polygons
	code_field <- intersect(c("CODE", "code"), names(range_polygons))
	if (length(code_field) == 1) range_polygons <- range_polygons[range_polygons[[code_field]][[1]] == 1, ]
	host_layers[[paste0("host_", code)]] <- rasterize(range_polygons, elevation, field = 1, background = 0, touches = TRUE)
}
trees <- tree_cover
if (length(hosts) > 0) {
	host_stack <- rast(host_layers)
	trees <- c(trees, setNames(sum(host_stack), "host_n"), host_stack) #host_n = number of host species whose range covers the cell
}

##### RIPARIAN #####
riparian <- if (riparian_layers) riparian_layers_for(elevation, tree_cover, file.path(from_root(static_dir), "riparian")) #R/riparian.R

##### SAVE #####
static_layers <- c(topography, soil, climate, trees, riparian)
#Sea and lakes have no elevation: mask every layer to land
static_layers <- mask(static_layers, elevation)
if (!identical(names(static_layers), layer_names)) stop("Layer names ", paste(names(static_layers), collapse = " "), " differ from config/settings.R: ", paste(layer_names, collapse = " "))
writeRaster(static_layers, paste0(out_file, ".part.tif"), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
invisible(file.rename(paste0(out_file, ".part.tif"), out_file))
writeLines(settings, settings_file)

pdf(figure_file("where_layers"))
plot(static_layers, maxnl = nlyr(static_layers))
dev.off()
print(global(static_layers, c("mean", "min", "max"), na.rm = TRUE))
cat("Wrote", files$static_layers, "\n")
