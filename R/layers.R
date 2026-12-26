#Shared helpers for the static layers (where/01_build_layers, fine/01_build_layers): cached downloads and climate layers
library(terra)

#Download a file to the cache unless it is there; returns NA if the server has no such file
#(e.g. a DEM tile that is all sea). Downloads go through a .part file, so an interrupted
#download is not mistaken for a complete one.
fetch <- function(url, file) {
	if (file.exists(file)) return(file)
	if (file.exists(paste0(file, ".none"))) return(NA)
	for (attempt in 1:5) {
		status <- tryCatch({ download.file(url, paste0(file, ".part"), mode = "wb", quiet = TRUE); "ok" },
			error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
		if (identical(status, "ok")) { file.rename(paste0(file, ".part"), file); return(file) }
		unlink(paste0(file, ".part"))
		if (grepl("404|403", status)) { file.create(paste0(file, ".none")); return(NA) }
		message(sprintf("  download of %s failed (%s), retry %d of 5", basename(file), status, attempt))
		Sys.sleep(2^attempt)
	}
	stop("Could not download ", url)
}

#Climate layers from monthly mean temperature (C) and precipitation (mm), each 12 layers January-December:
#  tmean_annual  mean temperature (C)
#  precip_winter December-February precipitation (mm)
#  precip_spring March-May precipitation (mm)
#  snow_share    share of the year's precipitation that falls in months with mean temperature at or
#                below snow_threshold_c (config/settings.R): a monthly proxy for snow vs rain
derive_climate <- function(tavg, prec) {
	cold <- tavg <= snow_threshold_c
	climate <- c(mean(tavg), prec[[12]] + prec[[1]] + prec[[2]], prec[[3]] + prec[[4]] + prec[[5]], sum(prec * cold) / sum(prec))
	names(climate) <- c("tmean_annual", "precip_winter", "precip_spring", "snow_share")
	climate
}

#WorldClim 2.1 monthly normals (1970-2000) at 30 arc-seconds for an area, from the geodata
#project's 30 x 30 degree tiles (cached in cache_dir). Returns list(tavg, prec), cropped to area.
worldclim_monthly <- function(area, cache_dir) {
	dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
	#Tiles are numbered row by row from the north-west corner, 12 per row (tile 1: 180-150 W, 90-60 N).
	#(terra::cells(raster, extent) is not used: it can return fewer cells than the extent overlaps.)
	cols <- seq(floor((xmin(area) + 180) / 30), ceiling((xmax(area) + 180) / 30) - 1)
	rows <- seq(floor((90 - ymax(area)) / 30), ceiling((90 - ymin(area)) / 30) - 1)
	tiles <- as.vector(outer(cols + 1, rows * 12, "+"))
	lapply(setNames(c("tavg", "prec"), c("tavg", "prec")), function(v) {
		files <- sapply(tiles, function(t) {
			name <- sprintf("tile_%d_wc2.1_30s_%s.tif", t, v)
			fetch(paste0("https://geodata.ucdavis.edu/climate/worldclim/2_1/tiles/tile/", name), file.path(cache_dir, name))
		})
		crop(if (length(files) > 1) vrt(files) else rast(files), area)
	})
}

#PRISM 1991-2020 monthly normals at 800 m (30 arc-seconds), conterminous US. Returns list(tavg, prec).
#PRISM allows each file to be downloaded at most twice a day, so the zips are cached in cache_dir.
prism_monthly <- function(cache_dir) {
	dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
	read_element <- function(element) {
		r <- rast(sapply(sprintf("%02d", 1:12), function(m) {
			name <- sprintf("prism_%s_us_30s_2020%s_avg_30y", element, m)
			zip <- fetch(sprintf("https://ftp.prism.oregonstate.edu/normals/us/800m/%s/monthly/%s.zip", element, name), file.path(cache_dir, paste0(name, ".zip")))
			sprintf("/vsizip/%s/%s.tif", zip, name)
		}))
		crs(r) <- "EPSG:4326" #NAD83, which differs from WGS84 by about a metre
		r
	}
	list(tavg = read_element("tmean"), prec = read_element("ppt"))
}

#Mean April 1 snow water equivalent (mm) from SNODAS (NOAA NOHRSC, via NSIDC dataset G02158),
#conterminous US at 30 arc-seconds. Each year's archive holds all SNODAS products; only the
#snow water equivalent grid (product 1034) is kept, as a GeoTIFF in cache_dir.
snodas_april1 <- function(years, cache_dir) {
	dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
	year_files <- sapply(years, function(y) {
		out <- file.path(cache_dir, sprintf("snodas_swe_%d0401.tif", y))
		if (file.exists(out)) return(out)
		tar_file <- fetch(sprintf("https://noaadata.apps.nsidc.org/NOAA/G02158/masked/%d/04_Apr/SNODAS_%d0401.tar", y, y), tempfile(fileext = ".tar"))
		members <- grep("ssmv11034tS__T0001TTNATS", untar(tar_file, list = TRUE), value = TRUE)
		exdir <- tempfile()
		untar(tar_file, files = members, exdir = exdir)
		unlink(tar_file)
		header <- readLines(gzfile(file.path(exdir, grep("\\.txt\\.gz$", members, value = TRUE))))
		field <- function(label) as.numeric(sub(".*:", "", grep(paste0("^", label, ":"), header, value = TRUE)))
		nr <- field("Number of rows")
		nc <- field("Number of columns")
		con <- gzfile(file.path(exdir, grep("\\.dat\\.gz$", members, value = TRUE)), "rb")
		values <- readBin(con, "integer", n = nr * nc, size = 2, signed = TRUE, endian = "big")
		close(con)
		no_data <- field("No data value")
		values[values == (if (length(no_data) == 1) no_data else -9999)] <- NA
		r <- rast(nrows = nr, ncols = nc, crs = "EPSG:4326", extent = ext(field("Minimum x-axis coordinate"), field("Maximum x-axis coordinate"),
			field("Minimum y-axis coordinate"), field("Maximum y-axis coordinate")), vals = values) #mm (metres / 1000)
		writeRaster(r, out, datatype = "INT2S", gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
		unlink(exdir, recursive = TRUE)
		out
	})
	#The grid shifted slightly between years (by under 0.001 degrees): align to the first year, then average
	swe <- lapply(year_files, rast)
	swe <- rast(c(swe[1], lapply(swe[-1], function(r) resample(r, swe[[1]], method = "near"))))
	setNames(mean(swe, na.rm = TRUE), "snowpack_apr1")
}

#Correlation filter of the where models (where/02_train_model, fine/02_train_model): drops constant columns, then any predictor that
#correlates above cutoff with one in keep, then caret::findCorrelation on the rest. Predictors in keep
#stay even when they correlate with each other. Returns the names of the predictors kept.
filter_predictors <- function(predictors, cutoff, keep = character(0)) {
	predictors <- predictors[, sapply(predictors, function(v) length(unique(v)) > 1), drop = FALSE]
	keep <- intersect(keep, names(predictors))
	cm <- abs(cor(predictors))
	others <- setdiff(names(predictors), keep)
	if (length(keep) > 0) others <- others[apply(cm[others, keep, drop = FALSE], 1, max) <= cutoff]
	if (length(others) > 1) {
		high_corr <- caret::findCorrelation(cm[others, others], cutoff = cutoff, exact = TRUE)
		if (length(high_corr) > 0) others <- others[-high_corr]
	}
	names(predictors)[names(predictors) %in% c(keep, others)]
}
