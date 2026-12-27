#Riparian layers for species of stream banks and floodplains (where/01_build_layers, fine/01_build_layers),
#switched on by riparian_layers <- TRUE in a species file. riparian_layers_for() returns them on the grid
#of elevation, in the order of riparian_layer_names (config/settings.R):
#  hand            height above the nearest stream (m): the stream cell this cell's flow path first reaches
#  stream_dist     distance along the flow path to that stream (m)
#  stream_area     size of that stream: log10 of its upslope area (km2)
#  upstream_forest mean tree cover of that stream's catchment (fraction): wood supply from upstream
#  flood_freq      soil flooding frequency (gNATSGO, maximum over the map unit's components): 0 none,
#                  1 very rare, 2 rare, 3 occasional, 4 frequent, 5 very frequent
#  drainage_class  soil drainage class (gNATSGO, dominant condition): 1 excessively drained ... 7 very poorly
#  fema_floodzone  fraction of the cell in FEMA's 1% annual chance flood zone (special flood hazard area)
#  gfplain         fraction of the cell in GFPLAIN250m's geomorphic floodplain (rivers > ~1000 km2)
#Streams are cells with an upslope area of at least stream_min_area_km2 (config/settings.R), on the same
#filled elevations and D8 flow as the wetness index (R/priority_flood.c). The soil and FEMA layers cover the
#conterminous US only (NA outside it); at 1 km they are averaged from a 90 m grid. Downloads are cached in
#cache_dir, shared by all species.
library(terra)

user_agent <- "sporacle-pipeline (R)"

#Retry a function that downloads something, with exponential back-off
with_retries <- function(what, f, attempts = 5) {
	for (attempt in 1:attempts) {
		result <- tryCatch(f(), error = function(e) e)
		if (!inherits(result, "error")) return(result)
		message(sprintf("  %s failed (%s), retry %d of %d", what, conditionMessage(result), attempt, attempts))
		Sys.sleep(2^attempt)
	}
	stop(what, " failed ", attempts, " times")
}

#Resampling to the template: average when the template is coarser than the source (a fraction or mean of the
#cell), nearest value otherwise. source_res_m: the source's cell size (m)
resampling <- function(template, source_res_m) {
	template_res_m <- res(template)[1] * if (is.lonlat(template)) 111320 * cos(mean(ext(template)[3:4]) * pi / 180) else 1
	if (template_res_m > 1.5 * source_res_m) "average" else "near"
}

#The template's outline in another CRS (densified, so curved edges are followed)
outline_in <- function(template, crs_to) ext(project(densify(as.polygons(ext(template), crs = crs(template)), 10000), crs_to))

##### TERRAIN (R/priority_flood.c) #####
riparian_terrain <- function(elevation, tree_cover, stream_min_area_km2, epsilon = 1e-3) {
	load_flow_routines() #R/layers.R
	cell <- cell_dimensions(elevation)
	if (!compareGeom(tree_cover, elevation, stopOnError = FALSE)) tree_cover <- resample(tree_cover, elevation, method = "bilinear")
	result <- .Call("riparian_terrain", as.double(values(elevation, mat = FALSE)), nrow(elevation), ncol(elevation), cell$dx, cell$dy,
		epsilon, as.double(values(tree_cover, mat = FALSE)), stream_min_area_km2 * 1e6)
	out <- rast(elevation, nlyrs = 4)
	values(out) <- cbind(result$hand, result$stream_dist, log10(result$stream_area / 1e6), result$upstream)
	setNames(out, c("hand", "stream_dist", "stream_area", "upstream_forest"))
}

##### SOIL: gNATSGO flooding frequency and drainage class #####
#Map unit keys from SoilWeb's gNATSGO grid service (UC Davis; the grid soilDB::mukey.wcs reads), attributes
#from USDA-NRCS Soil Data Access (muaggatt table)
gnatsgo_grid <- ext(-2356125, 2263755, 260985, 3172575) #EPSG:5070
flood_codes <- c("None" = 0, "Very rare" = 1, "Rare" = 2, "Occasional" = 3, "Frequent" = 4, "Very frequent" = 5)
drainage_codes <- c("Excessively drained" = 1, "Somewhat excessively drained" = 2, "Well drained" = 3,
	"Moderately well drained" = 4, "Somewhat poorly drained" = 5, "Poorly drained" = 6, "Very poorly drained" = 7)

sda_query <- function(sql) with_retries("Soil Data Access query", function() {
	h <- curl::new_handle(useragent = user_agent, timeout = 600,
		postfields = as.character(jsonlite::toJSON(list(query = sql, format = "JSON+COLUMNNAME"), auto_unbox = TRUE)))
	curl::handle_setheaders(h, "Content-Type" = "application/json")
	response <- curl::curl_fetch_memory("https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest", handle = h)
	if (response$status_code != 200) stop("HTTP ", response$status_code, ": ", substr(rawToChar(response$content), 1, 200))
	table <- jsonlite::fromJSON(rawToChar(response$content))$Table
	if (is.null(table)) return(NULL)
	setNames(as.data.frame(table[-1, , drop = FALSE]), table[1, ])
})

#Flooding and drainage of the map units in keys, from a cache that grows as new keys are seen
mapunit_attributes <- function(keys, cache_file) {
	known <- if (file.exists(cache_file)) read.csv(cache_file, colClasses = c("numeric", "character", "character")) else
		data.frame(mukey = numeric(0), flodfreqmax = character(0), drclassdcd = character(0))
	missing <- setdiff(keys, known$mukey)
	for (batch in split(missing, ceiling(seq_along(missing) / 5000))) {
		cat(sprintf("  Soil Data Access: attributes of %d map units\n", length(batch)))
		got <- sda_query(sprintf("SELECT mukey, flodfreqmax, drclassdcd FROM muaggatt WHERE mukey IN (%s)", paste(batch, collapse = ",")))
		got <- if (is.null(got)) data.frame() else data.frame(mukey = as.numeric(got$mukey), flodfreqmax = got$flodfreqmax, drclassdcd = got$drclassdcd)
		absent <- setdiff(batch, got$mukey) #keys without attributes: record them, so they are not asked again
		known <- rbind(known, got, data.frame(mukey = absent, flodfreqmax = rep(NA, length(absent)), drclassdcd = rep(NA, length(absent))))
		write.csv(known, cache_file, row.names = FALSE)
	}
	known[known$mukey %in% keys, ]
}

ssurgo_flooding <- function(template, cache_dir, res_m = 90, tile_px = 4000) {
	dir <- file.path(cache_dir, "gnatsgo")
	dir.create(dir, recursive = TRUE, showWarnings = FALSE)
	area <- intersect(outline_in(template, "EPSG:5070"), gnatsgo_grid)
	layer_names <- c("flood_freq", "drainage_class", "mapped")
	empty <- setNames(c(rast(template, nlyrs = 2, vals = NA), rast(template, vals = 0)), layer_names)
	if (is.null(area)) return(empty) #outside the conterminous US
	tile_m <- tile_px * res_m
	x0 <- seq(floor(xmin(area) / tile_m) * tile_m, xmax(area) - 1, by = tile_m)
	y0 <- seq(floor(ymin(area) / tile_m) * tile_m, ymax(area) - 1, by = tile_m)
	tiles <- expand.grid(x = x0, y = y0)
	cat(sprintf("  gNATSGO: %d tiles at %d m\n", nrow(tiles), res_m))
	attribute_cache <- file.path(dir, "mapunit_attributes.csv")
	classified <- character(0)
	for (k in seq_len(nrow(tiles))) {
		x <- tiles$x[k]; y <- tiles$y[k]
		out <- file.path(dir, sprintf("flood_drainage_%dm_%d_%d.tif", res_m, x, y))
		if (!file.exists(out)) {
			key_file <- file.path(dir, sprintf("mukey_%dm_%d_%d.tif", res_m, x, y))
			if (!file.exists(key_file)) with_retries(sprintf("gNATSGO tile %d of %d", k, nrow(tiles)), function() {
				url <- paste0("https://casoilresource.lawr.ucdavis.edu/cgi-bin/mapserv?map=mukey-wcs&SERVICE=WCS&VERSION=2.0.1",
					"&REQUEST=GetCoverage&COVERAGEID=gnatsgo&FORMAT=image/tiff&GEOTIFF:COMPRESSION=DEFLATE&SUBSETTINGCRS=EPSG:5070",
					sprintf("&FORMAT=GEOTIFF_FLOAT&SUBSET=x(%d,%d)&SUBSET=y(%d,%d)&RESOLUTION=x(%d)&RESOLUTION=y(%d)", x, x + tile_m, y, y + tile_m, res_m, res_m))
				part <- paste0(key_file, ".part")
				curl::curl_download(url, part, mode = "wb", handle = curl::new_handle(useragent = user_agent, timeout = 600), quiet = TRUE)
				test <- tryCatch(rast(part), error = function(e) NULL) #the service reports errors as XML
				if (is.null(test)) { unlink(part); stop("not a GeoTIFF") }
				rm(test)
				file.rename(part, key_file)
			})
			keys <- rast(key_file)
			keys <- classify(keys, cbind(0, NA)) #0: no map unit
			unique_keys <- unique(values(keys, mat = FALSE))
			unique_keys <- unique_keys[!is.na(unique_keys)]
			if (length(unique_keys) == 0) {
				result <- rast(keys, nlyrs = 2, vals = NA)
			} else {
				attributes <- mapunit_attributes(unique_keys, attribute_cache)
				result <- c(subst(keys, attributes$mukey, unname(flood_codes[attributes$flodfreqmax]), others = NA),
					subst(keys, attributes$mukey, unname(drainage_codes[attributes$drclassdcd]), others = NA))
			}
			result <- c(result, !is.na(keys)) #mapped: 1 where the soil survey has a map unit (the US, water included)
			writeRaster(setNames(result, layer_names), paste0(out, ".part.tif"), overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=DEFLATE")
			file.rename(paste0(out, ".part.tif"), out)
		}
		classified <- c(classified, out)
	}
	soil <- setNames(project(rast(lapply(1:3, function(i) vrt(classified, options = c("-b", i)))), template, method = resampling(template, res_m)), layer_names)
	soil[["mapped"]] <- classify(soil[["mapped"]], cbind(NA, 0))
	soil
}

##### FEMA FLOOD ZONES #####
#FEMA's National Flood Hazard Layer, from Esri's Living Atlas copy ("USA Flood Hazard Reduced Set"; FEMA's own
#servers refuse automated clients). Polygons of the 1% annual chance flood zone (SFHA_TF = 'T': zones A, AE,
#AH, AO, V, VE) are downloaded by 1 x 1 degree tile, simplified to ~20 m, and rasterized as the fraction of each
#cell covered. Unmapped areas count as outside the zone.
fema_service <- "https://services.arcgis.com/P3ePLMYs2RVChkJx/arcgis/rest/services/USA_Flood_Hazard_Reduced_Set_gdb/FeatureServer/0/query"

fema_tile <- function(lon, lat, dir, page_size = 750) {
	file <- file.path(dir, sprintf("sfha_%d_%d.gpkg", lon, lat))
	if (file.exists(file)) return(vect(file))
	if (file.exists(paste0(file, ".none"))) return(NULL)
	envelope <- sprintf('{"xmin":%d,"ymin":%d,"xmax":%d,"ymax":%d,"spatialReference":{"wkid":4326}}', lon, lat, lon + 1, lat + 1)
	pages <- list()
	offset <- 0
	repeat {
		query <- c(where = "SFHA_TF='T'", geometry = envelope, geometryType = "esriGeometryEnvelope", inSR = "4326",
			spatialRel = "esriSpatialRelIntersects", outFields = "OBJECTID", returnGeometry = "true", outSR = "4326",
			maxAllowableOffset = "0.0002", geometryPrecision = "6", orderByFields = "OBJECTID",
			resultOffset = offset, resultRecordCount = page_size, f = "geojson")
		url <- paste0(fema_service, "?", paste(names(query), vapply(query, curl::curl_escape, ""), sep = "=", collapse = "&"))
		page <- with_retries(sprintf("FEMA tile %d %d, offset %d", lon, lat, offset), function() {
			response <- curl::curl_fetch_memory(url, handle = curl::new_handle(useragent = user_agent, timeout = 600))
			if (response$status_code != 200) stop("HTTP ", response$status_code)
			text <- rawToChar(response$content)
			if (grepl('^\\{"error"', text)) stop(substr(text, 1, 200))
			text
		})
		n_features <- lengths(regmatches(page, gregexpr('"type":"Feature"', page, fixed = TRUE)))
		if (n_features > 0) {
			page_file <- tempfile(fileext = ".geojson")
			writeLines(page, page_file)
			pages[[length(pages) + 1]] <- vect(page_file)
		}
		if (n_features < page_size) break
		offset <- offset + page_size
	}
	if (length(pages) == 0) { file.create(paste0(file, ".none")); return(NULL) }
	zones <- crop(makeValid(vect(pages)), ext(lon, lon + 1, lat, lat + 1))
	writeVector(zones, file, overwrite = TRUE)
	zones
}

fema_floodzone <- function(template, cache_dir) {
	dir <- file.path(cache_dir, "fema")
	dir.create(dir, recursive = TRUE, showWarnings = FALSE)
	e <- ext(template)
	tiles <- expand.grid(lon = floor(xmin(e)):(ceiling(xmax(e)) - 1), lat = floor(ymin(e)):(ceiling(ymax(e)) - 1))
	#The service covers the US and its territories: skip tiles outside the conterminous US
	tiles <- tiles[tiles$lon >= -125 & tiles$lon < -66 & tiles$lat >= 24 & tiles$lat < 50, ]
	cat(sprintf("  FEMA flood zones: %d tiles\n", nrow(tiles)))
	pieces <- list()
	for (k in seq_len(nrow(tiles))) {
		if (k %% 25 == 0) cat(sprintf("  ... tile %d of %d\n", k, nrow(tiles)))
		zones <- fema_tile(tiles$lon[k], tiles$lat[k], dir)
		if (is.null(zones) || nrow(zones) == 0) next
		tile_grid <- crop(rast(template), ext(tiles$lon[k], tiles$lon[k] + 1, tiles$lat[k], tiles$lat[k] + 1))
		pieces[[length(pieces) + 1]] <- clamp(rasterize(zones, tile_grid, cover = TRUE, background = 0), upper = 1)
	}
	out <- rast(template, vals = 0)
	if (length(pieces) > 0) out <- cover(extend(crop(merge(sprc(pieces)), template), template), out)
	setNames(out, "fema_floodzone")
}

##### GFPLAIN250m #####
#Nardi et al. (2019), Scientific Data 6:180309, doi:10.1038/sdata.2018.309 (CC BY 4.0). Floodplain cells are
#0 in the North America file and everything else is missing.
gfplain_floodplain <- function(template, cache_dir) {
	dir <- file.path(cache_dir, "gfplain")
	dir.create(dir, recursive = TRUE, showWarnings = FALSE)
	tif <- file.path(dir, "NA.TIF")
	if (!file.exists(tif)) {
		rar <- fetch("https://ndownloader.figshare.com/files/12186356", file.path(dir, "GFPLAIN250m_TIFF.rar")) #R/layers.R
		#The archive is RAR: bsdtar (libarchive) reads it. Windows ships it as System32/tar.exe
		tar <- Filter(nzchar, c(file.path(Sys.getenv("SystemRoot"), "System32", "tar.exe"), Sys.which("bsdtar")))
		tar <- tar[file.exists(tar)][1]
		if (is.na(tar)) stop("Extracting GFPLAIN needs bsdtar (Windows: System32/tar.exe)")
		if (system2(tar, c("-xf", shQuote(rar), "-C", shQuote(dir), shQuote("GFPLAIN TIFF/NA.zip"))) != 0) stop("Could not extract ", rar)
		unzip(file.path(dir, "GFPLAIN TIFF", "NA.zip"), exdir = dir)
		unlink(file.path(dir, "GFPLAIN TIFF"), recursive = TRUE)
	}
	floodplain <- rast(tif)
	area <- intersect(outline_in(template, crs(floodplain)) + 0.05, ext(floodplain))
	out <- if (is.null(area)) rast(template, vals = 0) else {
		floodplain <- !is.na(crop(floodplain, area)) #1 floodplain, 0 not
		extend(project(floodplain, template, method = resampling(template, 250)), template, fill = 0)
	}
	setNames(classify(out, cbind(NA, 0)), "gfplain")
}

##### ALL #####
riparian_layers_for <- function(elevation, tree_cover, cache_dir) {
	cat("Riparian: streams (height above, distance, size, upstream forest)\n")
	terrain_layers <- riparian_terrain(elevation, tree_cover, stream_min_area_km2)
	cat("Riparian: soil flooding and drainage (gNATSGO)\n")
	soil <- ssurgo_flooding(elevation, cache_dir)
	cat("Riparian: FEMA flood zones\n")
	fema <- fema_floodzone(elevation, cache_dir)
	cat("Riparian: GFPLAIN floodplains\n")
	floodplain <- gfplain_floodplain(elevation, cache_dir)
	#FEMA maps only the US: where the soil survey has no map unit (outside the US), the zone fraction is unknown, not 0
	fema <- mask(fema, soil[["mapped"]], maskvalues = 0)
	out <- c(terrain_layers, soil[[c("flood_freq", "drainage_class")]], fema, floodplain)
	if (!identical(names(out), riparian_layer_names)) stop("Riparian layer names differ from config/settings.R")
	out
}
