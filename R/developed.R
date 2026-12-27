#Natural-habitat filter for species that also fruit on landscaping mulch and wood chips in towns
#(exclude_developed <- TRUE in a species file; where/02_train_model, where/04_map_google_earth).
#  record_remarks()     the observer's notes of GBIF records (occurrenceRemarks, habitat), to find mulch records
#  impervious_near()    mean NLCD impervious surface (%) within radius_m of points, from 30 m pixels
#  impervious_layer()   mean impervious surface (%) of each cell of a template, for masking the maps
#  natural_records()    the records not in developed land and without mulch in their notes
#  natural_background() random background cells, each tested like the records at a random point in it
#NLCD (USGS National Land Cover Database, 2021) covers the conterminous US only, through the MRLC web
#coverage service. Downloads are cached in cache_dir, shared by all species.
library(terra)

nlcd_service <- "https://www.mrlc.gov/geoserver/ows"
nlcd_impervious <- "mrlc_download__NLCD_2021_Impervious_L48"
nlcd_crs <- "EPSG:5070"
if (!exists("user_agent")) user_agent <- "sporacle-pipeline (R)"

#GetCoverage URL for an EPSG:5070 box, optionally resampled to width x height pixels
nlcd_url <- function(xmin, xmax, ymin, ymax, size = NULL) paste0(nlcd_service,
	"?service=WCS&version=2.0.1&request=GetCoverage&coverageId=", nlcd_impervious,
	sprintf("&subset=X(%.0f,%.0f)&subset=Y(%.0f,%.0f)", xmin, xmax, ymin, ymax), "&format=image/geotiff",
	if (!is.null(size)) sprintf("&SCALESIZE=i(%d),j(%d)", size[1], size[2]) else "")

#Observer's notes of GBIF records, cached in cache_file. ids: the observation IDs ("GBIF<key>"; others get NA)
record_remarks <- function(ids, cache_file) {
	cache <- if (file.exists(cache_file)) read.csv(cache_file, colClasses = "character") else
		data.frame(ID = character(0), remarks = character(0))
	todo <- setdiff(unique(ids[grepl("^GBIF[0-9]+$", ids)]), cache$ID)
	if (length(todo) > 0) {
		cat(sprintf("Fetching the notes of %d GBIF records\n", length(todo)))
		fetched <- character(0)
		for (pass in 1:3) { #GBIF refuses some requests when they come fast: retry those
			todo_pass <- setdiff(todo, names(fetched))
			if (length(todo_pass) == 0) break
			if (pass > 1) Sys.sleep(5)
			pool <- curl::new_pool(host_con = 2)
			for (id in todo_pass) curl::curl_fetch_multi(sprintf("https://api.gbif.org/v1/occurrence/%s", sub("^GBIF", "", id)),
				pool = pool, handle = curl::new_handle(useragent = user_agent, timeout = 120),
				done = local({ id <- id; function(res) if (res$status_code == 200) {
					r <- jsonlite::fromJSON(rawToChar(res$content))
					fetched[[id]] <<- paste(c(r$occurrenceRemarks, r$habitat), collapse = " | ")
				} }), fail = function(msg) NULL)
			curl::multi_run(pool = pool)
		}
		missing <- setdiff(todo, names(fetched))
		if (length(missing) > 0) message(sprintf("  %d records could not be fetched; they count as having no notes this time", length(missing)))
		if (length(fetched) > 0) {
			cache <- rbind(cache, data.frame(ID = names(fetched), remarks = unname(fetched)))
			dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
			write.csv(cache, cache_file, row.names = FALSE)
		}
	}
	cache$remarks[match(ids, cache$ID)]
}

#Mean impervious surface (%) of the 30 m NLCD pixels whose centres lie within radius_m of each point
#(lon, lat in degrees); NA outside the conterminous US. Attribute "failed": points that could not be fetched. Cached in cache_file by
#point (rounded to 1e-5 degrees, ~1 m) and radius; the uncached points are fetched 8 at a time.
impervious_near <- function(lon, lat, radius_m, cache_file) {
	key <- sprintf("%.5f %.5f %g", lon, lat, radius_m)
	cache <- if (file.exists(cache_file)) read.csv(cache_file, colClasses = c("character", "numeric")) else
		data.frame(key = character(0), impervious = numeric(0))
	todo <- which(!key %in% cache$key & !duplicated(key))
	if (length(todo) > 0) {
		cat(sprintf("Fetching NLCD impervious surface around %d points\n", length(todo)))
		xy <- crds(project(vect(cbind(lon[todo], lat[todo]), crs = "EPSG:4326"), nlcd_crs))
		tmp <- file.path(tempdir(), "nlcd_points")
		dir.create(tmp, showWarnings = FALSE)
		values <- rep(NA_real_, length(todo))
		fetched <- rep(FALSE, length(todo))
		status <- character(0)
		save_cache <- function() {
			dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
			write.csv(rbind(cache, data.frame(key = key[todo][fetched], impervious = values[fetched])), cache_file, row.names = FALSE)
		}
		for (pass in 1:4) { #the service refuses some requests when they come fast: retry those, more slowly
			pending <- which(!fetched)
			if (length(pending) == 0) break
			if (pass > 1) { message(sprintf("  retrying %d points (pass %d)", length(pending), pass)); Sys.sleep(15 * pass) }
			pool <- curl::new_pool(host_con = max(1, 5 - pass))
			for (j in seq_along(pending)) {
				i <- pending[j]
				half <- radius_m + 30 #pixels of 30 m aligned to the grid origin; the box covers every pixel centre in the circle
				url <- nlcd_url(xy[i, 1] - half, xy[i, 1] + half, xy[i, 2] - half, xy[i, 2] + half)
				curl::curl_fetch_multi(url, pool = pool, handle = curl::new_handle(useragent = user_agent, timeout = 120),
					done = local({ i <- i; function(res) {
						if (res$status_code != 200 || length(res$content) < 8 || !rawToChar(res$content[1:2]) %in% c("MM", "II")) { #not a TIFF: an error page
							status <<- c(status, as.character(res$status_code)); return()
						}
						f <- file.path(tmp, sprintf("p%d.tif", i))
						writeBin(res$content, f)
						r <- rast(f)
						v <- values(r, mat = FALSE)
						centres <- xyFromCell(r, seq_len(ncell(r)))
						inside <- (centres[, 1] - xy[i, 1])^2 + (centres[, 2] - xy[i, 2])^2 <= radius_m^2
						v <- v[inside]
						v[is.na(v)] <- 0 #the service flags 0 as no data; NLCD's own no data is 127
						v[v > 100] <- NA #127: outside the mapped area
						values[i] <<- if (all(is.na(v))) NA else mean(v, na.rm = TRUE)
						fetched[i] <<- TRUE
						unlink(f)
					} }), fail = function(msg) status <<- c(status, "network"))
				if (j %% 400 == 0 || j == length(pending)) { #run in batches, so that a long list does not open thousands of handles
					curl::multi_run(pool = pool)
					save_cache() #keep what was fetched if the run stops
					cat(sprintf("  %d of %d\n", j, length(pending)))
				}
			}
		}
		if (length(status) > 0) message("  refused requests by HTTP status: ", paste(names(table(status)), table(status), sep = " x", collapse = ", "))
		if (any(!fetched)) message(sprintf("  %d points could not be fetched", sum(!fetched)))
		cache <- rbind(cache, data.frame(key = key[todo][fetched], impervious = values[fetched]))
	}
	structure(cache$impervious[match(key, cache$key)], failed = !key %in% cache$key)
}

#Mean impervious surface (%) of each cell of template, from NLCD sampled at sample_m (nearest 30 m pixel,
#which estimates a cell's mean well when the cell holds many samples). Tiles cached in cache_dir.
impervious_layer <- function(template, cache_dir, sample_m = 240, tile_px = 2000) {
	dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
	box <- ext(outline_template(template, nlcd_crs))
	conus <- c(-2493045, 2342655, 177285, 3310005) #the coverage's extent
	xs <- seq(max(floor(box[1] / sample_m) * sample_m, conus[1]), min(box[2], conus[2]), by = tile_px * sample_m)
	ys <- seq(max(floor(box[3] / sample_m) * sample_m, conus[3]), min(box[4], conus[4]), by = tile_px * sample_m)
	tiles <- character(0)
	for (x0 in xs) for (y0 in ys) {
		f <- file.path(cache_dir, sprintf("impervious_%dm_%.0f_%.0f.tif", sample_m, x0, y0))
		if (!file.exists(f)) with_retries_nlcd(sprintf("NLCD tile %.0f %.0f", x0, y0), function() {
			part <- paste0(f, ".part")
			curl::curl_download(nlcd_url(x0, x0 + tile_px * sample_m, y0, y0 + tile_px * sample_m, c(tile_px, tile_px)), part,
				mode = "wb", handle = curl::new_handle(useragent = user_agent, timeout = 600), quiet = TRUE)
			r <- rast(part) #fails on an error page, which triggers a retry
			r <- classify(r, cbind(NA, 0)) #the service flags 0 as no data; NLCD's own no data is 127
			r <- ifel(r > 100, NA, r)
			writeRaster(r, f, datatype = "INT1U", gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
			unlink(part)
		})
		tiles <- c(tiles, f)
	}
	mosaic_tiles <- vrt(tiles)
	out <- project(mosaic_tiles, template, method = "average")
	names(out) <- "impervious"
	out
}

#The template's outline in another CRS (densified, so curved edges are followed)
outline_template <- function(template, crs_to) project(densify(as.polygons(ext(template), crs = crs(template)), 10000), crs_to)

with_retries_nlcd <- function(what, f, attempts = 5) {
	for (attempt in 1:attempts) {
		result <- tryCatch(f(), error = function(e) e)
		if (!inherits(result, "error")) return(result)
		message(sprintf("  %s failed (%s), retry %d of %d", what, conditionMessage(result), attempt, attempts))
		Sys.sleep(2^attempt)
	}
	stop(what, " failed ", attempts, " times")
}

#Natural records: drop those whose notes match substrate_pattern (mulch, wood chips, gardens) and those with more
#than developed_max_impervious % impervious surface within developed_radius_m (config/settings.R). Records outside
#NLCD (NA) are kept. Returns the kept records; attr "table" holds every record with its values and the decision.
natural_records <- function(records) {
	notes <- record_remarks(records$ID, from_root(gbif_remarks_file))
	impervious <- impervious_near(records$longitude, records$latitude, developed_radius_m, file.path(from_root(nlcd_dir), "impervious_points.csv"))
	mulch <- !is.na(notes) & grepl(substrate_pattern, notes, ignore.case = TRUE, perl = TRUE)
	if (any(attr(impervious, "failed"))) stop(sprintf("NLCD impervious surface could not be fetched for %d records; run again", sum(attr(impervious, "failed"))))
	developed <- !is.na(impervious) & impervious > developed_max_impervious
	table <- data.frame(ID = records$ID, longitude = records$longitude, latitude = records$latitude,
		impervious = round(impervious, 1), mulch_note = mulch, kept = !mulch & !developed, notes = notes)
	cat(sprintf("Natural-habitat filter: of %d records, %d have mulch or wood chips in their notes and %d more have > %g%% impervious surface within %g m; %d kept\n",
		nrow(records), sum(mulch), sum(developed & !mulch), developed_max_impervious, developed_radius_m, sum(table$kept)))
	structure(records[table$kept, ], table = table)
}

#n background cells of layer (non-NA), each tested like the records at a random point inside it (so that a cell
#with a park beside a town has the same chance as for the records); returns the cell centres, as spatSample does
natural_background <- function(layer, n) {
	kept <- NULL
	while (NROW(kept) < n) {
		candidates <- spatSample(layer, ceiling(1.3 * (n - NROW(kept))), method = "random", na.rm = TRUE, xy = TRUE, values = FALSE)
		jitter <- cbind(runif(nrow(candidates), -0.5, 0.5) * res(layer)[1], runif(nrow(candidates), -0.5, 0.5) * res(layer)[2])
		impervious <- impervious_near(candidates[, 1] + jitter[, 1], candidates[, 2] + jitter[, 2], developed_radius_m,
			file.path(from_root(nlcd_dir), "impervious_points.csv"))
		natural <- !attr(impervious, "failed") & (is.na(impervious) | impervious <= developed_max_impervious) #unfetched: draw others
		cat(sprintf("  background: %d of %d candidate cells natural (%d could not be checked)\n", sum(natural), nrow(candidates), sum(attr(impervious, "failed"))))
		kept <- unique(rbind(kept, candidates[natural, , drop = FALSE])) #a later draw can repeat a cell
	}
	kept[seq_len(n), , drop = FALSE]
}
