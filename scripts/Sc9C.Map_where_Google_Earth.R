#Script 9C (extension). Full-resolution habitat map for Google Earth
#Predicts Sc9's final BRT on every 30" (~1 km) cell of the static layers (Sc9's own map uses
#coarser cells), then writes the map as a Google Earth overlay to view over satellite imagery.
#Open results/where_<species>/google_earth/<species>_habitat.kml in Google Earth (desktop or
#web: Projects > Open > Import KML file from computer); it loads the overlay (a tiled KMZ that
#sharpens as you zoom in), a legend and the record locations, from the same folder.
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config.R")) #Species, file names and settings
library(terra)
library(gbm)

terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0)
out_dir <- from_root(files$where_dir)
ge_dir <- file.path(out_dir, "google_earth")
dir.create(ge_dir, recursive = TRUE, showWarnings = FALSE)
species_name <- gsub("_", ". ", species)

fit <- readRDS(file.path(out_dir, "brt_model.rds")) #saved by Sc9: final BRT and its training data
brt_model <- fit$brt
predictor_names <- brt_model$gbm.call$predictor.names
static_layers <- rast(from_root(files$static_layers))[[predictor_names]]

##### PREDICT AT FULL RESOLUTION #####
cat(sprintf("Predicting the BRT on %d x %d cells of 30\"\n", nrow(static_layers), ncol(static_layers)))
suitability <- predict(static_layers, brt_model, n.trees = brt_model$gbm.call$best.trees, type = "response", na.rm = TRUE,
	filename = file.path(out_dir, "suitability_brt_30s.tif"), overwrite = TRUE, wopt = list(names = "brt", gdal = "COMPRESS=DEFLATE"))

#Presence locations, as in Sc9: spatially downsampled records with precise coordinates
records <- read.table(from_root(files$spatial), header = TRUE, sep = ",")
if ("uncertainty_m" %in% names(records)) records <- records[is.na(records$uncertainty_m) | records$uncertainty_m <= where_max_uncertainty_m, ]

#Classes relative to the record cells: class k = suitability at least that of the
#where_map_quantiles[k] quantile of the record cells. Below the lowest: not drawn
record_values <- extract(suitability, as.matrix(records[, c("longitude", "latitude")]))[, 1]
breaks <- quantile(record_values, where_map_quantiles, na.rm = TRUE)
classes <- classify(suitability, cbind(c(-Inf, breaks), c(breaks, Inf), seq_along(c(breaks, 0)) - 1), right = FALSE)
pct <- round(100 * c(where_map_quantiles, 1))
class_labels <- sprintf("%d-%d percentile", pct[-length(pct)], pct[-1]) #lowest drawn class first
colours <- colorRampPalette(c("#FFFF66", "#FF9900", "#E8251C", "#8B0A50"))(length(breaks))
alpha <- round(seq(150, 210, length.out = length(breaks)))

##### GOOGLE EARTH OVERLAY #####
#RGBA image: class 0 (below the lowest break) and NA cells transparent
lut <- rbind(c(0, 0, 0, 0), cbind(t(col2rgb(colours)), alpha))
rgba <- rast(lapply(1:4, function(b) classify(classes, cbind(0:length(breaks), lut[, b]), others = 0)))
rgba[is.na(rgba)] <- 0
names(rgba) <- c("red", "green", "blue", "alpha")
overlay_file <- file.path(ge_dir, paste0(species, "_suitability_overlay.kmz"))
unlink(overlay_file)
rgba <- writeRaster(rgba, file.path(tempdir(), "rgba.tif"), datatype = "INT1U", overwrite = TRUE)
writeRaster(rgba, overlay_file, filetype = "KMLSUPEROVERLAY", datatype = "INT1U", gdal = c("FORMAT=PNG"), overwrite = TRUE)

#Legend
legend_file <- file.path(ge_dir, paste0(species, "_legend.png"))
png(legend_file, width = 420, height = 60 + 34 * length(breaks), bg = "white")
par(mar = c(0, 0, 0, 0))
plot.new()
text(0.03, 0.97, sprintf("%s habitat suitability (~1 km)", species_name), adj = c(0, 1), font = 2, cex = 1.1)
text(0.03, 0.86, "compared with the cells where it was recorded:", adj = c(0, 1), cex = 0.9)
y <- 0.68 - (seq_along(breaks) - 1) * (0.56 / length(breaks))
rect(0.03, rev(y) - 0.06, 0.13, rev(y) + 0.04, col = adjustcolor(colours, alpha.f = 0.85), border = "grey40")
text(0.16, rev(y) - 0.01, class_labels, adj = c(0, 0.5), cex = 0.95)
text(0.03, 0.03, sprintf("Not drawn: below the %dth percentile. Cyan dots: records", round(100 * where_map_quantiles[1])), adj = c(0, 0), cex = 0.8, col = "grey30")
invisible(dev.off())

#Record locations as placemarks, named by date
xml_escape <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x)))
placemarks <- sprintf("    <Placemark><name>%04d-%02d-%02d</name><description>%s</description><styleUrl>#record</styleUrl><Point><coordinates>%.5f,%.5f,0</coordinates></Point></Placemark>",
	records$year, records$month, records$day, xml_escape(paste(records$ID, if ("uncertainty_m" %in% names(records)) ifelse(is.na(records$uncertainty_m), "", sprintf("(uncertainty %g m)", records$uncertainty_m)))),
	records$longitude, records$latitude)
kml <- c('<?xml version="1.0" encoding="UTF-8"?>',
	'<kml xmlns="http://www.opengis.net/kml/2.2">',
	'<Document>',
	sprintf('  <name>%s habitat suitability</name>', species_name),
	sprintf('  <description>Sporacle "where" model (Sc9 BRT on topography, soil and tree layers, 30 arc-seconds). Colours compare each cell with the cells of the %d records used to fit the model.</description>', NROW(records)),
	'  <Style id="record"><IconStyle><scale>0.5</scale><color>ffffff00</color><Icon><href>http://maps.google.com/mapfiles/kml/shapes/shaded_dot.png</href></Icon></IconStyle><LabelStyle><scale>0</scale></LabelStyle></Style>',
	sprintf('  <NetworkLink><name>Suitability</name><Link><href>%s</href></Link></NetworkLink>', basename(overlay_file)),
	sprintf('  <ScreenOverlay><name>Legend</name><Icon><href>%s</href></Icon>', basename(legend_file)),
	'    <overlayXY x="0" y="0" xunits="fraction" yunits="fraction"/><screenXY x="0.01" y="0.06" xunits="fraction" yunits="fraction"/><size x="0" y="0" xunits="pixels" yunits="pixels"/></ScreenOverlay>',
	sprintf('  <Folder><name>Records (%d)</name><visibility>1</visibility>', NROW(records)),
	placemarks,
	'  </Folder>',
	'</Document>',
	'</kml>')
kml_file <- file.path(ge_dir, paste0(species, "_habitat.kml"))
writeLines(kml, kml_file, useBytes = TRUE)

#Preview figure
pdf(figure_file("Sc9C"), width = 9, height = 8)
plot(classes, col = c(NA, colours), type = "classes", levels = c("below", class_labels), main = sprintf("%s habitat suitability, 30\" BRT", species_name), mar = c(3, 3, 3, 12))
points(records$longitude, records$latitude, pch = 20, cex = 0.25)
invisible(dev.off())
cat("Wrote", kml_file, "\n")
