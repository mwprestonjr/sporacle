#Google Earth output for habitat-suitability maps (used by where/04_map_google_earth and fine/03_map_google_earth)
#Writes into ge_dir, for Google Earth Pro (Google Earth on the web does not support
#NetworkLink or ScreenOverlay):
#  <prefix>_habitat.kml              open this: loads the files below from the same folder
#  <prefix>_suitability_overlay.kmz  the map as a tiled overlay that sharpens as you zoom in
#  <prefix>_legend.png
#Colour classes compare each cell with the cells where the species was recorded: class k
#starts at the quantiles[k] quantile of record_values. Cells below the first are transparent.
library(terra)

write_google_earth <- function(suitability, record_values, records, quantiles, ge_dir, prefix, title, resolution_label, description, preview_pdf) {
	dir.create(ge_dir, recursive = TRUE, showWarnings = FALSE)
	breaks <- quantile(record_values, quantiles, na.rm = TRUE)
	classes <- classify(suitability, cbind(c(-Inf, breaks), c(breaks, Inf), seq_along(c(breaks, 0)) - 1), right = FALSE)
	pct <- round(100 * c(quantiles, 1))
	class_labels <- sprintf("%d-%d percentile", pct[-length(pct)], pct[-1]) #lowest drawn class first
	colours <- colorRampPalette(c("#FFFF66", "#FF9900", "#E8251C", "#8B0A50"))(length(breaks))
	alpha <- round(seq(150, 210, length.out = length(breaks)))

	#Overlay: RGBA image, class 0 (below the first break) and NA cells transparent
	lut <- rbind(c(0, 0, 0, 0), cbind(t(col2rgb(colours)), alpha))
	rgba <- rast(lapply(1:4, function(b) classify(classes, cbind(0:length(breaks), lut[, b]), others = 0)))
	rgba <- subst(rgba, NA, 0)
	names(rgba) <- c("red", "green", "blue", "alpha")
	rgba <- writeRaster(rgba, tempfile(fileext = ".tif"), datatype = "INT1U", overwrite = TRUE)
	overlay_file <- file.path(ge_dir, paste0(prefix, "_suitability_overlay.kmz"))
	unlink(overlay_file)
	writeRaster(rgba, overlay_file, filetype = "KMLSUPEROVERLAY", datatype = "INT1U", gdal = c("FORMAT=PNG"), overwrite = TRUE)

	#Legend
	legend_file <- file.path(ge_dir, paste0(prefix, "_legend.png"))
	png(legend_file, width = 420, height = 60 + 34 * length(breaks), bg = "white")
	par(mar = c(0, 0, 0, 0))
	plot.new()
	text(0.03, 0.97, sprintf("%s (%s)", title, resolution_label), adj = c(0, 1), font = 2, cex = 1.1)
	text(0.03, 0.86, "compared with the cells where it was recorded:", adj = c(0, 1), cex = 0.9)
	y <- 0.68 - (seq_along(breaks) - 1) * (0.56 / length(breaks))
	rect(0.03, rev(y) - 0.06, 0.13, rev(y) + 0.04, col = adjustcolor(colours, alpha.f = 0.85), border = "grey40")
	text(0.16, rev(y) - 0.01, class_labels, adj = c(0, 0.5), cex = 0.95)
	text(0.03, 0.03, sprintf("Not drawn: below the %dth percentile. Cyan dots: records", round(100 * quantiles[1])), adj = c(0, 0), cex = 0.8, col = "grey30")
	invisible(dev.off())

	#Record locations as placemarks, named by date
	xml_escape <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x)))
	uncertainty <- if ("uncertainty_m" %in% names(records)) ifelse(is.na(records$uncertainty_m), "", sprintf("(uncertainty %g m)", records$uncertainty_m)) else ""
	placemarks <- sprintf("    <Placemark><name>%04d-%02d-%02d</name><description>%s</description><styleUrl>#record</styleUrl><Point><coordinates>%.5f,%.5f,0</coordinates></Point></Placemark>",
		records$year, records$month, records$day, xml_escape(paste(records$ID, uncertainty)), records$longitude, records$latitude)
	kml <- c('<?xml version="1.0" encoding="UTF-8"?>',
		'<kml xmlns="http://www.opengis.net/kml/2.2">',
		'<Document>',
		sprintf('  <name>%s</name>', xml_escape(title)),
		sprintf('  <description>%s</description>', xml_escape(description)),
		'  <Style id="record"><IconStyle><scale>0.5</scale><color>ffffff00</color><Icon><href>http://maps.google.com/mapfiles/kml/shapes/shaded_dot.png</href></Icon></IconStyle><LabelStyle><scale>0</scale></LabelStyle></Style>',
		sprintf('  <NetworkLink><name>Suitability</name><Link><href>%s</href></Link></NetworkLink>', basename(overlay_file)),
		sprintf('  <ScreenOverlay><name>Legend</name><Icon><href>%s</href></Icon>', basename(legend_file)),
		'    <overlayXY x="0" y="0" xunits="fraction" yunits="fraction"/><screenXY x="0.01" y="0.06" xunits="fraction" yunits="fraction"/><size x="0" y="0" xunits="pixels" yunits="pixels"/></ScreenOverlay>',
		sprintf('  <Folder><name>Records (%d)</name><visibility>1</visibility>', NROW(records)),
		placemarks,
		'  </Folder>',
		'</Document>',
		'</kml>')
	kml_file <- file.path(ge_dir, paste0(prefix, "_habitat.kml"))
	writeLines(kml, kml_file, useBytes = TRUE)

	#Preview figure
	pdf(preview_pdf, width = 9, height = 8)
	plot(classes, col = c(NA, colours), type = "classes", levels = c("below", class_labels), main = sprintf("%s, %s", title, resolution_label), mar = c(3, 3, 3, 12))
	points(records$longitude, records$latitude, pch = 20, cex = 0.3)
	invisible(dev.off())
	kml_file
}
