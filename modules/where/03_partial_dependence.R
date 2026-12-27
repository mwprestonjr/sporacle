#where/03_partial_dependence.R: Response of the "where" model to each static covariate
#Partial dependence of where/02_train_model's final BRT: predicted suitability as one predictor varies while
#the others are averaged over the data. Shows which values of each predictor the model favours
#(e.g. how much soil clay), alongside the values at the presence cells and the background.
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
library(gbm)

out_dir <- from_root(files$where_dir)
fit <- readRDS(file.path(out_dir, "brt_model.rds")) #saved by where/02_train_model: final BRT and its training data
brt_model <- fit$brt
model_data <- fit$model_data
best_trees <- brt_model$gbm.call$best.trees

#Units of the static layers (where/01_build_layers)
units <- c(elevation = "m", slope = "degrees", northness = "1 = north-facing", eastness = "1 = east-facing",
	tpi = "m; negative = valley or lower slope", tri = "m", twi = "higher = wetter", soil_phh2o = "pH", soil_soc = "g/kg", soil_nitrogen = "g/kg",
	soil_clay = "%", soil_sand = "%", soil_fc = "volume % at field capacity",
	soil_awc = "volume %, field capacity - wilting point", tree_cover = "fraction of cell", host_n = "number of host ranges",
	hand = "m above the nearest stream", stream_dist = "m along the flow path", stream_area = "log10 km2 upslope",
	upstream_forest = "tree cover of the stream's catchment", flood_freq = "0 none - 5 very frequent",
	drainage_class = "1 excessively - 7 very poorly drained", fema_floodzone = "fraction in 1% flood zone",
	gfplain = "fraction in floodplain")
axis_label <- function(v) if (v %in% names(units)) sprintf("%s (%s)", v, units[[v]]) else if (startsWith(v, "host_")) paste(v, "(0 = outside range, 1 = inside)") else v

influence <- summary(brt_model, plotit = FALSE)
dir.create(here("figures"), showWarnings = FALSE)
pdf(figure_file("where_partial_dependence"), width = 11, height = 8.5)
par(mfrow = c(3, 4), mar = c(4.5, 4, 2.5, 1), oma = c(0, 0, 2, 0))
curves <- list()
for (k in seq_len(NROW(influence))) {
	v <- as.character(influence$var[k])
	x <- model_data[[v]]
	binary <- all(x %in% c(0, 1))
	pd <- plot(brt_model, i.var = v, n.trees = best_trees, continuous.resolution = 100, return.grid = TRUE, type = "response")
	names(pd) <- c("value", "suitability")
	#Binary layers: the two ends of the grid; continuous: the central 98% of the data, where the curve is supported
	pd <- if (binary) pd[c(1, NROW(pd)), ] else pd[pd$value >= quantile(x, 0.01) & pd$value <= quantile(x, 0.99), ]
	if (binary) pd$value <- c(0, 1)
	curves[[v]] <- data.frame(predictor = v, pd)
	plot(pd$value, pd$suitability, type = if (binary) "b" else "l", lwd = 2, pch = 19, xlab = axis_label(v), ylab = "partial suitability",
		main = sprintf("%s (%.1f%%)", v, influence$rel.inf[k]), cex.main = 1, cex.lab = 0.8, xaxt = if (binary) "n" else "s")
	if (binary) axis(1, at = c(0, 1), labels = c("outside", "inside")) else rug(quantile(x[model_data$dependent == 1], seq(0.05, 0.95, 0.1)), col = "red")
	if (k %% 12 == 1) mtext(sprintf("%s: partial dependence of the where model (BRT); red ticks = presence-cell deciles", species_name), outer = TRUE, cex = 0.9)
}
invisible(dev.off())
curves <- do.call(rbind, curves)
write.csv(curves, file.path(out_dir, "partial_dependence.csv"), row.names = FALSE)

#Summary per predictor: where the curve peaks, the values within 20% of its peak (lowest to highest),
#how much it rises (max / min), and the values at presence cells vs background
summary_table <- do.call(rbind, lapply(seq_len(NROW(influence)), function(k) {
	v <- as.character(influence$var[k])
	pd <- curves[curves$predictor == v, ]
	high <- pd$value[pd$suitability >= min(pd$suitability) + 0.8 * diff(range(pd$suitability))]
	p <- model_data[[v]][model_data$dependent == 1]
	b <- model_data[[v]][model_data$dependent == 0]
	data.frame(predictor = v, brt_relative_influence = round(influence$rel.inf[k], 1),
		peak_at = signif(pd$value[which.max(pd$suitability)], 3), high_from = signif(min(high), 3), high_to = signif(max(high), 3),
		rise = round(max(pd$suitability) / min(pd$suitability), 2),
		presence_q25 = signif(quantile(p, 0.25), 3), presence_median = signif(median(p), 3), presence_q75 = signif(quantile(p, 0.75), 3),
		presence_mean = signif(mean(p), 3), background_median = signif(median(b), 3), background_mean = signif(mean(b), 3))
}))
write.csv(summary_table, file.path(out_dir, "response_summary.csv"), row.names = FALSE)
print(summary_table, row.names = FALSE)
