#where/02_train_model.R: "Where" model: habitat suitability from the static covariates
#when/07_train_models's "when" model compares each observation with random dates at the same place, so it
#learns timing but not habitat. This model compares observation locations with random
#background locations in the study area, using the static layers from where/01_build_layers (topography,
#soil, trees). Evaluated by spatial block cross-validation (250 km cells as blocks),
#then refitted on all data and mapped.
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
source(here("R/layers.R")) #filter_predictors
if (exclude_developed) source(here("R/developed.R")) #natural_records, natural_background, impervious_layer
library(terra)
library(dismo)
library(gbm) #summary() and predict() methods for the BRT models fitted on worker processes
library(randomForest)
library(caret)
library(pROC)

set.seed(seed)
terraOptions(memfrac = terra_memfrac, tempdir = tempdir())
out_dir <- from_root(files$where_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(here("figures"), showWarnings = FALSE)
pdf(figure_file("where_model"))

static_layers <- rast(from_root(files$static_layers))

#Presences: spatially downsampled records (data/03_remove_spatial_bias) with precise coordinates, one per 30" cell
records <- read.table(from_root(files$spatial), header = TRUE, sep = ",")
if ("uncertainty_m" %in% names(records)) {
	precise <- is.na(records$uncertainty_m) | records$uncertainty_m <= where_max_uncertainty_m
	cat(sprintf("%d of %d records have coordinate uncertainty <= %g m (or unstated)\n", sum(precise), NROW(records), where_max_uncertainty_m))
	records <- records[precise, ]
}
#Natural habitat only (exclude_developed): drop mulch records and records in developed land
if (exclude_developed) {
	records <- natural_records(records)
	record_table <- attr(records, "table")
	write.table(record_table, file = file.path(out_dir, "natural_habitat_filter.csv"), sep = ",", row.names = FALSE)
	plot(record_table$longitude, record_table$latitude, pch = 20, cex = 0.6, asp = 1 / cos(mean(record_table$latitude) * pi / 180),
		col = ifelse(record_table$kept, "darkgreen", ifelse(record_table$mulch_note, "orange", "red")), xlab = "Longitude", ylab = "Latitude",
		main = sprintf("Natural-habitat filter: %d of %d records kept", sum(record_table$kept), nrow(record_table)))
	maps::map("state", add = TRUE, col = "grey60", lwd = 0.5)
	legend("bottomright", c("kept", "mulch or wood chips in notes", sprintf("> %g%% impervious within %g m", developed_max_impervious, developed_radius_m)),
		col = c("darkgreen", "orange", "red"), pch = 20, cex = 0.8, bg = "white")
}
#Records the model uses, for where/04_map_google_earth
write.table(records, file = file.path(out_dir, "presence_records.csv"), sep = ",", row.names = FALSE)
presence_cells <- unique(cellFromXY(static_layers, as.matrix(records[, c("longitude", "latitude")])))
presence_cells <- presence_cells[!is.na(presence_cells)]
presence <- data.frame(xyFromCell(static_layers, presence_cells), dependent = 1)

#Background: random land cells in the study area (natural ones only with exclude_developed)
background <- if (exclude_developed) natural_background(static_layers[[1]], where_background) else
	spatSample(static_layers[[1]], where_background, method = "random", na.rm = TRUE, xy = TRUE, values = FALSE)
background <- data.frame(background, dependent = 0)

points <- rbind(presence, background)
points <- cbind(points, extract(static_layers, as.matrix(points[, c("x", "y")])))
points <- points[complete.cases(points), ]
cat(sprintf("%d presence cells and %d background cells with complete covariates\n", sum(points$dependent == 1), sum(points$dependent == 0)))

#Predictors: drop constant layers (e.g. a host range absent from the area), then highly correlated ones
#(keeping where_keep_predictors)
predictor_names <- filter_predictors(points[, names(static_layers)], correlation_cutoff, where_keep_predictors)
predictors <- points[, predictor_names]
cat("Predictors:", predictor_names, "\n")
model_data <- data.frame(dependent = points$dependent, predictors)

#Spatial blocks: the 250 km grid cells, assigned at random to where_folds folds
grid_250km <- vect(from_root(grid_250km_file))
block <- extract(grid_250km, vect(points[, c("x", "y")], geom = c("x", "y"), crs = crs(grid_250km)))
block <- block$CELLID[!duplicated(block$id.y)] #a point on a cell boundary matches two cells: keep one
block[is.na(block)] <- "none"
block_ids <- unique(block)
fold_of_block <- setNames(sample(rep_len(1:where_folds, length(block_ids))), block_ids)
fold <- fold_of_block[as.character(block)]

#BRT; halves the learning rate if gbm.step stops before reaching enough trees
fit_brt <- function(data) {
	learning_rate <- where_brt$learning.rate
	for (attempt in 1:4) {
		model <- gbm.step(data = data, gbm.x = 2:ncol(data), gbm.y = 1, family = "bernoulli",
			tree.complexity = where_brt$tree.complexity, learning.rate = learning_rate,
			bag.fraction = where_brt$bag.fraction, n.folds = where_brt$n.folds, max.trees = where_brt$max.trees,
			plot.main = FALSE, silent = TRUE)
		if (!is.null(model)) return(model)
		learning_rate <- learning_rate / 2
		message("gbm.step did not converge; retrying with learning rate ", learning_rate)
	}
	stop("gbm.step did not converge")
}
#RF with equal numbers of presences and background points in each tree
fit_rf <- function(data) {
	n_presence <- sum(data$dependent == 1)
	randomForest(x = data[, -1], y = as.factor(data$dependent), ntree = where_rf_ntree,
		strata = as.factor(data$dependent), sampsize = c(n_presence, n_presence))
}
predict_rf <- function(model, newdata) predict(model, newdata, type = "prob")[, "1"]

##### SPATIAL BLOCK CROSS-VALIDATION AND FINAL MODELS #####
#The where_folds cross-validation fits and the final fit on all data are independent, so they run
#in parallel on up to model_cores worker processes (config/settings.R), each with its own random stream.
tasks <- c(seq_len(where_folds), 0) #0 = final models on all data
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
task_streams <- vector("list", length(tasks))
stream <- .Random.seed
for (i in seq_along(tasks)) { task_streams[[i]] <- stream; stream <- parallel::nextRNGStream(stream) }

#Fold k: fit without fold k, return its AUCs. Task 0: fit on all data, return the models.
fit_task <- function(i) {
	assign(".Random.seed", task_streams[[i]], envir = globalenv())
	k <- tasks[i]
	if (k == 0) return(list(brt = fit_brt(model_data), rf = fit_rf(model_data)))
	train <- model_data[fold != k, ]
	test <- model_data[fold == k, ]
	if (length(unique(test$dependent)) < 2) return(NULL) #a fold with only background points
	brt_model <- fit_brt(train)
	brt_pred <- predict(brt_model, test, n.trees = brt_model$gbm.call$best.trees, type = "response")
	rf_pred <- predict_rf(fit_rf(train), test)
	data.frame(fold = k, presences = sum(test$dependent == 1),
		brt = as.numeric(auc(test$dependent, brt_pred, quiet = TRUE)), rf = as.numeric(auc(test$dependent, rf_pred, quiet = TRUE)),
		ensemble = as.numeric(auc(test$dependent, (brt_pred + rf_pred) / 2, quiet = TRUE)))
}
run_task <- function(i) tryCatch(fit_task(i), error = function(e) structure(conditionMessage(e), class = "task_error"))

n_workers <- max(1, min(model_cores, length(tasks)))
if (n_workers > 1) {
	cat("Fitting", where_folds, "folds and the final models on", n_workers, "worker processes\n")
	cl <- parallel::makeCluster(n_workers)
	parallel::clusterEvalQ(cl, { library(dismo); library(randomForest); library(pROC); NULL })
	parallel::clusterExport(cl, c("fit_task", "fit_brt", "fit_rf", "predict_rf", "tasks", "task_streams",
		"model_data", "fold", "where_brt", "where_rf_ntree"))
	results <- parallel::parLapply(cl, seq_along(tasks), run_task)
	parallel::stopCluster(cl)
} else {
	results <- lapply(seq_along(tasks), run_task)
}
failed <- sapply(results, inherits, "task_error")
if (any(failed)) stop(paste(sprintf("task %s: %s", ifelse(tasks[failed] == 0, "final", paste("fold", tasks[failed])), unlist(results[failed])), collapse = "; "))

auc_table <- do.call(rbind, results[tasks != 0])
skipped <- setdiff(seq_len(where_folds), auc_table$fold)
if (length(skipped) > 0) cat("Folds with no presences, skipped:", skipped, "\n")
auc_table[, c("brt", "rf", "ensemble")] <- round(auc_table[, c("brt", "rf", "ensemble")], 3)
write.table(auc_table, file = file.path(out_dir, "AUC_spatial_blocks.csv"), sep = ",", row.names = FALSE)
print(auc_table)
cat("Mean AUC:", round(colMeans(auc_table[, c("brt", "rf", "ensemble")]), 3), "\n")

brt_model <- results[[which(tasks == 0)]]$brt
rf_model <- results[[which(tasks == 0)]]$rf

importance <- data.frame(predictor = predictor_names,
	brt_relative_influence = summary(brt_model, plotit = FALSE)[predictor_names, "rel.inf"],
	rf_mean_decrease_gini = importance(rf_model)[predictor_names, "MeanDecreaseGini"])
importance <- importance[order(-importance$brt_relative_influence), ]
write.table(importance, file = file.path(out_dir, "variable_importance.csv"), sep = ",", row.names = FALSE)
print(importance)

#Map on a coarser grid (where_map_aggregate cells of 30") to keep prediction time reasonable
map_layers <- static_layers[[predictor_names]]
if (where_map_aggregate > 1) map_layers <- aggregate(map_layers, where_map_aggregate, fun = "mean", na.rm = TRUE)
brt_map <- predict(map_layers, brt_model, n.trees = brt_model$gbm.call$best.trees, type = "response", na.rm = TRUE)
rf_map <- predict(map_layers, rf_model, fun = predict_rf, na.rm = TRUE)
suitability <- c(brt_map, rf_map, (brt_map + rf_map) / 2)
names(suitability) <- c("brt", "rf", "ensemble")
#Natural habitat only: leave out towns and cities, where the model does not apply. The impervious surface of each 30"
#cell is saved for where/04_map_google_earth.
if (exclude_developed) {
	impervious <- impervious_layer(static_layers[[1]], file.path(from_root(nlcd_dir), "tiles"))
	writeRaster(impervious, file.path(out_dir, "impervious_30s.tif"), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
	impervious_map <- if (where_map_aggregate > 1) aggregate(impervious, where_map_aggregate, fun = "mean", na.rm = TRUE) else impervious
	suitability <- mask(suitability, impervious_map > developed_map_max_impervious, maskvalues = TRUE)
}
writeRaster(suitability, file.path(out_dir, "suitability.tif"), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))

plot(suitability[["ensemble"]], main = sprintf("%s habitat suitability (ensemble)", species_name))
points(presence$x, presence$y, pch = 20, cex = 0.3)
par(mar = c(4, 9, 3, 1)) #room for the predictor names
barplot(rev(importance$brt_relative_influence), names.arg = rev(importance$predictor), horiz = TRUE, las = 1,
	cex.names = 0.6, main = "BRT relative influence (%)")
invisible(dev.off())
#Final BRT and its training data, for where/03_partial_dependence's partial dependence. Written last: the Makefile's marker that where/02_train_model finished
saveRDS(list(brt = brt_model, model_data = model_data), file.path(out_dir, "brt_model.rds"))
cat("Wrote", files$where_dir, "\n")
