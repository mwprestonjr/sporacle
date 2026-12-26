#fine/02_train_model.R: Fine-resolution "where" model: records in the training region at ~90 m
#Like where/02_train_model, at 3 arc-seconds on fine/01_build_layers's layers, for one region (fine_train_region, e.g. California),
#with BRT only. Presences are the GBIF records within fine_max_uncertainty_m, one per 90 m cell;
#background points are random land cells in the region. Three evaluations:
#  - spatial block cross-validation: fine_block_deg blocks assigned to fine_folds folds
#  - transfer test: fit without the map region (fine_map_region, e.g. southern California), then
#    score that region's records against its background: can the model carry over to an area
#    it has not seen? Skipped if the map region has fewer than fine_min_transfer_presences presences.
#  - final model on all points, saved for fine/03_map_google_earth's map
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings
source(here("R/layers.R")) #filter_predictors
library(terra)
library(dismo)
library(gbm)
library(caret)
library(pROC)

set.seed(seed)
terraOptions(memfrac = terra_memfrac, tempdir = tempdir(), progress = 0)
out_dir <- from_root(files$fine_dir_out)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fine_layers <- rast(from_root(files$fine_layers))

#Presences: precise records in the region, all years, one per 90 m cell
records <- read.table(from_root(observations_file), header = TRUE, sep = ",")
in_region <- with(records, longitude >= fine_train_region[1] & longitude <= fine_train_region[2] & latitude >= fine_train_region[3] & latitude <= fine_train_region[4])
precise <- is.na(records$uncertainty_m) | records$uncertainty_m <= fine_max_uncertainty_m
cat(sprintf("%d records in the training region, %d with coordinate uncertainty <= %g m (or unstated)\n", sum(in_region), sum(in_region & precise), fine_max_uncertainty_m))
records <- records[in_region & precise, ]
presence_cells <- unique(cellFromXY(fine_layers, as.matrix(records[, c("longitude", "latitude")])))
presence <- data.frame(xyFromCell(fine_layers, presence_cells), dependent = 1)

#Background: random land cells in the region
background <- spatSample(fine_layers[["elevation"]], fine_background, method = "random", na.rm = TRUE, xy = TRUE, values = FALSE)
points <- rbind(presence, data.frame(background, dependent = 0))
points <- cbind(points, extract(fine_layers, as.matrix(points[, c("x", "y")])))
points <- points[complete.cases(points), ]
in_map_region <- with(points, x >= fine_map_region[1] & x <= fine_map_region[2] & y >= fine_map_region[3] & y <= fine_map_region[4])
cat(sprintf("%d presence cells (%d in the map region) and %d background cells with complete covariates\n",
	sum(points$dependent == 1), sum(points$dependent == 1 & in_map_region), sum(points$dependent == 0)))

#Predictors: drop constant layers, then highly correlated ones (keeping where_keep_predictors)
predictor_names <- filter_predictors(points[, names(fine_layers)], correlation_cutoff, where_keep_predictors)
predictors <- points[, predictor_names]
cat("Predictors:", predictor_names, "\n")
model_data <- data.frame(dependent = points$dependent, predictors)

#Spatial blocks of fine_block_deg, assigned at random to fine_folds folds
block <- paste(floor(points$x / fine_block_deg), floor(points$y / fine_block_deg))
block_ids <- unique(block)
fold_of_block <- setNames(sample(rep_len(1:fine_folds, length(block_ids))), block_ids)
fold <- fold_of_block[block]

#BRT; halves the learning rate if gbm.step stops before reaching enough trees (as in where/02_train_model)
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

#Tasks: the folds, "transfer" (fit outside the map region, test inside) and "final" (all data)
n_transfer <- sum(model_data$dependent == 1 & in_map_region)
do_transfer <- n_transfer >= fine_min_transfer_presences
if (!do_transfer) cat(sprintf("Skipping the transfer test: %d presence cells in the map region (fine_min_transfer_presences = %d); the map there is untested\n",
	n_transfer, fine_min_transfer_presences))
tasks <- c(as.character(seq_len(fine_folds)), if (do_transfer) "transfer", "final")
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
task_streams <- vector("list", length(tasks))
stream <- .Random.seed
for (i in seq_along(tasks)) { task_streams[[i]] <- stream; stream <- parallel::nextRNGStream(stream) }

score <- function(model, test) {
	pred <- predict(model, test, n.trees = model$gbm.call$best.trees, type = "response")
	list(pred = pred, auc = as.numeric(auc(test$dependent, pred, quiet = TRUE)))
}
fit_task <- function(i) {
	assign(".Random.seed", task_streams[[i]], envir = globalenv())
	task <- tasks[i]
	if (task == "final") return(fit_brt(model_data))
	if (task == "transfer") {
		train <- model_data[!in_map_region, ]
		test <- model_data[in_map_region, ]
		s <- score(fit_brt(train), test)
		#Each test presence's predicted suitability as a percentile of the region's background
		background_pred <- s$pred[test$dependent == 0]
		presence_percentile <- sapply(s$pred[test$dependent == 1], function(p) mean(background_pred < p))
		return(list(auc = data.frame(test = "transfer to map region", presences = sum(test$dependent == 1), background = sum(test$dependent == 0), auc = s$auc),
			presence_percentile = presence_percentile))
	}
	k <- as.integer(task)
	test <- model_data[fold == k, ]
	if (length(unique(test$dependent)) < 2) return(NULL)
	s <- score(fit_brt(model_data[fold != k, ]), test)
	list(auc = data.frame(test = paste("fold", k), presences = sum(test$dependent == 1), background = sum(test$dependent == 0), auc = s$auc))
}
run_task <- function(i) tryCatch(fit_task(i), error = function(e) structure(conditionMessage(e), class = "task_error"))

n_workers <- max(1, min(model_cores, length(tasks)))
cat("Fitting", fine_folds, if (do_transfer) "folds, the transfer test" else "folds", "and the final model on", n_workers, "worker processes\n")
if (n_workers > 1) {
	cl <- parallel::makeCluster(n_workers)
	parallel::clusterEvalQ(cl, { library(dismo); library(pROC); NULL })
	parallel::clusterExport(cl, c("fit_task", "fit_brt", "score", "tasks", "task_streams", "model_data", "fold", "in_map_region", "where_brt"))
	results <- parallel::parLapply(cl, seq_along(tasks), run_task)
	parallel::stopCluster(cl)
} else {
	results <- lapply(seq_along(tasks), run_task)
}
failed <- sapply(results, inherits, "task_error")
if (any(failed)) stop(paste(sprintf("task %s: %s", tasks[failed], unlist(results[failed])), collapse = "; "))
names(results) <- tasks

auc_table <- do.call(rbind, lapply(results[tasks != "final"], function(r) r$auc))
auc_table$auc <- round(auc_table$auc, 3)
write.table(auc_table, file = file.path(out_dir, "AUC.csv"), sep = ",", row.names = FALSE)
print(auc_table, row.names = FALSE)
percentile <- results$transfer$presence_percentile
if (do_transfer) cat(sprintf("Transfer test: map-region records score above %s of the region's background (median %.0f%%)\n",
	paste(sprintf("%.0f%%", 100 * sort(percentile)), collapse = ", "), 100 * median(percentile)))

brt_model <- results$final
importance <- summary(brt_model, plotit = FALSE)
names(importance) <- c("predictor", "brt_relative_influence")
write.table(importance, file = file.path(out_dir, "variable_importance.csv"), sep = ",", row.names = FALSE)
print(importance, row.names = FALSE, digits = 3)

#Final BRT and its training data, for fine/03_map_google_earth's map; written last: the Makefile's marker that fine/02_train_model finished
saveRDS(list(brt = brt_model, model_data = model_data, presence = points[points$dependent == 1, c("x", "y")]), file.path(out_dir, "brt_model.rds"))
cat("Wrote", files$fine_dir_out, "\n")
