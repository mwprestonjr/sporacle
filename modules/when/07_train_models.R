#when/07_train_models.R: Train and evaluate predictive models
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config/settings.R")) #Species, file names and settings

#Plots: gbm.step draws one per held-out year, saved to figures/<species>_when_model_<year>.pdf (see fit_year below)
dir.create(here("figures"), showWarnings = FALSE)

library(randomForest)
library(caret)
library(dismo)
library(pROC)
library(parallel)

#Set random seed
set.seed(seed)

#Load  file with extracted features
#(from when/05_extract_features_era5.R or _power.R, per weather_source in config/settings.R; with when/06_add_static_covariates's static covariates if when_static)
event_and_predictors_data_all <- read.table(from_root(files$model_input), header=TRUE, sep = ",")

#Folder for this run's predictions and AUC table
predictions_dir <- from_root(files$predictions_dir)
dir.create(predictions_dir, recursive = TRUE, showWarnings = FALSE)

which(is.na(event_and_predictors_data_all)) #Test for the presence of NAs (for visual inspection)

#Remove all rows with NAs
event_and_predictors_data_all <- event_and_predictors_data_all[complete.cases(event_and_predictors_data_all), ]

#Years present in the data
unique_years <- unique(c(event_and_predictors_data_all$year))

#Identify and remove highly correlated predictors
#Define predictors to use
predictors_to_use <- c(weather_predictors, if (when_static) static_layer_names()) #config/settings.R
	
predictors <- subset(event_and_predictors_data_all, select = predictors_to_use) 

#Drop constant predictors (e.g. a host-tree range that covers no record), which have no correlation
predictors <- predictors[, sapply(predictors, function(v) length(unique(v)) > 1), drop = FALSE]
	
#Calculate pairwise correlation coeficients 
correlations <- cor(predictors)
	
#Remove highly correlated predictors
highCorr <- findCorrelation(correlations, cutoff = correlation_cutoff, exact = TRUE)
predictors[,highCorr] <- list(NULL)

#Bind year of record, dependent variable and predictors
year <- event_and_predictors_data_all$year
dependent <- event_and_predictors_data_all$dependent
year_dependent_and_predictors <- cbind(year, dependent, predictors)

##################################################################
#### CALIBRATE AND EVALUATE BRT AND RF MODELS, ONE YEAR AT A TIME ####
##################################################################
#Each held-out year is independent, so years are fitted in parallel on up to
#model_cores worker processes (config/settings.R). Every year gets its own random-number
#stream derived from seed, so results do not depend on the number of cores.

#Random-number streams: one per year (L'Ecuyer-CMRG generator, as used by the parallel package)
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
year_streams <- vector("list", NROW(unique_years))
stream <- .Random.seed
for (i in seq_along(unique_years)) { year_streams[[i]] <- stream; stream <- nextRNGStream(stream) }

#Figure file for each year's gbm.step plot (paths built here so the workers need no project setup)
year_figures <- sapply(unique_years, function(y) figure_file(paste0("when_model_", y)))
year_titles <- sprintf("%s, held-out year %s", species_name, unique_years)

#Fit BRT and RF for held-out year i; returns its predictions and AUCs
fit_year <- function(i) {
	assign(".Random.seed", year_streams[[i]], envir = globalenv())
	held_out <- unique_years[i]

	#Save this year's gbm.step plot (in an interactive sequential run, draw it on screen instead)
	if (!interactive() || parallel_run) { pdf(year_figures[i]); on.exit(dev.off()) }

	##### BRT #####
	#Separate calibration and validation data sets
	#Calibration set
	base_data_calibration <- subset(year_dependent_and_predictors, year != held_out)
	base_data_calibration <- base_data_calibration[,c(-1)]#Drop year field
	#Drop descriptors
	rownames(base_data_calibration) <- NULL
	#Validation set
	base_data_validation <- subset(year_dependent_and_predictors, year == held_out)
	rownames(base_data_validation) <- NULL

	#Calculate the case weights (down-weighted or equal weights)
	prNum <- NROW(subset(base_data_calibration, dependent == "1")) # number of presences
	bgNum <- NROW(subset(base_data_calibration, dependent == "0")) # number of backgrounds
	wt <- ifelse(base_data_calibration$dependent == 1, 1, prNum / bgNum)

	#BRT calibration
	GBM.model <- gbm.step(data=base_data_calibration, gbm.x=2:NCOL(base_data_calibration), gbm.y = 1, tree.complexity = brt$tree.complexity, learning.rate = brt$learning.rate, n.folds = brt$n.folds, bag.fraction = brt$bag.fraction, family = "bernoulli", site.weights = wt, max.trees = brt$max.trees, plot.main = TRUE)
	if (is.null(GBM.model)) stop("gbm.step found no model (its message above may suggest a smaller learning rate in config/settings.R)")
	mtext(year_titles[i], side = 3, line = 0.3) #gbm.step's own title doesn't name the year

	#Predictions
	predict_GBM <- predict(GBM.model, base_data_validation, n.trees=GBM.model$n.trees, type="response")
	brt_pred <- data.frame(truth = as.numeric(as.character(base_data_validation$dependent)), predict_brt = predict_GBM,
		latitude = base_data_validation$latitude, longitude = base_data_validation$longitude)

	##### RF #####
	#Convert dependent variable to factor so that RF return probabilities
	base_data_calibration$dependent <- as.factor(base_data_calibration$dependent)
	base_data_validation$dependent <- as.factor(base_data_validation$dependent)

	#Calculating the class weights and sample size
	EventNum <- (NROW(subset(base_data_calibration, dependent == "1"))) # number of event observation records
	samplesize <- c("0" = EventNum, "1" = EventNum)

	#RF model calibration
	mod_rf <- randomForest(dependent ~ ., data = base_data_calibration, ntree = rf_ntree, sampsize = samplesize, replace = TRUE)

	#Predictions from RF
	predict_RF <- predict(mod_rf, base_data_validation, type="prob")
	rf_pred <- data.frame(truth = as.numeric(as.character(base_data_validation$dependent)), predict_rf = predict_RF[,2],
		latitude = base_data_validation$latitude, longitude = base_data_validation$longitude)

	cat("Fitted BRT and RF for held-out year", held_out, "\n")
	list(year = held_out, brt_pred = brt_pred, rf_pred = rf_pred,
		brt_auc = as.numeric(auc(brt_pred$truth, brt_pred$predict_brt, quiet = TRUE)),
		rf_auc = as.numeric(auc(rf_pred$truth, rf_pred$predict_rf, quiet = TRUE)))
}

#Run every year, catching errors so a failure names its year
run_year <- function(i) tryCatch(fit_year(i), error = function(e) list(year = unique_years[i], error = conditionMessage(e)))

n_workers <- max(1, min(model_cores, NROW(unique_years)))
parallel_run <- n_workers > 1
cat("Fitting", NROW(unique_years), "held-out years on", n_workers, if (parallel_run) "worker processes\n" else "core (sequential)\n")
if (parallel_run) {
	cl <- makeCluster(n_workers, outfile = "") #outfile = "": show the workers' progress in this console
	clusterEvalQ(cl, { library(randomForest); library(dismo); library(pROC); NULL })
	clusterExport(cl, c("fit_year", "year_streams", "unique_years", "year_dependent_and_predictors", "brt", "rf_ntree", "parallel_run", "year_figures", "year_titles"))
	year_results <- parLapply(cl, seq_along(unique_years), run_year)
	stopCluster(cl)
} else {
	year_results <- lapply(seq_along(unique_years), run_year)
}

failed <- Filter(function(r) !is.null(r$error), year_results)
if (length(failed)) stop("Model fitting failed for ", paste(sapply(failed, function(r) sprintf("%s (%s)", r$year, r$error)), collapse = "; "))

#Save each year's predictions and collect AUCs
brt_AUC_hold <- c()
rf_AUC_hold <- c()
for (r in year_results) {
	write.table(r$brt_pred, file=file.path(predictions_dir, paste0("GBM_pred_", r$year,".csv")), sep=",", row.names = FALSE)
	write.table(r$rf_pred, file=file.path(predictions_dir, paste0("RF_pred_", r$year,".csv")), sep=",", row.names = FALSE)
	brt_AUC_hold <- rbind(brt_AUC_hold, r$brt_auc)
	rf_AUC_hold <- rbind(rf_AUC_hold, r$rf_auc)
}


##########################
#### ENSEMBLE MODELS  ####
##########################

folder_brt <-  paste0(predictions_dir, "/") #Folder with BRT predictions 
folder_rf   <- paste0(predictions_dir, "/") #Folder with RF predictions
List_of_years <- unique_years

#Define variable to hold AUC of ensemble models
ensemble_AUC_hold <- c()

#Calculate ensemble predictions (average of BRT and RF)
 for (i in 1:NROW(List_of_years)) {
	brt_year <- read.table(paste0(folder_brt,"GBM_pred_", List_of_years[i],".csv"), header=TRUE, sep = ",")
	rf_year <- read.table(paste0(folder_rf,"RF_pred_", List_of_years[i],".csv"), header=TRUE, sep = ",")
	
	ensemble_pred <- (brt_year$predict_brt + rf_year$predict_rf)/2 

	#Results and diagnostics
	#AUC
	ensemble_AUC_hold <- rbind(ensemble_AUC_hold, auc(rf_year$truth, ensemble_pred, quiet = TRUE))
		
	#Prepare to save predictions
	hold_predictions_and_coords_ensemble <- as.data.frame(cbind(rf_year$truth, ensemble_pred, rf_year$latitude, rf_year$longitude))
		
	names(hold_predictions_and_coords_ensemble) <- c("truth", "predict_ensemble", "latitude", "longitude")
		
	#Write as csv
	write.table(hold_predictions_and_coords_ensemble, file=file.path(predictions_dir, paste0("Ensemble_pred_", List_of_years[i],".csv")), sep=",", row.names = FALSE) #Save as '.csv'
}

#AUC of each model for each held-out year: save and show in the console
AUC_table <- data.frame(year = unique_years, brt = as.numeric(brt_AUC_hold), rf = as.numeric(rf_AUC_hold), ensemble = as.numeric(ensemble_AUC_hold))
write.csv(AUC_table, file.path(predictions_dir, "AUC.csv"), row.names = FALSE)
print(AUC_table, digits = 3)
