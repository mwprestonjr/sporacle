#Script 7. Train and evaluate predictive models
rm(list = ls())

#Load libraries
library(here) #Paths are relative to the project root
source(here("config.R")) #Species, file names and settings

#Save plots to figures/ when run with Rscript (otherwise R writes Rplots.pdf to the working directory)
if (!interactive()) { dir.create(here("figures"), showWarnings = FALSE); pdf(figure_file("Sc7")) }

library(randomForest)
library(caret)
library(dismo)
library(pROC)

#Set random seed
set.seed(seed)

#Load  file with extracted features
#(from Script 6 or 6B, per weather_source in config.R)
event_and_predictors_data_all <- read.table(from_root(files$features), header=TRUE, sep = ",")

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
predictors_to_use <- c('longitude', 'latitude', 'MET_1to2', 'MET_1to5', 'MET_5to10', 'MET_11to15', 'MET_16to20', 'MET_21to30', 'MET_31to40', 'MET_41to50', 'MET_51to60', 'MET_m1', 'MET_m2', 'MET_m3', 'MET_m4', 'MET_m5', 'MET_m6', 'MET_tr4', 'MET_tr3', 'MET_sm2', 'MET_year', 'gdd0_j', 'gdd7_j', 'gdd15_j', 'ccum5_j', 'ccum10_j', 'gdd2_90days', 'gdd2_60days', 'gdd2_30days', 'gdd2_1530days', 'gdd2_15days', 'gdd2_7days', 'ccum5_30days', 'PRE_1to2','PRE_1to4','PRE_5to8', 'PRE_9to12', 'PRE_13to16', 'PRE_1to8', 'PRE_9to16', 'PRE_17to24', 'PRE_25to32', 'PRE_33to47', 'PRE_48to62', 'PRE_m1', 'PRE_m2','PRE_m3',  'PRE_m4', 'PRE_m5', 'PRE_m6', 'PRE_m7', 'PRE_tr4', 'PRE_tr3', 'PRE_sm2', 'PRE_year', 'MIT_1to7','MIT_8to14', 'MIT_15to21', 'MAT_1to7', 'MAT_8to14', 'MAT_15to21', 'WIND_1to3', 'WIND_1to7', 'WIND_8to14', 'SNOW_1to5', 'SNOW_1to15', 'SNOW_15to30')
	
predictors <- subset(event_and_predictors_data_all, select = predictors_to_use) 
	
#Calculate pairwise correlation coeficients 
correlations <- cor(predictors)
	
#Remove highly correlated predictors
highCorr <- findCorrelation(correlations, cutoff = correlation_cutoff, exact = TRUE)
predictors[,highCorr] <- list(NULL)

#Bind year of record, dependent variable and predictors
year <- event_and_predictors_data_all$year
dependent <- event_and_predictors_data_all$dependent
year_dependent_and_predictors <- cbind(year, dependent, predictors)

##########################################
#### CALIBRATE AND EVALUATE BRT MODEL ####
##########################################

#Declare variables to hold results
brt_AUC_hold <- c()
brt_residuals_hold <- c()
selected_models_brt <- c()
	

for (i in 1:NROW(unique_years)) {

	#Separate calibration and validation data sets
	#Calibration set
	base_data_calibration <- subset(year_dependent_and_predictors, year != unique_years[i])
	base_data_calibration <- base_data_calibration[,c(-1)]#Drop year field
	#Drop descriptors
	rownames(base_data_calibration) <- NULL
	#Validation set
	base_data_validation <- subset(year_dependent_and_predictors, year == unique_years[i])
	rownames(base_data_validation) <- NULL
	base_data_validation_events_only <- base_data_validation[ which(base_data_validation$dependent==1), ]  #Subset of event (positives) only

	dependent <- base_data_calibration[,1]

    #Calculate the case weights (down-weighted or equal weights)
    prNum <- NROW(subset(base_data_calibration, dependent == "1")) # number of presences
    bgNum <- NROW(subset(base_data_calibration, dependent == "0")) # number of backgrounds
    wt <- ifelse(base_data_calibration$dependent == 1, 1, prNum / bgNum)

	#BRT calibration
	GBM.model <- gbm.step(data=base_data_calibration, gbm.x=2:NCOL(base_data_calibration), gbm.y = 1, tree.complexity = brt$tree.complexity, learning.rate = brt$learning.rate, n.folds = brt$n.folds, bag.fraction = brt$bag.fraction, family = "bernoulli", site.weights = wt, max.trees = brt$max.trees, plot.main = TRUE)
	
	#Predictions
	predict_GBM <- predict(GBM.model, base_data_validation, n.trees=GBM.model$n.trees, type="response")

	#Results and diagnostics
	#AUC
	brt_AUC_hold <- rbind(brt_AUC_hold, auc(base_data_validation$dependent, predict_GBM))
		
	#Prepare to save predictions
	hold_predictions_and_coords_brt <- cbind(as.numeric(as.character(base_data_validation$dependent)), predict_GBM, base_data_validation$latitude, base_data_validation$longitude)
		
	hold_predictions_and_coords_brt <- as.data.frame(hold_predictions_and_coords_brt)
		
	names(hold_predictions_and_coords_brt) <- c("truth", "predict_brt", "latitude", "longitude")
		
	#Write as .csv
	write.table(hold_predictions_and_coords_brt, file=file.path(predictions_dir, paste0("GBM_pred_", unique_years[i],".csv")), sep=",", row.names = FALSE)

	print("GBM model run")	
	print(i)
}


#########################################
#### CALIBRATE AND EVALUATE RF MODEL ####
#########################################

#Declare variables to hold results
rf_AUC_hold <- c()
rf_residuals_hold <- c()


#Convert dependent variable to factor so that RF return probabilities
year_dependent_and_predictors$dependent<- as.factor(year_dependent_and_predictors$dependent)

for (i in 1:NROW(unique_years)) {

	#Separate calibration and validation data sets
	#Calibration set
	base_data_calibration <- subset(year_dependent_and_predictors, year != unique_years[i])
	base_data_calibration <- base_data_calibration[,c(-1)] #Drop year field
	#Drop descriptors
	rownames(base_data_calibration) <- NULL
	
	#Validation set
	base_data_validation <- subset(year_dependent_and_predictors, year == unique_years[i])
	rownames(base_data_validation) <- NULL
	base_data_validation_events_only <- base_data_validation[ which(base_data_validation$dependent==1), ] #Subset of event (positives) only 

	#Start of RF model calibration procedures
	#Calculating the class weights and sample size
    EventNum <- (NROW(subset(base_data_calibration, dependent == "1"))) # number of event observation records
    samplesize <- c("0" = EventNum, "1" = EventNum)
    
	#RF model calibration
	mod_rf <- randomForest(dependent ~ ., data = base_data_calibration, ntree = rf_ntree, sampsize = samplesize, replace = TRUE)
 
	#Predictions from RF
	predict_RF <- predict(mod_rf, base_data_validation, type="prob")

	#Results and diagnostics
	#AUC
	rf_AUC_hold <- rbind(rf_AUC_hold, auc(base_data_validation$dependent, predict_RF[,2]))
		
	#Prepare to save predictions
	hold_predictions_and_coords_rf <- cbind(as.numeric(as.character(base_data_validation$dependent)), predict_RF[,2], base_data_validation$latitude, base_data_validation$longitude)
		
	hold_predictions_and_coords_rf <- as.data.frame(hold_predictions_and_coords_rf)
		
	names(hold_predictions_and_coords_rf) <- c("truth", "predict_rf", "latitude", "longitude")
		
	#Write as csv
	write.table(hold_predictions_and_coords_rf, file=file.path(predictions_dir, paste0("RF_pred_", unique_years[i],".csv")), sep=",", row.names = FALSE) 

	print("RF model run")
	print(i)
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
	ensemble_AUC_hold <- rbind(ensemble_AUC_hold, auc(rf_year$truth, ensemble_pred))
		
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
