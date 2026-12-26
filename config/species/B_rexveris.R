# Boletus rex-veris (spring king bolete), from GBIF. Sierra Nevada and Cascades conifer forest;
# fruits at snowmelt.
scientific_name <- "Boletus rex-veris"
observations_file <- "data/gbif/0_B_rexveris_GBIF.csv"
gbif_download <- TRUE
host_trees <- c("abieconc", "abiemagn", "pinupond", "pinujeff", "pinulamb") # white and red fir; ponderosa, Jeffrey and sugar pine
species_modules <- c("data", "where", "fine")
fine_map_region <- c(-121.5, -117.5, 35.5, 40.5) # Sierra Nevada: no records in the default southern California region
