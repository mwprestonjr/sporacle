# Xerocomellus dryophilus (oak-loving bolete), from GBIF. Mycorrhizal with oaks, mostly coast live oak;
# fruits in the rainy season. California and northern Baja California (the few records elsewhere are left
# out by gbif_region).
scientific_name <- "Xerocomellus dryophilus"
observations_file <- "data/gbif/0_X_dryophilus_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-125, -114, 30, 43) # California and northern Baja California
host_trees <- c("queragri", "querwisl", "querchry", "querenge") # coast live, interior live, canyon live and Engelmann oak
species_modules <- c("data", "where", "fine")
