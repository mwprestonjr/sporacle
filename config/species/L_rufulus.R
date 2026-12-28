# Lactarius rufulus (hot milk cap), from GBIF. Mycorrhizal with California's oaks, mostly coast live
# oak; fruits in the rainy season. California only.
scientific_name <- "Lactarius rufulus"
observations_file <- "data/gbif/0_L_rufulus_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-125, -114, 30, 43) # California and northern Baja California
host_trees <- c("queragri", "querwisl", "querchry", "querkell", "querloba", "querdoug") # coast live, interior live, canyon live, black, valley and blue oak
species_modules <- c("data", "where", "fine")
