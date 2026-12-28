# Suillus pungens (pungent slippery jack), from GBIF. Mycorrhizal with pines, mostly Monterey and bishop
# pine, also knobcone and Torrey pine; fruits in the rainy season. Coastal California (records from planted pines
# in Mexico, Hawaii and New Zealand are left out by gbif_region).
scientific_name <- "Suillus pungens"
observations_file <- "data/gbif/0_S_pungens_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-125, -114, 30, 43) # California and northern Baja California
# Little's maps show native ranges only: Monterey pine is planted far beyond its few native stands, so
# many records will fall outside the host ranges.
host_trees <- c("pinuradi", "pinumuri", "pinuatte", "pinutorr") # Monterey, bishop, knobcone and Torrey pine
species_modules <- c("data", "where", "fine")
