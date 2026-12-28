# Lactarius rubidus (candy cap), from GBIF. Mycorrhizal in coastal forest: tanoak and oaks in California,
# Douglas-fir, pines and western hemlock further north, often among moss and well-rotted wood.
# Fruits in late autumn and winter. West Coast: California to Washington (the few eastern records
# are left out by gbif_region).
scientific_name <- "Lactarius rubidus"
observations_file <- "data/gbif/0_L_rubidus_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-130, -114, 30, 50) # Pacific coast states and southern British Columbia
host_trees <- c("lithdens", "queragri", "querchry", "pseumenz", "pinumuri", "pinuradi", "tsughete") # tanoak; coast live and canyon live oak; Douglas-fir; bishop and Monterey pine; western hemlock
species_modules <- c("data", "where", "fine")
# Map the LA region: Santa Monica Mountains and Angeles National Forest (San Gabriel Mountains), where
# there are a few reliable reports. The model still trains on all of California. The San Diego County
# records may be misidentified L. rufulus, but all are iNaturalist research grade, so they are kept.
fine_map_region <- c(-119.0, -117.6, 33.95, 34.8)
