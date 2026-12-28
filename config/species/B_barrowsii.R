# Boletus barrowsii (white king bolete), from GBIF. Mycorrhizal with ponderosa pine and oaks: coast
# and interior live oak in California, Gambel oak in the Southwest. Western US: California, the
# Southwest's mountains and the Rockies; fruits in the summer monsoon there, in autumn and winter in California.
scientific_name <- "Boletus barrowsii"
observations_file <- "data/gbif/0_B_barrowsii_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-125, -100, 28, 50) # western US and northern Mexico
host_trees <- c("pinupond", "pinujeff", "queragri", "querwisl", "querchry", "quergamb") # ponderosa and Jeffrey pine; coast live, interior live, canyon live and Gambel oak
species_modules <- c("data", "where", "fine")
# The default fine_map_region, southern California's Transverse and Peninsular Ranges, is the area of
# interest: the species grows there but is rarely reported, so the map shows where it may be unrecorded.
