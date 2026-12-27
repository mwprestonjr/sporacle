# Psilocybe ovoideocystidiata, from GBIF. A wood-decay fungus of stream banks: it fruits on wood
# deposited or buried by floods along creeks and rivers, often among Japanese knotweed. Eastern US
# only: the riparian layers' soil and flood-zone sources cover the US, and the Pacific Northwest
# records (an introduced range) are left for a later transfer test.
scientific_name <- "Psilocybe ovoideocystidiata"
observations_file <- "data/gbif/0_P_ovoideocystidiata_GBIF.csv"
gbif_download <- TRUE
gbif_region <- c(-100, -66, 24, 50) # conterminous US east of 100 degrees W
gbif_country <- "US"
riparian_layers <- TRUE
exclude_developed <- TRUE # many records are on landscaping mulch and wood chips in towns: train on natural habitat
species_modules <- c("data", "where")
