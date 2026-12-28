# Collybia nuda (wood blewit; also Lepista nuda, Clitocybe nuda), from GBIF. Decomposes leaf litter, so it
# has no host trees; fruits in autumn and winter. Widespread: conterminous US and southern Canada here.
# It also grows in gardens, compost and parks; exclude_developed <- TRUE (with gbif_country <- "US")
# would train the where model on natural habitat only.
scientific_name <- "Collybia nuda"
observations_file <- "data/gbif/0_C_nuda_GBIF.csv"
gbif_download <- TRUE
# GBIF's taxonomy lists the species as Lepista nuda and files records named Collybia nuda (iNaturalist's
# name, over 90% of them) under the genus Collybia only, so these are fetched by name
gbif_taxon_name <- "Lepista nuda"
gbif_verbatim_names <- "Collybia nuda"
gbif_region <- c(-125, -66, 24, 50) # conterminous US and southern Canada
species_modules <- c("data", "where", "fine")
