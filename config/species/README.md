# Species files

One file per species, named by the species' label (letters, digits and underscores), which
`make <module> SPECIES=<label>` selects and every output file name carries. Each file is read
after [../settings.R](../settings.R), so besides the settings below it can override any global
setting for its species (e.g. `where_background <- 20000`).

| Setting | Required | Default | Meaning |
|---|---|---|---|
| `scientific_name` | yes | | Scientific name; matched exactly on GBIF (unless `gbif_taxon_name` is set), and abbreviated in figure titles |
| `observations_file` | yes | | Records: columns ID, Species, latitude, longitude, day, month, year (plus `uncertainty_m` from GBIF) |
| `gbif_download` | no | `FALSE` | `TRUE`: the data module downloads `observations_file` from GBIF if it is missing |
| `gbif_region` | no | North America | Download region: lon min, lon max, lat min, lat max |
| `gbif_country` | no | any | Only records from these countries (ISO 3166 codes, e.g. `"US"`) |
| `gbif_taxon_name` | no | `scientific_name` | Name to look up on GBIF, when its taxonomy lists the species under another name (see `C_nuda.R`) |
| `gbif_verbatim_names` | no | none | Also download records published under these names, for records GBIF files under the genus only |
| `host_trees` | no | none | Candidate host trees, as codes of Little's range maps (see the main README) |
| `species_modules` | no | `"data"` | The modules `make <module>` runs this species in when `SPECIES` is not given |
| `fine_map_region` | no | southern California | Region the fine module maps |
| `riparian_layers` | no | `FALSE` | `TRUE`: add the riparian layers (streams, soil flooding, flood zones; see the main README) to the where models. US only |
| `exclude_developed` | no | `FALSE` | `TRUE`: the where model trains on natural habitat only, dropping records with mulch or wood chips in their notes or in developed land (NLCD impervious surface), and leaves towns off its maps. US only |

To add a species, copy a file, edit it, and run e.g. `make where SPECIES=<label>`.
