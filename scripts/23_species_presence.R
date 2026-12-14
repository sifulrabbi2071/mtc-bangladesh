# =============================================================
# 23_species_presence.R
# MTC paper - Step 23 (journal revision, Reviewer 1, minor
# comment 2): evidence that each representative species occurs in
# Bangladesh.
#
# Two independent sources are combined:
#   1. OBIS and GBIF occurrence records (data/raw/occurrences_io.csv)
#      inside the Bangladesh EEZ (Marine Regions, MRGID 8481) or
#      inside the land area of Bangladesh (estuarine and river
#      records, for example in the Sundarbans);
#   2. FishBase/SeaLifeBase country records for Bangladesh and the
#      importance to fisheries (data/raw/species_country_records.csv,
#      taken from the FishBase and SeaLifeBase species and country
#      tables, version 25.04, and checked against the FishBase
#      website on 14 December 2026).
#
# Input : data/raw/occurrences_io.csv
#         data/raw/bangladesh_eez_marineregions.geojson
#         data/raw/species_country_records.csv
# Output: outputs/tables/rev3_species_presence.csv
#
# How to run: open the project in RStudio, open this file, then
# click "Source". Needs the packages sf, maps and mapdata.
# =============================================================

library(dplyr)
library(sf)
library(maps)
library(mapdata)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
sf_use_s2(FALSE)

occ <- read.csv("data/raw/occurrences_io.csv") %>% filter(!is.na(lat), !is.na(lon))
pts <- st_as_sf(occ, coords = c("lon", "lat"), crs = 4326)
eez <- st_read("data/raw/bangladesh_eez_marineregions.geojson", quiet = TRUE) %>%
  st_make_valid() %>% st_union() %>% st_set_crs(4326)
bgd <- st_as_sf(maps::map("worldHires", "Bangladesh", plot = FALSE, fill = TRUE)) %>%
  st_make_valid() %>% st_union() %>% st_set_crs(4326)

occ$in_eez  <- lengths(st_intersects(pts, eez)) > 0
occ$in_land <- lengths(st_intersects(pts, bgd)) > 0 & !occ$in_eez

rec <- occ %>% group_by(species) %>%
  summarise(records_in_eez = sum(in_eez), records_estuarine = sum(in_land), .groups = "drop")
cr  <- read.csv("data/raw/species_country_records.csv")
out <- cr %>% left_join(rec, by = "species") %>%
  mutate(across(c(records_in_eez, records_estuarine), ~ ifelse(is.na(.x), 0L, .x)),
         obis_gbif_bangladesh = records_in_eez + records_estuarine > 0,
         any_evidence = obis_gbif_bangladesh | country_record_bangladesh == "yes")
write.csv(out, "outputs/tables/rev3_species_presence.csv", row.names = FALSE)

cat("\n--- CHECK: evidence of presence in Bangladesh ---\n")
print(as.data.frame(out %>% select(group, species, records_in_eez, records_estuarine,
                                   country_record_bangladesh, importance)), row.names = FALSE)
cat("\nSpecies with OBIS/GBIF records in Bangladesh waters:", sum(out$obis_gbif_bangladesh), "of", nrow(out),
    "\nSpecies with a country record:", sum(out$country_record_bangladesh == "yes"),
    "\nSpecies with at least one source:", sum(out$any_evidence),
    "\nSpecies with a fisheries importance given:", sum(out$importance != "not given"), "\n")
