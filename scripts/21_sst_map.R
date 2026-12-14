# =============================================================
# 21_sst_map.R
# MTC paper - Step 21 (journal revision, Reviewer 1, minor
# comment 1): map of the HadISST cells used for the shelf SST
# series and of the Bangladesh Exclusive Economic Zone (EEZ).
#
# The shelf SST series (script 06) is the mean of the HadISST 1-degree
# cells with data inside 88-93 E, 18-23 N (21 ocean cells). This
# script draws these cells over the EEZ and reports how much of the
# EEZ lies inside the box.
#
# Input : data/raw/hadisst_bd_2000_2025.csv
#         data/raw/bangladesh_eez_marineregions.geojson
#           (Marine Regions, Maritime Boundaries Geodatabase, EEZ
#            layer, feature MRGID 8481; downloaded once from the
#            Marine Regions web feature service)
# Output: outputs/tables/rev3_sst_cells_eez.csv
#         outputs/figures/paper/FigS4.png and .pdf
#
# How to run: open the project in RStudio, open this file, then
# click "Source". Needs the packages sf, maps and mapdata:
#   install.packages(c("sf", "maps", "mapdata"))
# =============================================================

library(dplyr)
library(ggplot2)
library(sf)
library(maps)
library(mapdata)

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures/paper", recursive = TRUE, showWarnings = FALSE)
sf_use_s2(FALSE)          # planar geometry operations (GEOS)
UTM <- 32646              # WGS 84 / UTM zone 46N, for areas in km2

# ---- 1. SST cells with data -----------------------------------
# same period as the shelf SST series: July 2002 to June 2025
sst <- read.csv("data/raw/hadisst_bd_2000_2025.csv") %>%
  filter(!is.na(sst), substr(time, 1, 7) >= "2002-07", substr(time, 1, 7) <= "2025-06")
cells <- sst %>% group_by(lat, lon) %>% summarise(sst_mean = mean(sst), .groups = "drop")
cell_poly <- st_sf(cells, geometry = st_sfc(lapply(seq_len(nrow(cells)), function(i) {
  x <- cells$lon[i]; y <- cells$lat[i]
  st_polygon(list(rbind(c(x - .5, y - .5), c(x + .5, y - .5), c(x + .5, y + .5),
                        c(x - .5, y + .5), c(x - .5, y - .5))))
}), crs = 4326))
box <- st_as_sfc(st_bbox(c(xmin = 88, ymin = 18, xmax = 93, ymax = 23), crs = 4326))

# ---- 2. EEZ and overlap ----------------------------------------
eez <- st_read("data/raw/bangladesh_eez_marineregions.geojson", quiet = TRUE) %>%
  st_make_valid() %>% st_union()
km2 <- function(g) as.numeric(st_area(st_transform(g, UTM))) / 1e6
eez_area <- km2(eez)
in_box   <- km2(st_intersection(eez, box))
cells_in_eez <- sum(lengths(st_intersects(cell_poly, eez)) > 0)
ocean_cells_area <- km2(st_union(cell_poly))
eez_in_cells <- km2(st_intersection(eez, st_union(cell_poly)))
res <- data.frame(
  n_sst_cells = nrow(cells),
  n_sst_cells_overlapping_eez = cells_in_eez,
  eez_area_km2 = eez_area,
  pct_eez_inside_box = 100 * in_box / eez_area,
  pct_eez_covered_by_sst_cells = 100 * eez_in_cells / eez_area,
  sst_cells_area_km2 = ocean_cells_area)
write.csv(res %>% mutate(across(where(is.numeric), ~ round(.x, 1))),
          "outputs/tables/rev3_sst_cells_eez.csv", row.names = FALSE)
cat("\n--- CHECK: SST cells and EEZ ---\n"); print(round(res, 1))

# ---- 3. Map -----------------------------------------------------
land <- st_as_sf(maps::map("worldHires", plot = FALSE, fill = TRUE,
                           xlim = c(84, 96), ylim = c(14, 26)))
# For display only, the EEZ is cut at 23 N, because north of the
# coast the polygon also contains internal waters in river channels.
eez_show <- st_intersection(eez, st_as_sfc(st_bbox(c(xmin = 85, ymin = 15, xmax = 95, ymax = 23), crs = 4326)))
cell_lab <- cells %>% mutate(label = sprintf("%.2f", sst_mean))
p <- ggplot() +
  geom_sf(data = eez_show, fill = "#bcd7ee", colour = NA) +
  geom_sf(data = cell_poly, fill = NA, colour = "grey30", linewidth = 0.3) +
  geom_sf(data = land, fill = "grey88", colour = "grey55", linewidth = 0.2) +
  geom_sf(data = box, fill = NA, colour = "black", linetype = "dashed", linewidth = 0.4) +
  geom_text(data = cell_lab, aes(lon, lat, label = label), size = 2.3, colour = "grey15") +
  coord_sf(xlim = c(86, 95), ylim = c(16.5, 24.5), expand = FALSE) +
  scale_x_continuous(breaks = seq(86, 94, 2)) + scale_y_continuous(breaks = 17:24) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_line(colour = "grey92", linewidth = 0.2),
        panel.background = element_rect(fill = "white"))
ggsave("outputs/figures/paper/FigS4.png", p, width = 12, height = 11, units = "cm", dpi = 300, bg = "white")
ggsave("outputs/figures/paper/FigS4.pdf", p, width = 12, height = 11, units = "cm", device = cairo_pdf)
cat("Saved FigS4.png and .pdf\n")
