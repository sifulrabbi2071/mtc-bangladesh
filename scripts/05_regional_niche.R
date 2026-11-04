# =============================================================
# 05_regional_niche.R
# MTC paper - Step 5c: is the MTC decline an artifact of the
# AquaMaps temperature values?
#
# AquaMaps preferred temperatures come from each species' WHOLE
# range. Hilsa and Bombay duck also live in cooler seas (e.g. the
# East China Sea), which may make them look like "cool" species.
# Here we re-estimate every species' temperature using ONLY its
# records in the northern Indian Ocean, then recompute the MTC.
#
#   1. Download sea surface temperature (HadISST, 1 degree,
#      monthly, 2010-2019) for the box 30-100 E, 15 S-30 N, and
#      average it per 1-degree cell.
#   2. Download occurrence records of each species inside the same
#      box from OBIS and GBIF.
#   3. Regional thermal niche of a species = mean SST of the
#      1-degree cells where it was recorded (each cell counted
#      once, as AquaMaps does).
#   4. Recompute the MTC with these regional temperatures and
#      compare with the AquaMaps-based MTC.
#
# Input : data/processed/species_traits.csv
#         data/processed/marine_catch_long.csv
# Output: data/raw/hadisst_io_2010_2019.csv   (downloaded once)
#         data/raw/occurrences_io.csv         (downloaded once)
#         data/processed/species_traits_regional.csv
#         outputs/tables/mtc_temperature_source.csv
#         outputs/figures/fig04_niche_comparison.png
#         outputs/figures/fig05_mtc_temperature_source.png
#
# The first run downloads data (about 15 MB + occurrence records)
# and can take 5-10 minutes. Later runs reuse the saved files.
# To download again, delete the two files in data/raw first.
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)
library(jsonlite)

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)   # allow slow downloads

# The study box: northern Indian Ocean (Arabian Sea, Bay of Bengal,
# Andaman Sea). It excludes the South China Sea and East Asia.
LON_MIN <- 30; LON_MAX <- 100; LAT_MIN <- -15; LAT_MAX <- 30
BOX_WKT <- sprintf("POLYGON((%s %s,%s %s,%s %s,%s %s,%s %s))",
                   LON_MIN, LAT_MIN, LON_MAX, LAT_MIN, LON_MAX, LAT_MAX,
                   LON_MIN, LAT_MAX, LON_MIN, LAT_MIN)

# ---- 1. Sea surface temperature per 1-degree cell ------------
sst_file <- "data/raw/hadisst_io_2010_2019.csv"

# Download one year at a time (small requests are more reliable on
# slow connections). Each year is tried up to 3 times. The file is
# written only when all years have arrived, so a failed run never
# leaves a broken file behind.
download_sst_year <- function(yr, tries = 3) {
  url <- paste0("https://coastwatch.pfeg.noaa.gov/erddap/griddap/erdHadISST.csv?",
                "sst%5B(", yr, "-01-01):1:(", yr, "-12-31)%5D",
                "%5B(", LAT_MAX - 0.5, "):1:(", LAT_MIN + 0.5, ")%5D",
                "%5B(", LON_MIN + 0.5, "):1:(", LON_MAX - 0.5, ")%5D")
  for (i in seq_len(tries)) {
    tmp <- tempfile(fileext = ".csv")
    ok  <- tryCatch({
      download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) {
      # the first row under the header holds units, so skip it
      return(read.csv(tmp, skip = 2, header = FALSE,
                      col.names = c("time", "lat", "lon", "sst")))
    }
    cat("    year", yr, "- attempt", i, "failed, trying again...\n")
  }
  stop("Could not download SST for ", yr,
       ". Check the internet connection and run the script again.")
}

if (!file.exists(sst_file)) {
  cat("Downloading HadISST, one year at a time (about 1.5 MB each)...\n")
  sst_list <- lapply(2010:2019, function(yr) {
    cat("  ", yr, "\n")
    download_sst_year(yr)
  })
  write.csv(bind_rows(sst_list), sst_file, row.names = FALSE)
}
sst_raw <- read.csv(sst_file)

sst_cell <- sst_raw %>%
  filter(!is.na(sst)) %>%
  group_by(lat, lon) %>%
  summarise(sst_mean = mean(sst), .groups = "drop")

cat("\n--- CHECK 1: SST cells with data:", nrow(sst_cell),
    "| range:", round(min(sst_cell$sst_mean), 1), "to",
    round(max(sst_cell$sst_mean), 1), "C ---\n")

# ---- 2. Occurrence records from OBIS and GBIF ----------------
traits <- read.csv("data/processed/species_traits.csv")
species_list <- unique(traits$species)

get_obis <- function(sp) {
  url <- paste0("https://api.obis.org/v3/occurrence?size=10000",
                "&fields=decimalLatitude,decimalLongitude",
                "&scientificname=", URLencode(sp, reserved = TRUE),
                "&geometry=", URLencode(BOX_WKT, reserved = TRUE))
  res <- tryCatch(fromJSON(url), error = function(e) NULL)
  if (is.null(res) || length(res$results) == 0 || NROW(res$results) == 0) return(NULL)
  data.frame(lat = res$results$decimalLatitude,
             lon = res$results$decimalLongitude, source = "OBIS")
}

get_gbif <- function(sp, max_records = 3000) {
  out <- list(); offset <- 0
  repeat {
    url <- paste0("https://api.gbif.org/v1/occurrence/search?limit=300",
                  "&hasCoordinate=true&hasGeospatialIssue=false",
                  "&offset=", offset,
                  "&scientificName=", URLencode(sp, reserved = TRUE),
                  "&geometry=", URLencode(BOX_WKT, reserved = TRUE))
    res <- tryCatch(fromJSON(url), error = function(e) NULL)
    if (is.null(res) || length(res$results) == 0 || NROW(res$results) == 0) break
    out[[length(out) + 1]] <- data.frame(lat = res$results$decimalLatitude,
                                         lon = res$results$decimalLongitude,
                                         source = "GBIF")
    offset <- offset + 300
    if (isTRUE(res$endOfRecords) || offset >= max_records) break
  }
  bind_rows(out)
}

occ_file <- "data/raw/occurrences_io.csv"
if (!file.exists(occ_file)) {
  cat("\nDownloading occurrence records (one species at a time)...\n")
  occ <- bind_rows(lapply(species_list, function(sp) {
    cat("  ", sp, "\n")
    x <- bind_rows(get_obis(sp), get_gbif(sp))
    if (nrow(x) > 0) x$species <- sp
    x
  }))
  write.csv(occ, occ_file, row.names = FALSE)
}
occ <- read.csv(occ_file)

# ---- 3. Regional thermal niche -------------------------------
# Put every record in its 1-degree cell (cell centers at x.5,
# as in HadISST), keep each cell once per species, add its SST.
occ_cells <- occ %>%
  filter(!is.na(lat), !is.na(lon)) %>%
  mutate(lat = floor(lat) + 0.5, lon = floor(lon) + 0.5) %>%
  distinct(species, lat, lon) %>%
  inner_join(sst_cell, by = c("lat", "lon"))   # drops land cells

niche <- occ_cells %>%
  group_by(species) %>%
  summarise(temp_io_mean_C = round(mean(sst_mean), 2),
            temp_io_p10_C  = round(quantile(sst_mean, 0.10), 2),
            temp_io_p90_C  = round(quantile(sst_mean, 0.90), 2),
            n_cells_io     = n(),
            .groups = "drop")

traits_reg <- traits %>%
  select(group, species, temp_aquamaps_C = temp_mean_C) %>%
  left_join(niche, by = "species") %>%
  mutate(difference_C = round(temp_io_mean_C - temp_aquamaps_C, 2))

write.csv(traits_reg, "data/processed/species_traits_regional.csv", row.names = FALSE)

cat("\n--- CHECK 2: AquaMaps vs Indian Ocean temperature per species ---\n")
print(as.data.frame(traits_reg %>%
        select(group, species, temp_aquamaps_C, temp_io_mean_C,
               difference_C, n_cells_io) %>%
        arrange(temp_aquamaps_C)))
few <- traits_reg %>% filter(is.na(n_cells_io) | n_cells_io < 10)
if (nrow(few) > 0) {
  cat("\nNOTE: fewer than 10 cells (less reliable):",
      paste(few$species, collapse = ", "), "\n")
}

# Figure 4: AquaMaps vs Indian Ocean temperature
p4 <- ggplot(traits_reg, aes(x = temp_aquamaps_C, y = temp_io_mean_C)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(aes(size = n_cells_io), colour = "#1b6ca8", alpha = 0.7) +
  geom_text(data = filter(traits_reg, abs(difference_C) > 1),
            aes(label = species), hjust = 1.12, size = 3, fontface = "italic") +
  scale_x_continuous(expand = expansion(mult = c(0.30, 0.05))) +
  scale_size_continuous(name = "Indian Ocean\n1-degree cells") +
  labs(x = "AquaMaps preferred temperature, whole range (\u00B0C)",
       y = "Mean SST of Indian Ocean records (\u00B0C)",
       title = "Thermal niche: whole range vs northern Indian Ocean",
       subtitle = paste0("Dashed line = equal values.\nIndian Ocean values are bounded by ",
                         "the regional SST range (", round(min(sst_cell$sst_mean), 1), "-",
                         round(max(sst_cell$sst_mean), 1), " \u00B0C).")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave("outputs/figures/fig04_niche_comparison.png", p4, width = 7.5, height = 5.5, dpi = 300, bg = "white")

# ---- 4. MTC with the regional temperatures -------------------
other <- "Other marine fish incl. sardine, tuna"

group_temp <- traits_reg %>%
  group_by(group) %>%
  summarise(T_aquamaps = mean(temp_aquamaps_C),
            T_io       = mean(temp_io_mean_C, na.rm = TRUE),
            .groups = "drop")

cat("\n--- CHECK 3: group temperatures from the two sources ---\n")
print(as.data.frame(group_temp %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
        arrange(T_aquamaps)))

catch_g <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(fiscal_year, year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != other) %>%
  left_join(group_temp, by = "group")

mtc_src <- catch_g %>%
  group_by(fiscal_year, year) %>%
  summarise(MTC_aquamaps = sum(T_aquamaps * catch_t) / sum(catch_t),
            MTC_io       = sum(T_io       * catch_t) / sum(catch_t),
            .groups = "drop") %>%
  arrange(year)

trend_stats <- function(v) {
  s <- sens.slope(v)
  data.frame(sen_per_decade = round(10 * unname(s$estimates), 3),
             ci_low         = round(10 * s$conf.int[1], 3),
             ci_high        = round(10 * s$conf.int[2], 3),
             mk_p           = round(mk.test(v)$p.value, 4))
}

src_trends <- bind_rows(
  data.frame(temperature_source = "AquaMaps (whole range)", trend_stats(mtc_src$MTC_aquamaps)),
  data.frame(temperature_source = "Northern Indian Ocean records", trend_stats(mtc_src$MTC_io))
)
write.csv(src_trends, "outputs/tables/mtc_temperature_source.csv", row.names = FALSE)

cat("\n--- CHECK 4: MTC trend with each temperature source (8 groups) ---\n")
print(src_trends)

# Figure 5: both MTC series, centered on their own mean so the
# trends can be compared on one axis
p5 <- mtc_src %>%
  mutate(`AquaMaps (whole range)`        = MTC_aquamaps - mean(MTC_aquamaps),
         `Northern Indian Ocean records` = MTC_io - mean(MTC_io)) %>%
  select(year, `AquaMaps (whole range)`, `Northern Indian Ocean records`) %>%
  pivot_longer(-year, names_to = "source", values_to = "anomaly") %>%
  ggplot(aes(x = year, y = anomaly, colour = source)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = c("#1b6ca8", "#e07a1f"), name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2024, 4),
                     labels = function(x) paste0(x, "-", substr(x + 1, 3, 4))) +
  labs(x = "Fiscal year", y = "MTC anomaly (\u00B0C, relative to series mean)",
       title = "MTC with two sources of species temperature") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("outputs/figures/fig05_mtc_temperature_source.png", p5, width = 8, height = 5, dpi = 300, bg = "white")
print(p5)

cat("\nDone. Saved species_traits_regional.csv, mtc_temperature_source.csv,",
    "fig04_niche_comparison.png and fig05_mtc_temperature_source.png\n")
