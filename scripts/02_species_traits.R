# =============================================================
# 02_species_traits.R
# MTC paper - Step 3: get preferred temperature (AquaMaps model)
# and trophic level for every species in the group_species sheet,
# from FishBase (fish) and SeaLifeBase (shrimp).
#
# Input : data/raw/catch_data.xlsx  (sheet: group_species)
# Output: data/processed/species_traits.csv  (one row per species)
#         data/processed/group_traits.csv    (one row per group)
#
# Before the first run, type this ONCE in the Console:
#   install.packages(c("rfishbase", "readxl"))
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(readxl)
library(dplyr)
library(rfishbase)

# rfishbase uses duckdb internally. Without this setting, duckdb
# prints a long (harmless) message about where it keeps its files.
# Telling it the folder (inside your home folder) stops the message.
dir.create(path.expand("~/.duckdb"), showWarnings = FALSE)
options(duckdb.home = path.expand("~/.duckdb"))

# Fix the FishBase release so the results are reproducible
# (write this number in the Methods section of the paper)
FB_VERSION <- "26.06"

# ---- 1. Read the group_species sheet --------------------------
gs <- read_excel("data/raw/catch_data.xlsx", sheet = "group_species") %>%
  filter(!is.na(species)) %>%
  mutate(group   = trimws(group),
         species = trimws(species),
         # shrimp are in SeaLifeBase, everything else in FishBase
         server  = ifelse(group == "Shrimp/prawn", "sealifebase", "fishbase"))

cat("\n--- CHECK 1: number of species in group_species:", nrow(gs), "---\n")
print(as.data.frame(count(gs, group)))

# ---- 2. Get the values from FishBase / SeaLifeBase ------------
fields_needed <- c("Species", "SpecCode", "TempPrefMin", "TempPrefMean",
                   "TempPrefMax", "nCells", "Troph", "seTroph")

get_est <- function(sp, srv) {
  # suppressMessages hides unnecessary download messages
  suppressMessages(suppressWarnings({
    estimate(sp, server = srv, version = FB_VERSION) %>%
      as.data.frame() %>%
      select(all_of(fields_needed))
  }))
}

fish_sp <- gs$species[gs$server == "fishbase"]
inv_sp  <- gs$species[gs$server == "sealifebase"]

est <- bind_rows(get_est(fish_sp, "fishbase"),
                 get_est(inv_sp,  "sealifebase"))

traits <- gs %>%
  select(group, species, server) %>%
  left_join(est, by = c("species" = "Species")) %>%
  rename(temp_min_C    = TempPrefMin,
         temp_mean_C   = TempPrefMean,
         temp_max_C    = TempPrefMax,
         n_cells       = nCells,
         trophic_level = Troph,
         trophic_se    = seTroph) %>%
  mutate(trophic_level = round(trophic_level, 2),
         trophic_se    = round(trophic_se, 2),
         fb_version    = FB_VERSION)

# ---- 3. Check: is any value missing? --------------------------
missing <- traits %>% filter(is.na(temp_mean_C) | is.na(trophic_level))
cat("\n--- CHECK 2: species with missing values ---\n")
if (nrow(missing) == 0) {
  cat("OK: temperature and trophic level found for all", nrow(traits), "species.\n")
} else {
  print(as.data.frame(missing %>% select(group, species, server)))
  cat("WARNING: check the spelling of the names above in the group_species sheet.\n")
}

cat("\n--- CHECK 3: values for each species (sorted by temperature) ---\n")
print(traits %>%
        select(group, species, temp_mean_C, temp_min_C, temp_max_C,
               n_cells, trophic_level) %>%
        arrange(temp_mean_C) %>%
        as.data.frame())

# ---- 4. Group averages (simple mean of the species) -----------
group_traits <- traits %>%
  group_by(group) %>%
  summarise(n_species     = n(),
            temp_mean_C   = mean(temp_mean_C,   na.rm = TRUE),
            temp_min_C    = mean(temp_min_C,    na.rm = TRUE),
            temp_max_C    = mean(temp_max_C,    na.rm = TRUE),
            trophic_level = mean(trophic_level, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(across(where(is.numeric) & !n_species, ~ round(.x, 2))) %>%
  arrange(temp_mean_C)

cat("\n--- CHECK 4: group averages ---\n")
print(as.data.frame(group_traits))

# ---- 5. Save --------------------------------------------------
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
write.csv(traits,       "data/processed/species_traits.csv", row.names = FALSE)
write.csv(group_traits, "data/processed/group_traits.csv",   row.names = FALSE)
cat("\nDone. Saved data/processed/species_traits.csv and group_traits.csv\n")
