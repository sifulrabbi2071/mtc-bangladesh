# =============================================================
# 01_explore_marine.R
# MTC paper - Step 1: read the marine catch data, check it,
# and draw the first figure (marine catch composition).
#
# Input : data/raw/species_national.csv
#         data/raw/sector_production.csv
# Output: data/processed/marine_catch_long.csv
#         outputs/figures/fig01_marine_composition.png
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)

# Make sure the output folders exist (no error if they already do)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read the data ----------------------------------------
species <- read.csv("data/raw/species_national.csv")
sector  <- read.csv("data/raw/sector_production.csv")

# ---- 2. Keep only the marine part of every species group ------
# Hilsa and shrimp/prawn are "inland and marine"; marine_t holds
# only their marine share, so farmed shrimp is excluded here.
marine <- species %>%
  filter(marine_t > 0) %>%
  mutate(year = as.integer(substr(fiscal_year, 1, 4))) %>%   # 2002-03 -> 2002
  select(fiscal_year, year, group, group_comparable, marine_t, flags)

# ---- 3. Check: do the groups add up to the marine total? -------
marine_total <- sector %>%
  filter(system == "marine") %>%
  group_by(fiscal_year) %>%
  summarise(marine_total_t = sum(production_t), .groups = "drop")

check <- marine %>%
  group_by(fiscal_year) %>%
  summarise(sum_of_groups_t = sum(marine_t), .groups = "drop") %>%
  left_join(marine_total, by = "fiscal_year") %>%
  mutate(difference_t = sum_of_groups_t - marine_total_t)

cat("\n--- CHECK 1: sum of groups vs printed marine total ---\n")
print(as.data.frame(check))
if (all(check$difference_t == 0)) {
  cat("\nOK: every year adds up exactly.\n")
} else {
  cat("\nWARNING: some years do not add up - send this output to your supervisor.\n")
}

# ---- 4. Comparable groups (same definition in every year) -----
# Sardine (from 2011-12) and tuna (from 2020-21) were inside
# 'Other marine fish' before; group_comparable puts them back.
marine_comp <- marine %>%
  group_by(fiscal_year, year, group_comparable) %>%
  summarise(marine_t = sum(marine_t), .groups = "drop") %>%
  group_by(fiscal_year) %>%
  mutate(share_pct = 100 * marine_t / sum(marine_t)) %>%
  ungroup()

write.csv(marine, "data/processed/marine_catch_long.csv", row.names = FALSE)

cat("\n--- CHECK 2: share of each comparable group, first and last year ---\n")
print(as.data.frame(
  marine_comp %>%
    filter(year %in% c(min(year), max(year))) %>%
    select(fiscal_year, group_comparable, marine_t, share_pct) %>%
    mutate(share_pct = round(share_pct, 1)) %>%
    arrange(group_comparable, fiscal_year)
))

# ---- 5. Figure 1: marine catch composition over time ----------
p <- ggplot(marine_comp, aes(x = year, y = marine_t / 1000, fill = group_comparable)) +
  geom_area(colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = c(2008, 2024), linetype = "dashed", colour = "grey40") +
  annotate("text", x = c(2008, 2024), y = 740, label = c("2008-09\nreclassification", "2024-25\nnew data source"),
           size = 3, colour = "grey30", hjust = c(1.05, 1.05), vjust = 1) +
  scale_x_continuous(breaks = seq(2002, 2024, 4),
                     labels = function(x) paste0(x, "-", substr(x + 1, 3, 4))) +
  labs(x = "Fiscal year", y = "Marine catch (thousand tonnes)", fill = "Species group",
       title = "Marine catch of Bangladesh by species group, 2002-03 to 2024-25",
       caption = "Source: Bangladesh Fish Production Statistics (Zenodo, doi:10.5281/zenodo.23466909)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right", panel.grid.minor = element_blank())

ggsave("outputs/figures/fig01_marine_composition.png", p, width = 9, height = 5, dpi = 300, bg = "white")
print(p)
cat("\nDone. Figure saved to outputs/figures/fig01_marine_composition.png\n")
