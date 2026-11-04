# =============================================================
# 03_mtc.R
# MTC paper - Step 4: calculate the Mean Temperature of the Catch
# (MTC) and the Mean Trophic Level (MTL) for every year, test for
# a trend, and draw Figure 2.
#
#   MTC_year = sum(T_group * C_group,year) / sum(C_group,year)
#   T = preferred temperature of the group (mean of its species)
#   C = marine catch of the group in that year (tonnes)
#
# Input : data/processed/marine_catch_long.csv  (from 01_explore_marine.R)
#         data/processed/group_traits.csv       (from 02_species_traits.R)
# Output: data/processed/mtc_annual.csv
#         outputs/tables/mtc_trends.csv
#         outputs/figures/fig02_mtc.png
#
# Before the first run, type this ONCE in the Console
# (skip it if 'trend' is already installed):
#   install.packages("trend")
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read the data ----------------------------------------
catch  <- read.csv("data/processed/marine_catch_long.csv")
traits <- read.csv("data/processed/group_traits.csv")

# Catch per comparable group and year (sardine and tuna are
# already inside 'Other marine fish' in group_comparable)
catch_g <- catch %>%
  group_by(fiscal_year, year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  left_join(traits %>% select(group, temp_mean_C, trophic_level),
            by = "group")

cat("\n--- CHECK 1: every group has a temperature value? ---\n")
no_temp <- catch_g %>% filter(is.na(temp_mean_C)) %>% distinct(group)
if (nrow(no_temp) == 0) {
  cat("OK: all", n_distinct(catch_g$group), "groups matched.\n")
} else {
  print(no_temp)
  cat("WARNING: these group names do not match group_traits.csv.\n")
}

# ---- 2. Three versions of the MTC ----------------------------
# main     : the 8 identified groups ('Other marine fish' excluded)
# no_hilsa : main without Hilsa (7 groups; hilsa is ~50-62% of them)
# all9     : all 9 groups, 'Other marine fish' represented by
#            5 species (sensitivity only)
other <- "Other marine fish incl. sardine, tuna"

calc_mtc <- function(d, version_name) {
  d %>%
    group_by(fiscal_year, year) %>%
    summarise(MTC      = sum(temp_mean_C   * catch_t) / sum(catch_t),
              MTL      = sum(trophic_level * catch_t) / sum(catch_t),
              catch_t  = sum(catch_t),
              .groups  = "drop") %>%
    mutate(version = version_name)
}

mtc <- bind_rows(
  calc_mtc(catch_g %>% filter(group != other),                     "main"),
  calc_mtc(catch_g %>% filter(group != other, group != "Hilsa"),   "no_hilsa"),
  calc_mtc(catch_g,                                                "all9")
) %>%
  mutate(MTC = round(MTC, 6), MTL = round(MTL, 6))   # full precision; round only for display

# Hilsa share of the 8-group catch, to help explain the MTC
hilsa_share <- catch_g %>%
  filter(group != other) %>%
  group_by(year) %>%
  summarise(hilsa_share_pct = round(100 * sum(catch_t[group == "Hilsa"]) / sum(catch_t), 1),
            .groups = "drop")

mtc <- mtc %>% left_join(hilsa_share, by = "year")
write.csv(mtc, "data/processed/mtc_annual.csv", row.names = FALSE)

cat("\n--- CHECK 2: MTC of the main version, every year ---\n")
print(as.data.frame(mtc %>% filter(version == "main") %>%
                      select(fiscal_year, MTC, MTL, hilsa_share_pct, catch_t)))

# ---- 3. Trend test (Mann-Kendall + Sen's slope) --------------
# Sen's slope is per year; x 10 gives the change per decade.
trend_one <- function(x) {
  mk  <- mk.test(x)
  sen <- sens.slope(x)
  c(sen_slope_per_decade = round(10 * unname(sen$estimates), 3),
    ci_low_per_decade    = round(10 * sen$conf.int[1], 3),
    ci_high_per_decade   = round(10 * sen$conf.int[2], 3),
    mk_p_value           = round(mk$p.value, 4))
}

trends <- mtc %>%
  pivot_longer(c(MTC, MTL), names_to = "index", values_to = "value") %>%
  arrange(version, index, year) %>%
  group_by(version, index) %>%
  summarise(n_years = n(),
            first   = min(fiscal_year),
            last    = max(fiscal_year),
            as.data.frame(t(trend_one(value))),
            .groups = "drop")

write.csv(trends, "outputs/tables/mtc_trends.csv", row.names = FALSE)

cat("\n--- CHECK 3: trends (Sen's slope per decade, Mann-Kendall p) ---\n")
print(as.data.frame(trends))

# ---- 4. Figure 2: MTC over time ------------------------------
labels_v <- c(main     = "8 identified groups (main)",
              no_hilsa = "Main without hilsa (7 groups)",
              all9     = "All 9 groups (incl. 'Other marine fish')")

p <- ggplot(mtc, aes(x = year, y = MTC, colour = version)) +
  geom_vline(xintercept = c(2008, 2024), linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = c(main = "#1b6ca8", no_hilsa = "#d1495b", all9 = "grey45"),
                      labels = labels_v, name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2024, 4),
                     labels = function(x) paste0(x, "-", substr(x + 1, 3, 4))) +
  labs(x = "Fiscal year", y = "Mean temperature of the catch (\u00B0C)",
       title = "Mean temperature of the catch, Bangladesh marine fisheries",
       caption = paste("Catch: Bangladesh Fish Production Statistics (doi:10.5281/zenodo.23466909).",
                       "Temperature: FishBase/SeaLifeBase 26.06 (AquaMaps preferred temperature).",
                       sep = "\n")) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave("outputs/figures/fig02_mtc.png", p, width = 8, height = 5, dpi = 300, bg = "white")
print(p)
cat("\nDone. Saved mtc_annual.csv, mtc_trends.csv and fig02_mtc.png\n")
