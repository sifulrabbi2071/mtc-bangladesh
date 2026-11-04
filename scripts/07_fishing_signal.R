# =============================================================
# 07_fishing_signal.R
# MTC paper - Step 5d: is the change in catch composition more
# consistent with fishing than with ocean warming?
#
# Fishing tends to remove large, slow-growing, vulnerable species
# first. If fishing drives the composition change, catch-weighted
# body size and vulnerability should fall. We compute, per year
# (8 identified groups, catch-weighted):
#   - MTC   : mean temperature of the catch       (from 03_mtc.R)
#   - MTL   : mean trophic level                   (from 03_mtc.R)
#   - MML   : mean maximum length (FishBase 'Length', cm)
#   - MVC   : mean intrinsic vulnerability to fishing
#             (FishBase 'Vulnerability', 0-100; Cheung et al. 2005)
#   - industrial share: % of marine catch from the trawl fleet
#   - hilsa share: % of the 8-group catch that is hilsa
# Then:
#   A. Trend of each indicator (Mann-Kendall + Sen's slope)
#   B. Change-point year of each indicator (Pettitt test)
#   C. Correlation of MTC with the industrial share and the SST
#
# Input : data/processed/species_traits.csv
#         data/processed/marine_catch_long.csv
#         data/processed/mtc_annual.csv
#         data/processed/sst_bd_annual.csv
#         data/raw/sector_production.csv
# Output: data/processed/species_life_history.csv
#         data/processed/indicators_annual.csv
#         outputs/tables/indicator_trends.csv
#         outputs/tables/mtc_drivers_correlation.csv
#         outputs/figures/fig07_indicators.png
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)
library(rfishbase)

dir.create(path.expand("~/.duckdb"), showWarnings = FALSE)
options(duckdb.home = path.expand("~/.duckdb"))
FB_VERSION <- "26.06"
other <- "Other marine fish incl. sardine, tuna"

# ---- 1. Body size and vulnerability from FishBase -------------
traits <- read.csv("data/processed/species_traits.csv")

get_sp <- function(sp, srv) {
  suppressMessages(suppressWarnings({
    species(sp, server = srv, version = FB_VERSION,
            fields = c("Species", "Length", "Vulnerability", "PriceCateg")) %>%
      as.data.frame()
  }))
}

life <- bind_rows(get_sp(traits$species[traits$server == "fishbase"],    "fishbase"),
                  get_sp(traits$species[traits$server == "sealifebase"], "sealifebase"))

life_hist <- traits %>%
  select(group, species) %>%
  left_join(life, by = c("species" = "Species")) %>%
  rename(max_length_cm = Length, vulnerability = Vulnerability,
         price_category = PriceCateg)

write.csv(life_hist, "data/processed/species_life_history.csv", row.names = FALSE)

cat("\n--- CHECK 1: body size and vulnerability per species ---\n")
print(as.data.frame(life_hist %>% arrange(group)))

group_life <- life_hist %>%
  group_by(group) %>%
  summarise(max_length_cm = mean(max_length_cm, na.rm = TRUE),
            vulnerability = mean(vulnerability,  na.rm = TRUE),
            .groups = "drop")

# ---- 2. Annual indicators ------------------------------------
catch_g <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(fiscal_year, year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != other) %>%
  left_join(group_life, by = "group")

size_vuln <- catch_g %>%
  group_by(year) %>%
  summarise(MML = sum(max_length_cm * catch_t) / sum(catch_t),
            MVC = sum(vulnerability * catch_t) / sum(catch_t),
            .groups = "drop")

mtc_main <- read.csv("data/processed/mtc_annual.csv") %>%
  filter(version == "main") %>%
  select(fiscal_year, year, MTC, MTL, hilsa_share_pct)

industrial <- read.csv("data/raw/sector_production.csv") %>%
  filter(system == "marine") %>%
  mutate(year = as.integer(substr(fiscal_year, 1, 4))) %>%
  group_by(year) %>%
  summarise(industrial_share_pct =
              100 * sum(production_t[sector == "Marine industrial (trawl)"]) / sum(production_t),
            .groups = "drop")

sst <- read.csv("data/processed/sst_bd_annual.csv") %>% select(year, SST = sst_C)

ind <- mtc_main %>%
  left_join(size_vuln,  by = "year") %>%
  left_join(industrial, by = "year") %>%
  left_join(sst,        by = "year") %>%
  arrange(year)

write.csv(ind, "data/processed/indicators_annual.csv", row.names = FALSE)

# ---- A + B. Trends and change points -------------------------
labels_ind <- c(MTC = "Mean temperature of the catch (\u00B0C)",
                MTL = "Mean trophic level",
                MML = "Mean maximum length (cm)",
                MVC = "Mean vulnerability to fishing (0-100)",
                hilsa_share_pct = "Hilsa share of catch (%)",
                industrial_share_pct = "Industrial (trawl) share (%)",
                SST = "SST, Bangladesh shelf (\u00B0C)")

ind_long <- ind %>%
  select(fiscal_year, year, all_of(names(labels_ind))) %>%
  pivot_longer(all_of(names(labels_ind)), names_to = "indicator", values_to = "value")

trend_cp <- function(v, fy) {
  s  <- sens.slope(v)
  pt <- pettitt.test(v)
  k  <- unname(pt$estimate)[1]         # last year BEFORE the change (first if tied)
  data.frame(sen_per_decade   = signif(10 * unname(s$estimates), 3),
             mk_p             = round(mk.test(v)$p.value, 4),
             change_after     = fy[k],
             pettitt_p        = round(pt$p.value, 4))
}

ind_trends <- ind_long %>%
  group_by(indicator) %>%
  arrange(year, .by_group = TRUE) %>%
  summarise(trend_cp(value, fiscal_year), .groups = "drop") %>%
  mutate(indicator = factor(indicator, levels = names(labels_ind))) %>%
  arrange(indicator)

write.csv(ind_trends, "outputs/tables/indicator_trends.csv", row.names = FALSE)

cat("\n--- CHECK 2: trend and change point of each indicator ---\n")
cat("(change_after = last fiscal year before the shift; Pettitt test)\n")
print(as.data.frame(ind_trends))

# ---- C. What does the MTC move with? -------------------------
cor_one <- function(x, y) {
  ct <- cor.test(x, y)
  data.frame(r = round(unname(ct$estimate), 3), p = round(ct$p.value, 4))
}

drivers <- bind_rows(
  data.frame(driver = "Industrial share", series = "raw values",
             cor_one(ind$MTC, ind$industrial_share_pct)),
  data.frame(driver = "Industrial share", series = "year-to-year differences",
             cor_one(diff(ind$MTC), diff(ind$industrial_share_pct))),
  data.frame(driver = "Hilsa share", series = "raw values",
             cor_one(ind$MTC, ind$hilsa_share_pct)),
  data.frame(driver = "Hilsa share", series = "year-to-year differences",
             cor_one(diff(ind$MTC), diff(ind$hilsa_share_pct))),
  data.frame(driver = "SST", series = "raw values",
             cor_one(ind$MTC, ind$SST)),
  data.frame(driver = "SST", series = "year-to-year differences",
             cor_one(diff(ind$MTC), diff(ind$SST)))
)
write.csv(drivers, "outputs/tables/mtc_drivers_correlation.csv", row.names = FALSE)

cat("\n--- CHECK 3: correlation of MTC with possible drivers ---\n")
print(drivers)

# ---- 4. Figure 7: all indicators ----------------------------
cp_lines <- ind_trends %>%
  filter(pettitt_p < 0.05) %>%
  mutate(x = as.integer(substr(change_after, 1, 4)) + 0.5)

p <- ggplot(ind_long %>% mutate(indicator = factor(indicator, levels = names(labels_ind))),
            aes(x = year, y = value)) +
  geom_vline(data = cp_lines, aes(xintercept = x),
             linetype = "dashed", colour = "#d1495b") +
  geom_line(colour = "#1b6ca8", linewidth = 0.7) +
  geom_point(colour = "#1b6ca8", size = 1.1) +
  facet_wrap(~ indicator, scales = "free_y", ncol = 2,
             labeller = labeller(indicator = labels_ind)) +
  scale_x_continuous(breaks = seq(2002, 2024, 6),
                     labels = function(x) paste0(x, "-", substr(x + 1, 3, 4))) +
  labs(x = "Fiscal year", y = NULL,
       title = "Catch indicators, Bangladesh marine fisheries",
       subtitle = "Red dashed line: significant change point (Pettitt test, p < 0.05)") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"))

ggsave("outputs/figures/fig07_indicators.png", p, width = 8.5, height = 9, dpi = 300, bg = "white")
print(p)

cat("\nDone. Saved species_life_history.csv, indicators_annual.csv,",
    "indicator_trends.csv, mtc_drivers_correlation.csv and fig07_indicators.png\n")
