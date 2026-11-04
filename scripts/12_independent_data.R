# =============================================================
# 12_independent_data.R
# MTC paper - Step 12: do the international databases (FAO and
# Sea Around Us) show the same 2012-13 break, and what MTC would a
# global study calculate from them?
#
# A. FAO FishStat (global capture production), Bangladesh, Eastern
#    Indian Ocean (FAO area 57). Read from the R package 'fishstat'.
#    FAO reports Bangladesh fiscal year July Y-1 to June Y as year Y.
# B. Sea Around Us (SAU) reconstructed catch, Bangladesh EEZ
#    (data version 50.1). SAU uses FAO data as the "reported"
#    baseline and adds estimated unreported catch. SAU reports
#    many taxa at species level, so here we also calculate a
#    species-level MTC, as global MTC studies do.
# C. The same trend and break tests as in the main analysis.
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/group_traits.csv
#         data/raw/sau_eez50_bangladesh.csv   (Sea Around Us, 2000-2019)
# Output: data/processed/sau_species_traits.csv
#         outputs/tables/step_group_dependence.csv
#         outputs/tables/fao_dof_totals.csv
#         outputs/tables/independent_mtc_annual.csv
#         outputs/tables/independent_tests.csv
#         outputs/figures/fig10_independent_data.png
#
# Before the first run, R installs 'fishstat' (about 30 MB).
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages and settings --------------------------------
if (!requireNamespace("fishstat", quietly = TRUE)) install.packages("fishstat")
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)
library(fishstat)
library(rfishbase)
dir.create(path.expand("~/.duckdb"), showWarnings = FALSE)
options(duckdb.home = path.expand("~/.duckdb"))

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

FB_VERSION <- "26.06"
STEP_FY    <- 2012          # first fiscal year after the break (2012-13)
OTHER      <- "Other marine fish incl. sardine, tuna"
fy_label   <- function(y) paste0(y, "-", substr(y + 1, 3, 4))

# ---- 1. National (DoF) data ----------------------------------
dof <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(fy = year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop")
gtemp <- read.csv("data/processed/group_traits.csv") %>% select(group, temp_mean_C)

mtc_from_groups <- function(d) {
  d %>% inner_join(gtemp, by = "group") %>%
    group_by(fy) %>%
    summarise(MTC = sum(temp_mean_C * catch_t) / sum(catch_t), .groups = "drop")
}

# ---- 2. A. FAO FishStat --------------------------------------
# (rfishbase also has functions called country() and species(), so the
# FAO tables are called with the package name: fishstat::...)
fs_country <- fishstat::country; fs_species <- fishstat::species
bgd <- fs_country$country[fs_country$iso3 == "BGD"]
fao <- fishstat::capture %>%
  filter(country == bgd, area == 57, measure == "Q_tlw", year >= 2003) %>%
  left_join(fs_species %>% select(species, species_name, scientific), by = "species") %>%
  mutate(fy = year - 1)            # FAO year 2003 = fiscal year 2002-03

# FAO species items that match a national group
fao_map <- c(HIL = "Hilsa", BUC = "Bombay duck", CRU = "Shrimp/prawn",
             CAX = "Sea catfish", OYD = "Indian salmon", SKX = "Shark, skate and ray")
fao_g <- fao %>%
  mutate(group = ifelse(species %in% names(fao_map), fao_map[species], OTHER)) %>%
  group_by(fy, group) %>% summarise(catch_t = sum(value), .groups = "drop")

totals <- full_join(
  dof %>% group_by(fy) %>% summarise(DoF_t = sum(catch_t)),
  fao %>% group_by(fy) %>% summarise(FAO_t = sum(value)), by = "fy") %>%
  mutate(fiscal_year = fy_label(fy), difference_pct = round(100 * (FAO_t / DoF_t - 1), 1)) %>%
  select(fiscal_year, DoF_t, FAO_t, difference_pct)
write.csv(totals, "outputs/tables/fao_dof_totals.csv", row.names = FALSE)
cat("\n--- CHECK 1: FAO vs national marine totals ---\n")
print(as.data.frame(totals))

cat("\n--- CHECK 2: years in which FAO reports each group separately ---\n")
print(fao_g %>% filter(group != OTHER, catch_t > 0) %>% group_by(group) %>%
        summarise(first = fy_label(min(fy)), last = fy_label(max(fy))))

# The six groups FAO reports separately from 2007-08 onward
six <- unname(fao_map)
FY6 <- 2007:max(fao_g$fy)
mtc_fao6 <- mtc_from_groups(fao_g %>% filter(group %in% six, fy %in% FY6)) %>%
  mutate(series = "FAO, 6 groups")
mtc_dof6 <- mtc_from_groups(dof %>% filter(group %in% six, fy %in% FY6)) %>%
  mutate(series = "National, same 6 groups")
mtc_dof8 <- mtc_from_groups(dof %>% filter(group != OTHER)) %>%
  mutate(series = "National, 8 groups (main)")

# ---- 3. B. Sea Around Us -------------------------------------
sau <- read.csv("data/raw/sau_eez50_bangladesh.csv") %>% mutate(fy = year - 1)

sau_tot <- sau %>% group_by(fy, reporting_status) %>%
  summarise(t = sum(tonnes), .groups = "drop") %>%
  pivot_wider(names_from = reporting_status, values_from = t)
cat("\n--- CHECK 3: SAU 'Reported' layer vs FAO total (should be close) ---\n")
print(as.data.frame(sau_tot %>% left_join(totals %>% mutate(fy = as.integer(substr(fiscal_year, 1, 4))) %>%
                                            select(fy, FAO_t), by = "fy") %>%
                      filter(fy >= 2002) %>% mutate(across(where(is.numeric), round))))

# Species-level taxa (binomial names) and their AquaMaps preferred temperature
sau_sp <- sort(unique(sau$scientific_name[grepl("^[A-Z][a-z]+ [a-z]+$", sau$scientific_name)]))
trait_file <- "data/processed/sau_species_traits.csv"
if (!file.exists(trait_file)) {
  get_t <- function(srv) {
    estimate(sau_sp, server = srv, version = FB_VERSION) %>%
      select(scientific_name = Species, temp_C = TempPrefMean) %>%
      filter(!is.na(temp_C)) %>% mutate(server = srv)
  }
  tr <- bind_rows(get_t("fishbase"), get_t("sealifebase")) %>%
    distinct(scientific_name, .keep_all = TRUE)
  write.csv(tr, trait_file, row.names = FALSE)
}
sau_tr <- read.csv(trait_file)
cat("\n--- CHECK 4: SAU species with a preferred temperature:",
    nrow(sau_tr), "of", length(sau_sp), "---\n")

sau_mtc <- function(d, label) {
  d %>% inner_join(sau_tr, by = "scientific_name") %>%
    group_by(fy) %>%
    summarise(MTC = sum(temp_C * tonnes) / sum(tonnes), covered_t = sum(tonnes), .groups = "drop") %>%
    left_join(d %>% group_by(fy) %>% summarise(all_t = sum(tonnes)), by = "fy") %>%
    mutate(series = label, coverage_pct = round(100 * covered_t / all_t, 1)) %>%
    select(fy, MTC, series, coverage_pct)
}
mtc_sau_rep <- sau_mtc(sau %>% filter(reporting_status == "Reported", fy >= 2002),
                       "SAU reported, species level")
mtc_sau_all <- sau_mtc(sau %>% filter(fy >= 2002), "SAU reported + unreported, species level")
cat("\nShare of the SAU catch covered by species-level taxa with a temperature (%):\n")
print(summary(mtc_sau_all$coverage_pct))

# ---- 4. C. Tests ---------------------------------------------
all_mtc <- bind_rows(mtc_dof8, mtc_dof6, mtc_fao6, mtc_sau_rep, mtc_sau_all) %>%
  mutate(fiscal_year = fy_label(fy))
write.csv(all_mtc %>% mutate(MTC = round(MTC, 6)),
          "outputs/tables/independent_mtc_annual.csv", row.names = FALSE)

test_series <- function(d) {
  d <- arrange(d, fy); m <- d$MTC; step <- as.numeric(d$fy >= STEP_FY)
  sen <- sens.slope(m); pt <- pettitt.test(m)
  data.frame(first = fy_label(min(d$fy)), last = fy_label(max(d$fy)), n_years = nrow(d),
             sen_per_decade = 10 * unname(sen$estimates),
             ci_low = 10 * sen$conf.int[1], ci_high = 10 * sen$conf.int[2],
             mk_p = mk.test(m)$p.value,
             pettitt_after = fy_label(d$fy[pt$estimate[1]]), pettitt_p = pt$p.value,
             delta_aic_trend_minus_step = AIC(lm(m ~ d$fy)) - AIC(lm(m ~ step)),
             step_C = unname(coef(lm(m ~ step))[2]))
}
tests <- all_mtc %>% group_by(series) %>% group_modify(~ test_series(.x)) %>% ungroup() %>%
  mutate(across(where(is.numeric), ~ round(.x, 6)))
write.csv(tests, "outputs/tables/independent_tests.csv", row.names = FALSE)
cat("\n--- CHECK 5: trend and break tests ---\n")
print(as.data.frame(tests))


# ---- 4b. Which groups create the step? ----------------------
# FAO reports only six of the eight national groups (pomfret and
# jew fish are inside "Marine fishes NEI"), so here we repeat the
# step-versus-trend comparison on the NATIONAL data with different
# sets of groups and periods.
grp_sets <- list(
  "8 groups (main)"       = setdiff(unique(dof$group), OTHER),
  "6 groups (as in FAO)"  = six,
  "6 groups + pomfret"    = c(six, "Pomfret"),
  "6 groups + jew fish"   = c(six, "Jew fish"))
dep <- bind_rows(lapply(names(grp_sets), function(nm) {
  bind_rows(lapply(list(2002:2024, FY6), function(yy) {
    d <- mtc_from_groups(dof %>% filter(group %in% grp_sets[[nm]], fy %in% yy))
    cbind(groups = nm, test_series(d))
  }))
})) %>% mutate(across(where(is.numeric), ~ round(.x, 6)))
write.csv(dep, "outputs/tables/step_group_dependence.csv", row.names = FALSE)
cat("\n--- CHECK 6: step vs trend for different sets of national groups ---\n")
print(dep %>% select(groups, first, last, sen_per_decade, mk_p, pettitt_after, pettitt_p,
                     delta_aic_trend_minus_step, step_C) %>% as.data.frame())

# ---- 5. Figure -----------------------------------------------
catfish <- bind_rows(
  dof   %>% filter(group == "Sea catfish") %>% transmute(fy, t = catch_t, source = "National statistics"),
  fao_g %>% filter(group == "Sea catfish", catch_t > 0) %>% transmute(fy, t = catch_t, source = "FAO FishStat"),
  sau   %>% filter(scientific_name == "Ariidae", reporting_status == "Reported", fy >= 2002) %>%
    group_by(fy) %>% summarise(t = sum(tonnes)) %>% mutate(source = "Sea Around Us (reported)"))

pa <- ggplot(all_mtc %>% group_by(series) %>% mutate(anom = MTC - mean(MTC)),
             aes(fy, anom, colour = series)) +
  geom_vline(xintercept = STEP_FY - 0.5, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.7) + geom_point(size = 1.2) +
  scale_colour_manual(values = c("#d1495b", "#e08214", "#1b6ca8", "#66a61e", "grey40"), name = NULL) +
  labs(x = NULL, y = "MTC anomaly (\u00B0C)", title = "a  MTC from national, FAO and Sea Around Us data") +
  theme_classic(base_size = 9) + theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 2))
pb <- ggplot(catfish, aes(fy, t / 1000, colour = source, shape = source)) +
  geom_vline(xintercept = STEP_FY - 0.5, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  scale_colour_manual(values = c("#1b6ca8", "#d1495b", "#66a61e"), name = NULL) +
  scale_shape_manual(values = c(16, 1, 2), name = NULL) +
  labs(x = "Fiscal year (start year)", y = "Sea catfish catch (thousand t)",
       title = "b  Sea catfish catch in the three databases") +
  theme_classic(base_size = 9) + theme(legend.position = "bottom")

png("outputs/figures/fig10_independent_data.png", width = 17, height = 18, units = "cm",
    res = 300, bg = "white", type = "cairo")
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = c(1.15, 1))))
print(pa, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pb, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
cat("\nDone. Saved fao_dof_totals.csv, independent_mtc_annual.csv, independent_tests.csv,",
    "step_group_dependence.csv, sau_species_traits.csv and fig10_independent_data.png\n")
