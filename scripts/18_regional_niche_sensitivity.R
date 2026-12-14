# =============================================================
# 18_regional_niche_sensitivity.R
# MTC paper - Step 18 (journal revision, Reviewer 1, comment 3):
# how sensitive are the regional thermal niches, and the regional
# MTC, to the spatial domain and to the season of the SST?
#
# The regional niche of a species is the mean SST of the 1-degree
# cells in which it has been recorded (script 05). Here it is
# recalculated
#   (a) for three spatial domains:
#       - northern Indian Ocean, 30-100 E, 15 S-30 N (main analysis);
#       - Bay of Bengal, 77-100 E, 5-23 N;
#       - northern Bay of Bengal, 80-95 E, 15-23 N;
#   (b) for the main domain with seasonal instead of annual SST:
#       winter (December-February), pre-monsoon (March-May),
#       southwest monsoon (June-September) and post-monsoon
#       (October-November).
# For every variant: the group values, their range, the trend in the
# regional MTC (Sen's slope, Mann-Kendall test), the standardized
# trend (% of the range per decade) and a bootstrap of the occupied
# cells (1,000 resamples) giving 95% intervals for the group values
# and the share of resamples with a significant decline.
#
# Input : data/raw/occurrences_io.csv, data/raw/hadisst_io_2010_2019.csv
#         data/processed/species_traits_regional.csv
#         data/processed/marine_catch_long.csv
# Output: outputs/tables/rev3_niche_domains_species.csv
#         outputs/tables/rev3_niche_domains_groups.csv
#         outputs/tables/rev3_niche_domains_summary.csv
#
# How to run: open the project in RStudio, open this file, then
# click "Source". Run script 05 first.
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026, kind = "Mersenne-Twister")
N_BOOT <- 1000
OTHER  <- "Other marine fish incl. sardine, tuna"

DOMAINS <- list(
  `Northern Indian Ocean (30-100 E, 15 S-30 N)` = c(30, 100, -15, 30),
  `Bay of Bengal (77-100 E, 5-23 N)`            = c(77, 100, 5, 23),
  `Northern Bay of Bengal (80-95 E, 15-23 N)`   = c(80, 95, 15, 23))
SEASONS <- list(`Annual` = 1:12, `Winter (Dec-Feb)` = c(12, 1, 2),
                `Pre-monsoon (Mar-May)` = 3:5, `Southwest monsoon (Jun-Sep)` = 6:9,
                `Post-monsoon (Oct-Nov)` = 10:11)

# ---- 1. Data --------------------------------------------------
sst_raw <- read.csv("data/raw/hadisst_io_2010_2019.csv") %>%
  filter(!is.na(sst)) %>% mutate(month = as.integer(substr(time, 6, 7)))
occ <- read.csv("data/raw/occurrences_io.csv") %>%
  filter(!is.na(lat), !is.na(lon)) %>%
  mutate(lat = floor(lat) + 0.5, lon = floor(lon) + 0.5) %>%
  distinct(species, lat, lon)
reg <- read.csv("data/processed/species_traits_regional.csv")
sp_main <- reg %>% filter(group != OTHER) %>% select(group, species)

catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(t = sum(marine_t), .groups = "drop") %>% filter(group != OTHER)
W <- catch %>% pivot_wider(names_from = group, values_from = t) %>% arrange(year)
W <- as.matrix(W[, -1]); W <- W / rowSums(W)
grp_order <- colnames(W)

sst_cells <- function(months) {
  sst_raw %>% filter(month %in% months) %>% group_by(lat, lon) %>%
    summarise(sst_mean = mean(sst), .groups = "drop")
}

# ---- 2. One variant -------------------------------------------
variant <- function(domain_name, season_name) {
  b  <- DOMAINS[[domain_name]]
  sc <- sst_cells(SEASONS[[season_name]])
  oc <- occ %>% filter(lon >= b[1], lon <= b[2], lat >= b[3], lat <= b[4]) %>%
    inner_join(sc, by = c("lat", "lon"))
  cells <- split(oc$sst_mean, oc$species)[sp_main$species]
  n_cells <- sapply(cells, length)

  stats <- function(resample) {
    sp_T <- sapply(cells, function(x) mean(if (resample) sample(x, replace = TRUE) else x))
    gT <- tapply(sp_T, sp_main$group, mean)[grp_order]
    m  <- as.vector(W %*% gT)
    s  <- 10 * unname(sens.slope(m)$estimates)
    list(sp_T = sp_T, gT = gT, range = diff(range(gT)), sen = s, p = mk.test(m)$p.value)
  }
  o <- stats(FALSE)
  B <- replicate(N_BOOT, unlist(stats(TRUE)[c("gT", "range", "sen", "p")]))
  gB <- B[paste0("gT.", grp_order), , drop = FALSE]

  sp_tab <- data.frame(domain = domain_name, season = season_name, sp_main,
                       T = unname(o$sp_T), n_cells = unname(n_cells))
  g_tab <- data.frame(domain = domain_name, season = season_name, group = grp_order,
                      T = unname(o$gT),
                      ci_low = apply(gB, 1, quantile, 0.025),
                      ci_high = apply(gB, 1, quantile, 0.975),
                      min_cells_per_species = as.vector(tapply(n_cells, sp_main$group, min)[grp_order]))
  hb <- c("Hilsa", "Bombay duck")
  coolest <- mean(apply(gB, 2, function(v) max(v[match(hb, grp_order)]) < min(v[-match(hb, grp_order)])))
  s_tab <- data.frame(domain = domain_name, season = season_name,
                      min_cells_per_species = min(n_cells),
                      group_range_C = o$range,
                      range_q025 = quantile(B["range", ], 0.025), range_q975 = quantile(B["range", ], 0.975),
                      sen_per_decade = o$sen, mk_p = o$p,
                      pct_of_range_per_decade = 100 * o$sen / o$range,
                      pct_resamples_sig_decline = 100 * mean(B["sen", ] < 0 & B["p", ] < 0.05),
                      pct_resamples_hilsa_bombay_coolest = 100 * coolest,
                      hilsa_bombay_coolest_observed = max(o$gT[hb]) < min(o$gT[!names(o$gT) %in% hb]))
  list(sp = sp_tab, g = g_tab, s = s_tab)
}

runs <- c(lapply(names(DOMAINS), function(d) variant(d, "Annual")),
          lapply(names(SEASONS)[-1], function(s) variant(names(DOMAINS)[1], s)))
sp_all <- bind_rows(lapply(runs, `[[`, "sp"))
g_all  <- bind_rows(lapply(runs, `[[`, "g"))
s_all  <- bind_rows(lapply(runs, `[[`, "s"))

rnd <- function(d) d %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(rnd(sp_all), "outputs/tables/rev3_niche_domains_species.csv", row.names = FALSE)
write.csv(rnd(g_all),  "outputs/tables/rev3_niche_domains_groups.csv",  row.names = FALSE)
write.csv(rnd(s_all),  "outputs/tables/rev3_niche_domains_summary.csv", row.names = FALSE)

# The main-domain annual variant must reproduce script 05/15 values
chk <- sp_all %>% filter(domain == names(DOMAINS)[1], season == "Annual") %>%
  inner_join(reg %>% select(species, temp_io_mean_C), by = "species")
cat("\n--- CHECK 1: main domain reproduces script 05:",
    all(abs(round(chk$T, 2) - chk$temp_io_mean_C) < 0.006), "---\n")
cat("\n--- CHECK 2: summary by domain and season ---\n")
print(as.data.frame(rnd(s_all)), row.names = FALSE)
cat("\n--- CHECK 3: group values by variant ---\n")
print(as.data.frame(rnd(g_all %>% select(domain, season, group, T, ci_low, ci_high))), row.names = FALSE)
