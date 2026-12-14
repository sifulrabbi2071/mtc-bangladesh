# =============================================================
# 15_second_review.R
# MTC paper - Step 15: analyses requested in the second
# pre-submission review.
#
#   1. Uncertainty of the regional thermal niche: bootstrap of the
#      occupied 1-degree cells of every species, giving confidence
#      intervals for the group values, for the range of group values
#      and for the trend of the regional-niche MTC (absolute and
#      standardized by the range).
#   2. Two-step + trend model: steps after 2011-12 and after 2014-15
#      (the two Bai-Perron breaks), fitted by OLS and with AR(1)
#      errors.
#   3. Decomposition (Eq. 2) between the first five years after the
#      2008-09 reclassification (2009-10 to 2013-14) and the last five
#      years (2020-21 to 2024-25).
#
# Input : data/processed/marine_catch_long.csv, group_traits.csv,
#         species_traits_regional.csv
#         data/raw/occurrences_io.csv, hadisst_io_2010_2019.csv
# Output: outputs/tables/rev2_*.csv
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then click "Source". Run scripts 05 and 14 first.
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)
library(nlme)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026, kind = "Mersenne-Twister")
OTHER <- "Other marine fish incl. sardine, tuna"
N_BOOT <- 2000

# ---- 1. Data --------------------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(t = sum(marine_t), .groups = "drop")
c8 <- catch %>% filter(group != OTHER)
years <- sort(unique(c8$year))
g_aq <- read.csv("data/processed/group_traits.csv") %>% select(group, T = temp_mean_C)
reg  <- read.csv("data/processed/species_traits_regional.csv")

mtc_of <- function(d, gt) {
  d %>% inner_join(gt, by = "group") %>% group_by(year) %>%
    summarise(MTC = sum(T * t) / sum(t), .groups = "drop") %>% arrange(year)
}
# catch matrix (years x groups), used for fast MTC calculation
W <- c8 %>% pivot_wider(names_from = group, values_from = t) %>% arrange(year)
W <- as.matrix(W[, -1]); W <- W / rowSums(W)

# ---- 2. Bootstrap of the regional thermal niche ----------------
# Rebuild the occupied cells exactly as in script 05
sst_cell <- read.csv("data/raw/hadisst_io_2010_2019.csv") %>%
  filter(!is.na(sst)) %>% group_by(lat, lon) %>%
  summarise(sst_mean = mean(sst), .groups = "drop")
occ_cells <- read.csv("data/raw/occurrences_io.csv") %>%
  filter(!is.na(lat), !is.na(lon)) %>%
  mutate(lat = floor(lat) + 0.5, lon = floor(lon) + 0.5) %>%
  distinct(species, lat, lon) %>%
  inner_join(sst_cell, by = c("lat", "lon"))
chk <- occ_cells %>% group_by(species) %>% summarise(T = round(mean(sst_mean), 2), n = n()) %>%
  inner_join(reg %>% select(species, temp_io_mean_C, n_cells_io), by = "species")
cat("\n--- CHECK 1: rebuilt niches equal script 05 values:",
    all(abs(chk$T - chk$temp_io_mean_C) < 0.006 & chk$n == chk$n_cells_io), "---\n")

sp_main <- reg %>% filter(group != OTHER) %>% select(group, species)
cells <- split(occ_cells$sst_mean, occ_cells$species)[sp_main$species]
grp_order <- colnames(W)

boot_one <- function(resample = TRUE) {
  sp_T <- sapply(cells, function(x) mean(if (resample) sample(x, replace = TRUE) else x))
  gT <- tapply(sp_T, sp_main$group, mean)[grp_order]
  m <- as.vector(W %*% gT)
  s <- 10 * unname(sens.slope(m)$estimates)
  c(gT, range = diff(range(gT)), sen = s, mk_p = mk.test(m)$p.value,
    pct_range = 100 * s / diff(range(gT)),
    cool_two_lowest = as.numeric(all(sort(gT)[1:2] %in% gT[c("Hilsa", "Bombay duck")]) &&
                                 max(gT[c("Hilsa", "Bombay duck")]) < min(gT[!names(gT) %in% c("Hilsa", "Bombay duck")])))
}
obs <- boot_one(FALSE)
B <- t(replicate(N_BOOT, boot_one(TRUE)))

grp_ci <- data.frame(group = grp_order, T_io = round(obs[grp_order], 3),
  ci_low = round(apply(B[, grp_order], 2, quantile, 0.025), 3),
  ci_high = round(apply(B[, grp_order], 2, quantile, 0.975), 3),
  n_species = as.vector(table(sp_main$group)[grp_order]),
  n_cells = as.vector(tapply(sapply(cells, length), sp_main$group, sum)[grp_order])) %>%
  arrange(T_io)
write.csv(grp_ci, "outputs/tables/rev2_tio_group_ci.csv", row.names = FALSE)

q <- function(x) round(quantile(x, c(0.5, 0.025, 0.975)), 4)
boot_sum <- data.frame(
  quantity = c("Range of group values (C)", "Sen's slope of regional MTC (C per decade)",
               "Standardized slope (% of range per decade)"),
  observed = round(c(obs["range"], obs["sen"], obs["pct_range"]), 4),
  rbind(q(B[, "range"]), q(B[, "sen"]), q(B[, "pct_range"])))
names(boot_sum)[3:5] <- c("median", "q025", "q975")
boot_sum$pct_runs_sig_decline <- c(NA, round(100 * mean(B[, "sen"] < 0 & B[, "mk_p"] < 0.05), 1), NA)
boot_sum$pct_runs_hilsa_bombay_coolest <- c(round(100 * mean(B[, "cool_two_lowest"]), 1), NA, NA)
write.csv(boot_sum, "outputs/tables/rev2_tio_bootstrap_summary.csv", row.names = FALSE)
cat("\n--- CHECK 2: regional niche bootstrap ---\n"); print(grp_ci); print(boot_sum)

# ---- 3. Two-step + trend model --------------------------------
main <- mtc_of(c8, g_aq)
d0 <- data.frame(y = main$MTC, year = main$year, yr = main$year - mean(main$year),
                 s1 = as.numeric(main$year >= 2012), s2 = as.numeric(main$year >= 2015))
fit_row <- function(name, form) {
  o  <- lm(form, data = d0)
  gr <- gls(form, data = d0, correlation = corAR1(form = ~ year), method = "REML")
  gm <- gls(form, data = d0, correlation = corAR1(form = ~ year), method = "ML")
  ci <- intervals(gr, which = "coef")$coef["yr", ]
  data.frame(model = name, ols_trend = 10 * coef(o)["yr"],
             ols_low = 10 * confint(o)["yr", 1], ols_high = 10 * confint(o)["yr", 2],
             ols_AIC = AIC(o), ar1_trend = 10 * ci[2], ar1_low = 10 * ci[1], ar1_high = 10 * ci[3],
             ar1_p = summary(gr)$tTable["yr", "p-value"],
             ar1_phi = unname(coef(gr$modelStruct$corStruct, unconstrained = FALSE)),
             ar1_ML_AIC = AIC(gm))
}
two <- bind_rows(fit_row("One step (after 2011-12) + trend", y ~ yr + s1),
                 fit_row("Two steps (after 2011-12 and 2014-15) + trend", y ~ yr + s1 + s2))
s2c <- summary(lm(y ~ yr + s1 + s2, data = d0))$coefficients
two$step1_C <- c(coef(lm(y ~ yr + s1, data = d0))["s1"], s2c["s1", 1])
two$step2_C <- c(NA, s2c["s2", 1]); two$step2_p <- c(NA, s2c["s2", 4])
rownames(two) <- NULL
two <- two %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(two, "outputs/tables/rev2_two_step.csv", row.names = FALSE)
cat("\n--- CHECK 3: one- and two-step models (trend per decade) ---\n"); print(two)

# ---- 4. Decomposition from 2009-10 -------------------------------
decomp <- function(first, last) {
  # mean of the annual shares in each period, as in script 04
  sh <- c8 %>% group_by(year) %>% mutate(share = t / sum(t)) %>% ungroup() %>%
    mutate(period = case_when(year %in% first ~ "first", year %in% last ~ "last")) %>%
    filter(!is.na(period)) %>% group_by(period, group) %>% summarise(p = mean(share), .groups = "drop") %>%
    inner_join(g_aq, by = "group")
  m <- sh %>% group_by(period) %>% summarise(MTC = sum(p * T))
  ref <- mean(m$MTC)
  sh %>% select(group, period, p, T) %>% pivot_wider(names_from = period, values_from = p) %>%
    mutate(share_first_pct = 100 * first, share_last_pct = 100 * last,
           contribution_C = (T - ref) * (last - first)) %>%
    select(group, T, share_first_pct, share_last_pct, contribution_C) %>%
    arrange(contribution_C) %>%
    bind_rows(data.frame(group = "Total (change in MTC)", contribution_C = diff(m$MTC)))
}
dec09 <- decomp(2009:2013, 2020:2024) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
dec02 <- decomp(2002:2006, 2020:2024) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(dec09, "outputs/tables/rev2_decomposition_2009.csv", row.names = FALSE)
cat("\n--- CHECK 4: decomposition, 2009-10 to 2013-14 vs 2020-21 to 2024-25 ---\n"); print(dec09)
cat("(for comparison, 2002-03 to 2006-07 vs 2020-21 to 2024-25)\n"); print(dec02)

cat("\nDone. Saved rev2_*.csv tables in outputs/tables/\n")
