# =============================================================
# 14_revision_analyses.R
# MTC paper - Step 14: additional analyses requested in the
# pre-submission review.
#
#   1. Which groups produced the fall in the MTC between 2011-12 and
#      2012-13? (one-year decomposition with Eq. 2)
#   2. Counterfactual: return the gill-net catch that moved from sea
#      catfish to "other marine fish" (yearbook audit) to sea catfish.
#   3. Shape of the change: Bai-Perron break points (number, dates and
#      confidence intervals) and a comparison of step, pulse and
#      trend models.
#   4. Trend tests corrected for autocorrelation: Hamed-Rao modified
#      Mann-Kendall test, trend-free pre-whitening (TFPW) and simple
#      pre-whitening.
#   5. Sensitivity of the trend that remains once the step is allowed
#      for: AR(1), ARMA(1,1) and AR(2) errors, a moving-block
#      bootstrap, and alternative break years.
#   6. Standardized trends: Sen's slope divided by the range of group
#      thermal preferences on each thermal scale.
#   7. FAO comparison restricted to 2009-10 onward (after the 2008-09
#      reclassification).
#   8. Five-year mean catches by group (first and last five years).
#
# Input : data/processed/marine_catch_long.csv, group_traits.csv,
#         species_traits_regional.csv, mtc_annual.csv,
#         indicators_annual.csv
#         outputs/tables/independent_mtc_annual.csv
# Output: outputs/tables/rev_*.csv
#
# Before the first run, type this ONCE in the Console:
#   install.packages(c("strucchange", "modifiedmk"))
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)
library(nlme)
library(strucchange)
library(modifiedmk)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026, kind = "Mersenne-Twister")
OTHER   <- "Other marine fish incl. sardine, tuna"
STEP_FY <- 2012
fy_label <- function(y) paste0(y, "-", substr(y + 1, 3, 4))

# ---- 1. Data --------------------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(t = sum(marine_t), .groups = "drop")
g_aq  <- read.csv("data/processed/group_traits.csv") %>% select(group, T = temp_mean_C)
g_reg <- read.csv("data/processed/species_traits_regional.csv") %>%
  group_by(group) %>% summarise(T = mean(temp_io_mean_C), .groups = "drop")

mtc_of <- function(d, gt) {
  d %>% inner_join(gt, by = "group") %>% group_by(year) %>%
    summarise(MTC = sum(T * t) / sum(t), .groups = "drop")
}
c8   <- catch %>% filter(group != OTHER)
main <- mtc_of(c8, g_aq)
years <- main$year

# ---- 2. One-year decomposition (2011-12 -> 2012-13) ------------
sh <- c8 %>% filter(year %in% c(2011, 2012)) %>%
  group_by(year) %>% mutate(p = t / sum(t)) %>% ungroup() %>%
  inner_join(g_aq, by = "group")
ref <- mean(main$MTC[main$year %in% c(2011, 2012)])
one <- sh %>% select(group, year, t, p, T) %>%
  pivot_wider(names_from = year, values_from = c(t, p)) %>%
  mutate(catch_change_t = t_2012 - t_2011,
         share_change_pp = 100 * (p_2012 - p_2011),
         contribution_C = (T - ref) * (p_2012 - p_2011)) %>%
  arrange(contribution_C)
oth <- catch %>% filter(group == OTHER, year %in% c(2011, 2012))
one <- bind_rows(one, data.frame(group = "Other marine fish (not in MTC)",
  t_2011 = oth$t[oth$year == 2011], t_2012 = oth$t[oth$year == 2012],
  catch_change_t = diff(oth$t[order(oth$year)])))
write.csv(one %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev_one_year_decomposition.csv", row.names = FALSE)
cat("\n--- CHECK 1: one-year decomposition, 2011-12 -> 2012-13 ---\n")
cat("MTC change:", round(diff(main$MTC[main$year %in% c(2011, 2012)]), 3),
    " | sum of contributions:", round(sum(one$contribution_C, na.rm = TRUE), 3), "\n")
print(as.data.frame(one %>% select(group, catch_change_t, share_change_pp, contribution_C) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 3)))))

# ---- 3. Counterfactual: gill-net sea catfish returned -----------
# Yearbook audit (mechanized gill net, sea catfish): 10,512 t (2011-12),
# 895 t (2012-13), 1,350 t (2013-14).
moved <- c(`2012` = 10512 - 895, `2013` = 10512 - 1350)
cf_a <- c8 %>% mutate(t = ifelse(group == "Sea catfish" & as.character(year) %in% names(moved),
                                 t + moved[as.character(year)], t))          # audited years only
cf_b <- c8 %>% mutate(t = ifelse(group == "Sea catfish" & year >= STEP_FY, t + moved["2012"], t))  # all later years
cf <- data.frame(
  scenario = c("Observed", "Returned in audited years (2012-13, 2013-14)", "Returned in all years from 2012-13"),
  MTC_2011_12 = c(main$MTC[main$year == 2011], mtc_of(cf_a, g_aq)$MTC[years == 2011], mtc_of(cf_b, g_aq)$MTC[years == 2011]),
  MTC_2012_13 = c(main$MTC[main$year == 2012], mtc_of(cf_a, g_aq)$MTC[years == 2012], mtc_of(cf_b, g_aq)$MTC[years == 2012]),
  sen_per_decade = c(10 * sens.slope(main$MTC)$estimates, 10 * sens.slope(mtc_of(cf_a, g_aq)$MTC)$estimates,
                     10 * sens.slope(mtc_of(cf_b, g_aq)$MTC)$estimates)) %>%
  mutate(one_year_change = MTC_2012_13 - MTC_2011_12) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(cf, "outputs/tables/rev_counterfactual.csv", row.names = FALSE)
cat("\n--- CHECK 2: counterfactual ---\n"); print(cf)

# ---- 4. Shape of the change -----------------------------------
y  <- main$MTC
yt <- ts(y, start = 2002)
bp <- breakpoints(yt ~ 1, h = 3)                 # mean shifts only
bp_bic <- summary(bp)$RSS["BIC", ]
nb <- as.integer(names(which.min(bp_bic)))
ci <- confint(bp, breaks = nb)$confint
bp_tab <- data.frame(model = "Mean shifts (Bai-Perron, h = 3)", n_breaks_BIC = nb,
  break_after = fy_label(years[ci[, 2]]), ci_low = fy_label(years[ci[, 1]]), ci_high = fy_label(years[ci[, 3]]))
bp2 <- breakpoints(yt ~ time(yt), h = 4)          # shifts in level and trend
nb2 <- as.integer(names(which.min(summary(bp2)$RSS["BIC", ])))
if (nb2 > 0) {
  ci2 <- confint(bp2, breaks = nb2)$confint
  bp_tab <- rbind(bp_tab, data.frame(model = "Level and trend shifts (Bai-Perron, h = 4)", n_breaks_BIC = nb2,
    break_after = fy_label(years[ci2[, 2]]), ci_low = fy_label(years[ci2[, 1]]), ci_high = fy_label(years[ci2[, 3]])))
}
write.csv(bp_tab, "outputs/tables/rev_breakpoints.csv", row.names = FALSE)
cat("\n--- CHECK 3: Bai-Perron break points ---\n"); print(bp_tab)
cat("BIC by number of breaks (mean-shift model):\n"); print(round(bp_bic, 1))

step  <- as.numeric(years >= STEP_FY)
pulse <- as.numeric(years == STEP_FY)
seg2  <- breakfactor(bp, breaks = nb)
mods <- list(`Trend only` = lm(y ~ years), `Step only` = lm(y ~ step),
             `Trend + pulse (2012-13)` = lm(y ~ years + pulse), `Step + trend` = lm(y ~ years + step),
             `Step + trend + pulse` = lm(y ~ years + step + pulse),
             `Bai-Perron mean shifts` = lm(y ~ seg2),
             `Bai-Perron mean shifts + trend` = lm(y ~ seg2 + years))
shape <- data.frame(model = names(mods), AIC = sapply(mods, AIC), BIC = sapply(mods, BIC),
                    adj_r2 = sapply(mods, function(m) summary(m)$adj.r.squared)) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
pc <- summary(mods[["Trend + pulse (2012-13)"]])$coefficients
shape$pulse_C <- c(NA, NA, round(pc["pulse", 1], 3), NA, NA, NA, NA)
shape$pulse_p <- c(NA, NA, round(pc["pulse", 4], 3), NA, NA, NA, NA)
write.csv(shape, "outputs/tables/rev_shape_models.csv", row.names = FALSE)
cat("\n--- CHECK 4: step, pulse and trend models ---\n"); print(shape, row.names = FALSE)

# ---- 5. Autocorrelation-corrected trend tests -------------------
ind <- read.csv("data/processed/indicators_annual.csv")
mtc_all <- read.csv("data/processed/mtc_annual.csv")
six <- mtc_of(c8 %>% filter(!group %in% c("Hilsa", "Bombay duck")), g_aq)
reg <- mtc_of(c8, g_reg)
series <- list(
  "MTC, main (8 groups, AquaMaps)" = main$MTC,
  "MTC without hilsa" = mtc_all$MTC[mtc_all$version == "no_hilsa"],
  "MTC, all 9 groups" = mtc_all$MTC[mtc_all$version == "all9"],
  "MTC without hilsa and Bombay duck" = six$MTC,
  "MTC, regional niche" = reg$MTC,
  "SST, Bangladesh shelf" = ind$SST, "MTL" = ind$MTL, "MML" = ind$MML, "MVC" = ind$MVC,
  "Hilsa share" = ind$hilsa_share_pct, "Industrial share" = ind$industrial_share_pct)
corr_tests <- bind_rows(lapply(names(series), function(nm) {
  x <- series[[nm]]
  h <- mmkh(x); tf <- tfpwmk(x); pw <- pwmk(x)
  data.frame(series = nm, sen_per_decade = 10 * unname(sens.slope(x)$estimates),
             lag1_acf = acf(x, plot = FALSE)$acf[2],
             mk_p = mk.test(x)$p.value, hamed_rao_p = unname(h["new P-value"]),
             tfpw_p = unname(tf["P-value"]), prewhitened_p = unname(pw["P-value"]))
})) %>% mutate(across(where(is.numeric), ~ round(.x, 4)))
write.csv(corr_tests, "outputs/tables/rev_trend_tests_corrected.csv", row.names = FALSE)
cat("\n--- CHECK 5: corrected trend tests ---\n"); print(corr_tests)

# ---- 6. Sensitivity of the remaining trend ----------------------
d0 <- data.frame(y = y, yr = years - mean(years), year = years)
fit_gls <- function(cs, step_year = STEP_FY) {
  dd <- d0; dd$step <- as.numeric(dd$year >= step_year)
  g <- tryCatch(gls(y ~ yr + step, data = dd, correlation = cs, method = "ML"), error = function(e) NULL)
  if (is.null(g)) return(c(NA, NA, NA, NA))
  ci <- tryCatch(intervals(g, which = "coef")$coef["yr", ], error = function(e) c(NA, coef(g)["yr"], NA))
  c(10 * ci[2], 10 * ci[1], 10 * ci[3], AIC(g))
}
rows <- list(
  "OLS (independent errors)" = { m <- lm(y ~ yr + step, data = transform(d0, step = as.numeric(year >= STEP_FY)))
                                 c(10 * coef(m)["yr"], 10 * confint(m)["yr", ], AIC(m)) },
  "GLS, AR(1)"     = fit_gls(corAR1(form = ~ year)),
  "GLS, ARMA(1,1)" = fit_gls(corARMA(form = ~ year, p = 1, q = 1)),
  "GLS, AR(2)"     = fit_gls(corARMA(form = ~ year, p = 2, q = 0)),
  "GLS, AR(1), step after 2010-11" = fit_gls(corAR1(form = ~ year), 2011),
  "GLS, AR(1), step after 2012-13" = fit_gls(corAR1(form = ~ year), 2013))
# moving-block bootstrap of the OLS residuals (block length 3)
m0 <- lm(y ~ yr + step, data = transform(d0, step = as.numeric(year >= STEP_FY)))
res <- residuals(m0); fit <- fitted(m0); n <- length(y)
boot <- replicate(2000, {
  st <- sample.int(n - 2, ceiling(n / 3), replace = TRUE)
  r  <- as.vector(sapply(st, function(s) res[s:(s + 2)]))[1:n]
  yb <- fit + r
  10 * coef(lm(yb ~ d0$yr + as.numeric(d0$year >= STEP_FY)))[2]
})
rows[["Moving-block bootstrap (block 3, 2,000 resamples)"]] <- c(10 * coef(m0)["yr"], quantile(boot, c(0.025, 0.975)), NA)
sens <- data.frame(model = names(rows), do.call(rbind, rows))
names(sens)[2:5] <- c("trend_per_decade", "ci_low", "ci_high", "AIC")
rownames(sens) <- NULL
sens <- sens %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(sens, "outputs/tables/rev_remaining_trend_sensitivity.csv", row.names = FALSE)
cat("\n--- CHECK 6: trend remaining after the step (per decade) ---\n"); print(sens)

# ---- 7. Standardized trends ------------------------------------
stdz <- function(nm, x, gt) {
  rng <- diff(range(gt$T))
  s <- 10 * unname(sens.slope(x)$estimates)
  data.frame(series = nm, sen_per_decade = s, thermal_range_C = rng,
             pct_of_range_per_decade = 100 * s / rng)
}
std_tab <- bind_rows(
  stdz("Main (8 groups, AquaMaps)", main$MTC, g_aq %>% filter(group != OTHER)),
  stdz("8 groups, regional niche", reg$MTC, g_reg %>% filter(group %in% unique(c8$group))),
  stdz("Without hilsa and Bombay duck (AquaMaps)", six$MTC,
       g_aq %>% filter(!group %in% c(OTHER, "Hilsa", "Bombay duck")))) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(std_tab, "outputs/tables/rev_standardized_trends.csv", row.names = FALSE)
cat("\n--- CHECK 7: standardized trends ---\n"); print(std_tab)

# ---- 8. FAO comparison from 2009-10 -----------------------------
ind_m <- read.csv("outputs/tables/independent_mtc_annual.csv")
fao09 <- bind_rows(lapply(c("FAO, 6 groups", "National, same 6 groups"), function(s) {
  d <- ind_m %>% filter(series == s, fy >= 2009) %>% arrange(fy)
  m <- d$MTC; st <- as.numeric(d$fy >= STEP_FY); pt <- pettitt.test(m)
  data.frame(series = s, first = fy_label(min(d$fy)), last = fy_label(max(d$fy)), n = nrow(d),
             sen_per_decade = 10 * unname(sens.slope(m)$estimates), mk_p = mk.test(m)$p.value,
             pettitt_after = fy_label(d$fy[pt$estimate[1]]), pettitt_p = pt$p.value,
             delta_aic_trend_minus_step = AIC(lm(m ~ d$fy)) - AIC(lm(m ~ st)))
})) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(fao09, "outputs/tables/rev_fao_from_2009.csv", row.names = FALSE)
cat("\n--- CHECK 8: FAO comparison from 2009-10 ---\n"); print(fao09)

# ---- 9. Five-year mean catches ---------------------------------
c5 <- catch %>% mutate(period = case_when(year <= 2006 ~ "first_2002_06", year >= 2020 ~ "last_2020_24")) %>%
  filter(!is.na(period)) %>% group_by(group, period) %>% summarise(mean_t = mean(t), .groups = "drop") %>%
  pivot_wider(names_from = period, values_from = mean_t) %>% mutate(across(where(is.numeric), round))
write.csv(c5, "outputs/tables/rev_group_catch_5yr.csv", row.names = FALSE)
cat("\n--- CHECK 9: five-year mean catches (t) ---\n"); print(as.data.frame(c5))

cat("\nDone. Saved rev_*.csv tables in outputs/tables/\n")
