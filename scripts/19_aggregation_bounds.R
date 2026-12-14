# =============================================================
# 19_aggregation_bounds.R
# MTC paper - Step 19 (journal revision, Reviewer 1, comment 4):
# how much could unidentified catch and changes in species
# composition WITHIN the reported groups alter the results?
#
#   1. "Other marine fish": its thermal preference is unknown. The
#      nine-group MTC is recalculated with fixed values from 15 to
#      29 degrees C (the coolest and warmest of the 27 representative
#      species are 15.2 and 28.6 degrees C), and with values that
#      drift linearly over the 23 years (by -2, -1, +1 and +2
#      degrees C around the five-species mean, and from the coolest
#      to the warmest representative species and back).
#   2. Composition within groups: the thermal preference of each
#      multi-species group is allowed to drift over time because
#      its unreported species composition changes:
#        - every group drifts from its coolest to its warmest
#          representative species (maximum warming within groups);
#        - every group drifts from its warmest to its coolest
#          species (maximum cooling within groups);
#        - Monte Carlo: in each run, every group has random species
#          weights (flat Dirichlet) in the first year and different
#          random weights in the last year, with linear change in
#          between (2,000 runs).
#      Hilsa and Bombay duck are single species and stay fixed.
# For each variant: Sen's slope and Mann-Kendall p of the MTC, and
# the trend remaining after the two breaks (steps after 2011-12 and
# 2014-15, AR(1) errors, REML), as in the main analysis.
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/species_traits.csv
# Output: outputs/tables/rev3_other_fish_bounds.csv
#         outputs/tables/rev3_within_group_drift.csv
#
# How to run: open the project in RStudio, open this file, then
# click "Source".
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)
library(nlme)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026, kind = "Mersenne-Twister")
N_MC  <- 2000
OTHER <- "Other marine fish incl. sardine, tuna"

# ---- 1. Data --------------------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(t = sum(marine_t), .groups = "drop")
W9 <- catch %>% pivot_wider(names_from = group, values_from = t) %>% arrange(year)
years <- W9$year
W9 <- as.matrix(W9[, -1])
g8 <- setdiff(colnames(W9), OTHER)
W8 <- W9[, g8]; W8 <- W8 / rowSums(W8)
W9 <- W9 / rowSums(W9)
n  <- length(years); yr <- years - mean(years)
frac <- (years - years[1]) / (years[n] - years[1])     # 0 in the first year, 1 in the last

sp <- read.csv("data/processed/species_traits.csv") %>% select(group, species, T = temp_mean_C)
T8 <- sp %>% filter(group %in% g8) %>% group_by(group) %>% summarise(T = mean(T)) %>%
  arrange(match(group, g8)) %>% pull(T)
T_other <- mean(sp$T[sp$group == OTHER])

# ---- 2. Trend statistics for one MTC series --------------------
trend_row <- function(m) {
  s <- sens.slope(m)
  d <- data.frame(m = m, year = years, yr = yr,
                  s1 = as.numeric(years >= 2012), s2 = as.numeric(years >= 2015))
  g <- tryCatch(gls(m ~ yr + s1 + s2, data = d, correlation = corAR1(form = ~ year), method = "REML"),
                error = function(e) NULL)
  tt <- if (is.null(g)) c(NA, NA) else summary(g)$tTable["yr", c("Value", "p-value")]
  data.frame(sen_per_decade = 10 * unname(s$estimates), mk_p = mk.test(m)$p.value,
             remaining_trend = 10 * unname(tt[1]), remaining_p = unname(tt[2]))
}

# ---- 3. "Other marine fish" bounds ----------------------------
mtc9 <- function(t_other_by_year) {
  sapply(seq_len(n), function(i) sum(W9[i, ] * c(setNames(T8, g8), setNames(t_other_by_year[i], OTHER))[colnames(W9)]))
}
fixed <- bind_rows(lapply(c(15:29, T_other), function(v)
  data.frame(variant = sprintf("Fixed %.2f C", v), trend_row(mtc9(rep(v, n))))))
cool_sp <- min(sp$T); warm_sp <- max(sp$T)
drift <- bind_rows(
  lapply(c(-2, -1, 1, 2), function(dlt)
    data.frame(variant = sprintf("Drift %+d C over the period (from %.2f)", dlt, T_other - dlt / 2),
               trend_row(mtc9(T_other - dlt / 2 + dlt * frac)))),
  data.frame(variant = sprintf("Drift from %.1f to %.1f C", cool_sp, warm_sp), trend_row(mtc9(cool_sp + (warm_sp - cool_sp) * frac))),
  data.frame(variant = sprintf("Drift from %.1f to %.1f C", warm_sp, cool_sp), trend_row(mtc9(warm_sp - (warm_sp - cool_sp) * frac))))
oth <- bind_rows(fixed, drift) %>%
  mutate(nine_group_sen_negative_and_significant = sen_per_decade < 0 & mk_p < 0.05)
write.csv(oth %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_other_fish_bounds.csv", row.names = FALSE)
cat("\n--- CHECK 1: nine-group MTC with different values for 'other marine fish' ---\n")
print(as.data.frame(oth %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- 4. Drift of composition within groups --------------------
mtc8_t <- function(Tmat) rowSums(W8 * Tmat)            # Tmat: years x groups
sp_by_g <- lapply(g8, function(g) sp$T[sp$group == g]); names(sp_by_g) <- g8
lo <- sapply(sp_by_g, min); hi <- sapply(sp_by_g, max)
mk_mat <- function(start, end) t(sapply(frac, function(f) start + (end - start) * f))

det <- bind_rows(
  data.frame(variant = "Fixed group values (main analysis)", trend_row(mtc8_t(mk_mat(T8, T8)))),
  data.frame(variant = "All groups drift from coolest to warmest species", trend_row(mtc8_t(mk_mat(lo, hi)))),
  data.frame(variant = "All groups drift from warmest to coolest species", trend_row(mtc8_t(mk_mat(hi, lo)))))

rdir <- function(k) { x <- rexp(k); x / sum(x) }
mc <- bind_rows(replicate(N_MC, {
  a <- sapply(sp_by_g, function(v) sum(rdir(length(v)) * v))
  b <- sapply(sp_by_g, function(v) sum(rdir(length(v)) * v))
  trend_row(mtc8_t(mk_mat(a, b)))
}, simplify = FALSE))
q <- function(x) quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE)
mc_sum <- data.frame(
  variant = c("Monte Carlo: random weights in first and last year (2.5%)",
              "Monte Carlo: random weights in first and last year (median)",
              "Monte Carlo: random weights in first and last year (97.5%)"),
  sen_per_decade = q(mc$sen_per_decade), mk_p = NA,
  remaining_trend = q(mc$remaining_trend), remaining_p = NA)
mc_pct <- data.frame(
  variant = "Monte Carlo: % of runs",
  pct_sig_decline = 100 * mean(mc$sen_per_decade < 0 & mc$mk_p < 0.05),
  pct_remaining_sig_positive = 100 * mean(mc$remaining_trend > 0 & mc$remaining_p < 0.05, na.rm = TRUE),
  pct_remaining_sig_negative = 100 * mean(mc$remaining_trend < 0 & mc$remaining_p < 0.05, na.rm = TRUE))
within <- bind_rows(det, mc_sum, mc_pct)
write.csv(within %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_within_group_drift.csv", row.names = FALSE)
cat("\n--- CHECK 2: eight-group MTC with drifting composition within groups ---\n")
print(as.data.frame(within %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\nCheck: main analysis Sen slope should be -0.276:", round(det$sen_per_decade[1], 3), "\n")
