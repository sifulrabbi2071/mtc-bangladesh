# =============================================================
# 11_power_simulation.R
# MTC paper - Step 11: if warming WERE changing the composition of
# the catch, would our MTC analysis detect it? (power analysis)
#
# Idea
#   1. Build many artificial 23-year catch series that look like the
#      real one: the mean composition of the 8 groups plus realistic
#      year-to-year noise (residuals of the real shares, resampled in
#      blocks of 3 years so that autocorrelation is kept).
#   2. Add a known "warming signal": each year the shares are tilted
#      toward the warmer groups, so that the true MTC rises at a set
#      rate (0 to 0.19 degrees C per decade). 0.109 = the SST trend of
#      the Bangladesh shelf; 0.19 = the global MTC trend in Cheung et
#      al. (2013).
#   3. Recalculate the MTC from the artificial catch and test it
#      (p < 0.05 and a positive slope = "detected") in two ways:
#      (a) Mann-Kendall, ignoring any break, and
#      (b) a step + trend regression that allows for the 2012-13 break.
#   4. Repeat for two "true" thermal scales (AquaMaps or regional
#      niche) and with or without the observed 2012-13 break in the
#      statistics.
#
# Power = % of artificial series in which the signal is detected.
# With the regional niche, the group temperatures span only about
# 0.3 degrees C, so a large MTC rise may be impossible: such runs
# are flagged as "not reachable".
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/species_traits.csv
#         data/processed/species_traits_regional.csv
# Output: outputs/tables/power_simulation.csv
#         outputs/tables/step_trend_ar1.csv
#         outputs/figures/fig09_power.png
#
# Run time: about 2-5 minutes.
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)
library(nlme)     # comes with R; used for the AR(1) model in section 5

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

set.seed(2026, kind = "Mersenne-Twister")
N_SIM     <- 500        # artificial series per scenario
BLOCK     <- 3          # block length (years) for resampling noise
STEP_YEAR <- 2012
OTHER     <- "Other marine fish incl. sardine, tuna"
SST_TREND <- 0.109      # degrees C per decade (Table 3)
TARGETS   <- c(0, 0.25 * SST_TREND, 0.5 * SST_TREND, SST_TREND, 0.19)
TARGET_LABELS <- c("0", "25% of SST trend", "50% of SST trend",
                   "100% of SST trend", "Global MTC trend (0.19)")

# ---- 1. Read data --------------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != OTHER)
groups <- sort(unique(catch$group))
years  <- sort(unique(catch$year))
C <- catch %>% pivot_wider(names_from = group, values_from = catch_t) %>% arrange(year)
P <- as.matrix(C[, groups]); P <- P / rowSums(P)
n_y <- length(years)

group_t <- function(file, col) {
  read.csv(file) %>% filter(group %in% groups) %>%
    group_by(group) %>% summarise(t = mean(.data[[col]]), .groups = "drop") %>%
    arrange(match(group, groups)) %>% pull(t)
}
T_SRC <- list(
  AquaMaps = group_t("data/processed/species_traits.csv", "temp_mean_C"),
  Regional = group_t("data/processed/species_traits_regional.csv", "temp_io_mean_C"))
cat("\n--- CHECK 1: group temperatures ---\n")
print(data.frame(group = groups, AquaMaps = T_SRC$AquaMaps,
                 Regional = round(T_SRC$Regional, 2)))

# ---- 2. Noise model from the real shares ---------------------
# log share = mean + linear trend + 2012-13 step + residual.
# The residuals give realistic noise; the step coefficients give
# the observed break in the statistics.
L    <- log(P)
step <- as.numeric(years >= STEP_YEAR)
yr   <- years - mean(years)
fits <- lapply(seq_along(groups), function(g) lm(L[, g] ~ yr + step))
RES  <- sapply(fits, residuals)                   # years x groups
STEP_COEF <- sapply(fits, function(f) coef(f)["step"])
MU   <- colMeans(L)

block_rows <- function() {
  starts <- sample.int(n_y - BLOCK + 1, ceiling(n_y / BLOCK), replace = TRUE)
  as.vector(sapply(starts, function(s) s:(s + BLOCK - 1)))[1:n_y]
}
softmax_rows <- function(M) { E <- exp(M - apply(M, 1, max)); E / rowSums(E) }

simulate_base <- function(with_break) {
  M <- matrix(MU, n_y, length(groups), byrow = TRUE) + RES[block_rows(), ]
  if (with_break) M <- M + outer(step - mean(step), STEP_COEF)
  softmax_rows(M)
}

# Tilt the shares of one year toward warmer groups so that the
# MTC (on scale tt) rises by 'delta'.
tilt_year <- function(q, tt, delta) {
  z <- (tt - mean(tt)) / diff(range(tt))
  mtc_at <- function(lam) { w <- q * exp(lam * z); sum(w * tt) / sum(w) }
  target <- sum(q * tt) + delta
  if (delta == 0) return(list(q = q, ok = TRUE))
  hi <- 60
  if (mtc_at(hi) < target) {                 # target above what is possible
    w <- q * exp(hi * z); return(list(q = w / sum(w), ok = FALSE))
  }
  lam <- uniroot(function(l) mtc_at(l) - target, c(0, hi), tol = 1e-8)$root
  w <- q * exp(lam * z); list(q = w / sum(w), ok = TRUE)
}

detect <- function(m) {
  # (a) Mann-Kendall trend test, ignoring any break
  s <- unname(sens.slope(m)$estimates) * 10
  p <- mk.test(m)$p.value
  # (b) step + trend regression, which allows for the 2012-13 break
  f  <- summary(lm(m ~ yr + step))$coefficients
  b  <- f["yr", "Estimate"] * 10; pb <- f["yr", "Pr(>|t|)"]
  c(slope = s,  pos = as.numeric(s > 0 & p < 0.05),  neg = as.numeric(s < 0 & p < 0.05),
    st_slope = b, st_pos = as.numeric(b > 0 & pb < 0.05), st_neg = as.numeric(b < 0 & pb < 0.05))
}

# ---- 3. Run the scenarios ------------------------------------
DET_NAMES <- c("slope", "pos", "neg", "st_slope", "st_pos", "st_neg")
cat("\nRunning", N_SIM, "artificial series per scenario (please wait)...\n")
res <- list()
for (true_src in names(T_SRC)) for (brk in c(FALSE, TRUE)) for (k in seq_along(TARGETS)) {
  tt <- T_SRC[[true_src]]
  sims <- t(replicate(N_SIM, {
    Q  <- simulate_base(brk)
    ok <- TRUE
    for (i in seq_len(n_y)) {
      tl <- tilt_year(Q[i, ], tt, TARGETS[k] * (years[i] - years[1]) / 10)
      Q[i, ] <- tl$q; ok <- ok && tl$ok
    }
    c(reachable = ok,
      setNames(detect(as.vector(Q %*% T_SRC$AquaMaps)), paste0("aq_", DET_NAMES)),
      setNames(detect(as.vector(Q %*% T_SRC$Regional)), paste0("reg_", DET_NAMES)),
      turnover = 50 * sum(abs(Q[n_y, ] - Q[1, ])))
  }))
  res[[length(res) + 1]] <- data.frame(
    true_scale = true_src, break_2012 = brk, target_C_per_decade = TARGETS[k],
    target_label = TARGET_LABELS[k], sims)
}
sims <- bind_rows(res)

power <- sims %>%
  group_by(true_scale, break_2012, target_C_per_decade, target_label) %>%
  summarise(
    pct_reachable          = 100 * mean(reachable),
    power_AquaMaps_MTC     = 100 * mean(aq_pos),
    false_neg_AquaMaps_MTC = 100 * mean(aq_neg),
    median_slope_AquaMaps  = median(aq_slope),
    power_Regional_MTC     = 100 * mean(reg_pos),
    false_neg_Regional_MTC = 100 * mean(reg_neg),
    median_slope_Regional  = median(reg_slope),
    power_stepmodel_AquaMaps = 100 * mean(aq_st_pos),
    median_stepmodel_slope_AquaMaps = median(aq_st_slope),
    power_stepmodel_Regional = 100 * mean(reg_st_pos),
    median_stepmodel_slope_Regional = median(reg_st_slope),
    median_turnover_pct    = median(turnover),
    .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(power, "outputs/tables/power_simulation.csv", row.names = FALSE)
cat("\n--- CHECK 2: power (% of series with a significant positive trend) ---\n")
print(as.data.frame(power))

# ---- 4. Figure -----------------------------------------------
pl <- power %>%
  select(true_scale, break_2012, target_C_per_decade,
         `AquaMaps MTC | Mann-Kendall`      = power_AquaMaps_MTC,
         `Regional MTC | Mann-Kendall`      = power_Regional_MTC,
         `AquaMaps MTC | step + trend model` = power_stepmodel_AquaMaps,
         `Regional MTC | step + trend model` = power_stepmodel_Regional) %>%
  pivot_longer(-c(true_scale, break_2012, target_C_per_decade),
               names_to = "series", values_to = "power") %>%
  separate(series, c("measured", "test"), sep = " \\| ") %>%
  mutate(true_scale = paste("True thermal scale:", true_scale),
         break_2012 = ifelse(break_2012, "With the 2012-13 break", "Without break"))

p <- ggplot(pl, aes(target_C_per_decade, power, colour = measured, linetype = test)) +
  geom_hline(yintercept = 80, linetype = "dotted", colour = "grey50") +
  geom_vline(xintercept = SST_TREND, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.7) + geom_point(size = 1.5) +
  facet_grid(break_2012 ~ true_scale) +
  scale_colour_manual(values = c("#1b6ca8", "#e08214"), name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash"), name = NULL) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Simulated warming-driven MTC trend (\u00B0C per decade)",
       y = "Power: % of series with a significant rise",
       title = "Could the MTC analysis detect a warming signal?",
       subtitle = "Dashed line: SST trend on the Bangladesh shelf; dotted line: 80% power") +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.box = "vertical",
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

ggsave("outputs/figures/fig09_power.png", p, width = 8, height = 6, dpi = 300, bg = "white")
print(p)
# ---- 5. Observed MTC: step + trend model with AR(1) errors -----
# The residuals of the step + trend model are autocorrelated, so the
# ordinary p-value is too optimistic. A generalized least-squares
# model with AR(1) errors gives a more honest confidence interval
# for the trend that remains after allowing for the break.
mtc <- read.csv("data/processed/mtc_annual.csv")
ar1 <- bind_rows(lapply(c("main", "no_hilsa"), function(v) {
  d <- mtc[mtc$version == v, ]
  d$yr <- d$year - mean(d$year); d$step <- as.numeric(d$year >= STEP_YEAR)
  ols <- lm(MTC ~ yr + step, data = d)
  g   <- gls(MTC ~ yr + step, data = d, correlation = corAR1(form = ~ year))
  gi  <- intervals(g, which = "coef")$coef
  data.frame(mtc_version = v,
             ols_trend_per_decade = 10 * coef(ols)["yr"],
             ols_ci_low = 10 * confint(ols)["yr", 1], ols_ci_high = 10 * confint(ols)["yr", 2],
             ar1_trend_per_decade = 10 * gi["yr", "est."],
             ar1_ci_low = 10 * gi["yr", "lower"], ar1_ci_high = 10 * gi["yr", "upper"],
             ar1_p = summary(g)$tTable["yr", "p-value"],
             ar1_step_C = gi["step", "est."],
             ar1_phi = unname(coef(g$modelStruct$corStruct, unconstrained = FALSE)))
})) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
rownames(ar1) <- NULL
write.csv(ar1, "outputs/tables/step_trend_ar1.csv", row.names = FALSE)
cat("\n--- CHECK 3: observed trend after allowing for the break (per decade) ---\n")
print(ar1)

cat("\nDone. Saved power_simulation.csv, step_trend_ar1.csv and fig09_power.png\n")
