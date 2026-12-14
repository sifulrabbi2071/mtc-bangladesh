# =============================================================
# 17_power_extended.R
# MTC paper - Step 17 (journal revision, Reviewer 1, comment 5):
# extended power analysis.
#
# Extends script 11 in four ways:
#   1. Both observed breaks (after 2011-12 and after 2014-15) can be
#      added to the artificial series, at fixed dates or at dates
#      drawn at random inside the Bai-Perron 95% confidence
#      intervals (first break: after 2010-11 to after 2012-13;
#      second break: after 2013-14 to after 2018-19).
#   2. Besides the block bootstrap of the observed residuals, the
#      noise can be generated as AR(1) processes with set
#      autocorrelation (phi = 0, 0.3, 0.6), keeping the observed
#      covariance between groups.
#   3. Three tests are compared:
#        MK        Mann-Kendall test, breaks ignored;
#        BP + GLS  breaks chosen in each series with the Bai-Perron
#                  procedure (BIC), then a step + trend model with
#                  AR(1) errors (REML), as in the main analysis;
#        known     step + trend model with AR(1) errors and steps at
#                  the true dates (an upper limit on power).
#   4. Signals from 0 to 0.30 degrees C per decade in steps of 0.02,
#      the minimum detectable trend at 80% power, and 95% Wilson
#      confidence intervals for every power estimate. The rate at
#      signal 0 is the false-positive rate.
#
# How the warming signal is imposed (unchanged from script 11): in
# each year the group shares are multiplied by exp(lambda * z),
# where z is the standardized thermal preference of the group, and
# lambda is chosen so that the MTC rises at the set rate. Warm-water
# groups therefore gain share and cool-water groups lose share in
# proportion to their thermal preference.
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/species_traits.csv
#         data/processed/species_traits_regional.csv
# Output: outputs/tables/rev3_power_extended.csv
#         outputs/tables/rev3_power_mdt80.csv
#
# Run time: about 30-60 minutes.
# How to run: open the project in RStudio, open this file, then
# click "Source".
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)
library(nlme)
library(strucchange)
library(parallel)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
N_SIM   <- 500
BLOCK   <- 3
OTHER   <- "Other marine fish incl. sardine, tuna"
SIGNALS <- sort(c(seq(0, 0.30, by = 0.02), 0.109, 0.19))   # grid plus the two reference rates
B1_RANGE <- 2011:2013          # first year of the new level
B2_RANGE <- 2014:2019
N_CORES <- max(1, detectCores() - 0)

# ---- 1. Data --------------------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != OTHER)
groups <- sort(unique(catch$group))
years  <- sort(unique(catch$year))
C <- catch %>% pivot_wider(names_from = group, values_from = catch_t) %>% arrange(year)
P <- as.matrix(C[, groups]); P <- P / rowSums(P)
n_y <- length(years); n_g <- length(groups)
yr  <- years - mean(years)

group_t <- function(file, col) {
  read.csv(file) %>% filter(group %in% groups) %>%
    group_by(group) %>% summarise(t = mean(.data[[col]]), .groups = "drop") %>%
    arrange(match(group, groups)) %>% pull(t)
}
T_SRC <- list(
  AquaMaps = group_t("data/processed/species_traits.csv", "temp_mean_C"),
  Regional = group_t("data/processed/species_traits_regional.csv", "temp_io_mean_C"))

# ---- 2. Noise and break model from the observed shares --------
L  <- log(P)
s1 <- as.numeric(years >= 2012); s2 <- as.numeric(years >= 2015)
fits <- lapply(seq_len(n_g), function(g) lm(L[, g] ~ yr + s1 + s2))
RES  <- sapply(fits, residuals)
STEP1 <- sapply(fits, function(f) coef(f)["s1"])
STEP2 <- sapply(fits, function(f) coef(f)["s2"])
MU    <- colMeans(L)
SIGMA <- cov(RES)
CH    <- chol(SIGMA + diag(1e-10, n_g))

block_noise <- function() {
  starts <- sample.int(n_y - BLOCK + 1, ceiling(n_y / BLOCK), replace = TRUE)
  RES[as.vector(sapply(starts, function(s) s:(s + BLOCK - 1)))[1:n_y], ]
}
ar_noise <- function(phi) {
  Z <- matrix(rnorm(n_y * n_g), n_y) %*% CH
  E <- Z
  for (t in 2:n_y) E[t, ] <- phi * E[t - 1, ] + sqrt(1 - phi^2) * Z[t, ]
  E
}
softmax_rows <- function(M) { E <- exp(M - apply(M, 1, max)); E / rowSums(E) }

tilt_year <- function(q, tt, delta) {
  if (delta == 0) return(list(q = q, ok = TRUE))
  z <- (tt - mean(tt)) / diff(range(tt))
  mtc_at <- function(lam) { w <- q * exp(lam * z); sum(w * tt) / sum(w) }
  target <- sum(q * tt) + delta
  hi <- 60
  if (mtc_at(hi) < target) { w <- q * exp(hi * z); return(list(q = w / sum(w), ok = FALSE)) }
  lam <- uniroot(function(l) mtc_at(l) - target, c(0, hi), tol = 1e-8)$root
  w <- q * exp(lam * z); list(q = w / sum(w), ok = TRUE)
}

# ---- 3. Tests --------------------------------------------------
gls_trend <- function(m, steps) {
  d <- data.frame(m = m, year = years, yr = yr)
  form <- "m ~ yr"
  for (k in seq_along(steps)) { d[[paste0("s", k)]] <- as.numeric(years >= steps[k]); form <- paste0(form, " + s", k) }
  g <- tryCatch(gls(as.formula(form), data = d, correlation = corAR1(form = ~ year), method = "REML"),
                error = function(e) NULL)
  if (is.null(g)) {   # fall back to OLS if the AR(1) fit fails
    f <- summary(lm(as.formula(form), data = d))$coefficients["yr", ]
    return(c(f[1], f[4]))
  }
  tt <- summary(g)$tTable["yr", ]; c(tt["Value"], tt["p-value"])
}
bp_steps <- function(m) {
  bp <- breakpoints(ts(m, start = years[1]) ~ 1, h = 3)
  nb <- as.integer(names(which.min(summary(bp)$RSS["BIC", ])))
  if (nb == 0) integer(0) else years[breakpoints(bp, breaks = nb)$breakpoints] + 1
}
run_tests <- function(m, true_steps) {
  s  <- unname(sens.slope(m)$estimates); p <- mk.test(m)$p.value
  b1 <- gls_trend(m, bp_steps(m))
  b2 <- gls_trend(m, true_steps)
  c(mk_pos = s > 0 & p < 0.05, mk_neg = s < 0 & p < 0.05,
    bp_pos = b1[1] > 0 & b1[2] < 0.05, bp_neg = b1[1] < 0 & b1[2] < 0.05,
    kn_pos = b2[1] > 0 & b2[2] < 0.05, kn_neg = b2[1] < 0 & b2[2] < 0.05)
}

# ---- 4. One artificial series ----------------------------------
one_series <- function(true_scale, breaks, noise, signal) {
  tt <- T_SRC[[true_scale]]
  E  <- if (noise == "block") block_noise() else ar_noise(as.numeric(sub("AR1_", "", noise)))
  steps <- switch(breaks,
    none        = integer(0),
    first       = 2012,
    both_fixed  = c(2012, 2015),
    both_random = c(sample(B1_RANGE, 1), sample(B2_RANGE, 1)))
  M <- matrix(MU, n_y, n_g, byrow = TRUE) + E
  if (length(steps) >= 1) { a <- as.numeric(years >= steps[1]); M <- M + outer(a - mean(a), STEP1) }
  if (length(steps) == 2) { b <- as.numeric(years >= steps[2]); M <- M + outer(b - mean(b), STEP2) }
  Q <- softmax_rows(M); ok <- TRUE
  for (i in seq_len(n_y)) {
    tl <- tilt_year(Q[i, ], tt, signal * (years[i] - years[1]) / 10)
    Q[i, ] <- tl$q; ok <- ok && tl$ok
  }
  c(reachable = ok,
    setNames(run_tests(as.vector(Q %*% T_SRC$AquaMaps), steps), paste0("aq_", c("mk_pos","mk_neg","bp_pos","bp_neg","kn_pos","kn_neg"))),
    setNames(run_tests(as.vector(Q %*% T_SRC$Regional), steps), paste0("rg_", c("mk_pos","mk_neg","bp_pos","bp_neg","kn_pos","kn_neg"))))
}

# ---- 5. Scenarios ---------------------------------------------
scen <- bind_rows(
  expand.grid(true_scale = "AquaMaps", breaks = c("none", "first", "both_fixed", "both_random"),
              noise = "block", stringsAsFactors = FALSE),
  expand.grid(true_scale = "AquaMaps", breaks = "both_random",
              noise = c("AR1_0", "AR1_0.3", "AR1_0.6"), stringsAsFactors = FALSE),
  expand.grid(true_scale = "Regional", breaks = c("none", "both_random"),
              noise = "block", stringsAsFactors = FALSE))
jobs <- merge(scen, data.frame(signal = SIGNALS))
cat("Scenarios:", nrow(scen), "| jobs:", nrow(jobs), "| series per job:", N_SIM, "\n")

run_job <- function(j) {
  r <- t(replicate(N_SIM, one_series(jobs$true_scale[j], jobs$breaks[j], jobs$noise[j], jobs$signal[j])))
  data.frame(jobs[j, ], n = N_SIM, t(colSums(r)))
}
t0 <- Sys.time()
out <- bind_rows(mclapply(seq_len(nrow(jobs)), run_job, mc.cores = N_CORES, mc.set.seed = TRUE))
cat("Run time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

# ---- 6. Power with Wilson intervals ----------------------------
wilson <- function(x, n) {
  p <- x / n; z <- 1.96
  c <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(100 * p, 100 * (c - h), 100 * (c + h))
}
long <- out %>%
  pivot_longer(matches("^(aq|rg)_"), names_to = c("measured", "test", "dir"),
               names_pattern = "(aq|rg)_(mk|bp|kn)_(pos|neg)", values_to = "x") %>%
  mutate(measured = recode(measured, aq = "AquaMaps MTC", rg = "Regional MTC"),
         test = recode(test, mk = "Mann-Kendall", bp = "BP + GLS", kn = "Known breaks + GLS"))
w <- wilson(long$x, long$n)
long <- long %>% mutate(pct = w[, 1], ci_low = w[, 2], ci_high = w[, 3],
                        pct_reachable = 100 * reachable / n)
write.csv(long %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
          "outputs/tables/rev3_power_extended.csv", row.names = FALSE)

# ---- 7. Minimum detectable trend at 80% power ------------------
mdt <- long %>% filter(dir == "pos") %>%
  group_by(true_scale, breaks, noise, measured, test) %>% arrange(signal, .by_group = TRUE) %>%
  summarise(false_positive_pct = pct[signal == 0],
            sig_negative_at_0_pct = NA,
            power_at_0.11 = approx(signal, pct, 0.109)$y,
            power_at_0.19 = approx(signal, pct, 0.19)$y,
            mdt80 = { k <- which(pct >= 80)[1]
                      if (is.na(k)) NA_real_ else if (k == 1) signal[1]
                      else approx(pct[(k - 1):k], signal[(k - 1):k], 80)$y },
            max_reachable_signal = max(signal[pct_reachable == 100]),
            .groups = "drop")
neg0 <- long %>% filter(dir == "neg", signal == 0) %>%
  select(true_scale, breaks, noise, measured, test, neg = pct)
mdt <- mdt %>% left_join(neg0, by = c("true_scale", "breaks", "noise", "measured", "test")) %>%
  mutate(sig_negative_at_0_pct = neg) %>% select(-neg) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
write.csv(mdt, "outputs/tables/rev3_power_mdt80.csv", row.names = FALSE)
cat("\n--- CHECK: minimum detectable trend at 80% power (deg C per decade) ---\n")
print(as.data.frame(mdt), row.names = FALSE)

# Restore the default random-number generator for scripts run after this one
RNGkind("Mersenne-Twister")
