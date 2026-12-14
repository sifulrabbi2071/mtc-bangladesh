# =============================================================
# 16_breaks_uncertainty.R
# MTC paper - Step 16 (journal revision, Reviewer 1, comment 2):
# how robust is the trend that remains once the breaks are
# allowed for?
#
#   1. Alternative break configurations: the step + trend model with
#      AR(1) errors is refitted for every one-break and two-break
#      configuration whose break dates lie inside the Bai-Perron
#      95% confidence intervals, and for the trend-only model.
#      Akaike weights (ML fits) give a model-averaged remaining
#      trend that includes the uncertainty in the number and dates
#      of the breaks.
#   2. Parametric bootstrap of the whole procedure: artificial MTC
#      series are generated from the fitted two-step model with
#      AR(1) errors. In each series the number and dates of the
#      breaks are chosen again with the Bai-Perron procedure (BIC),
#      and the remaining trend is then estimated with steps at the
#      chosen dates. This shows (a) how often the procedure finds
#      the breaks, (b) how often it reports a significant trend when
#      the true trend is zero (false-positive rate) and (c) the
#      spread of the trend estimate once break selection is included.
#
# Input : data/processed/mtc_annual.csv
#         outputs/tables/rev_breakpoints.csv (from script 14)
# Output: outputs/tables/rev3_break_configurations.csv
#         outputs/tables/rev3_model_average.csv
#         outputs/tables/rev3_procedure_bootstrap.csv
#         outputs/tables/rev3_bootstrap_interval.csv
#
# Run time: about 5-10 minutes.
# How to run: open the project in RStudio, open this file, then
# click "Source". Run scripts 03 and 14 first.
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(nlme)
library(strucchange)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026, kind = "Mersenne-Twister")
N_BOOT <- 1000
fy_label <- function(y) paste0(y, "-", substr(y + 1, 3, 4))

# ---- 1. Data --------------------------------------------------
main  <- read.csv("data/processed/mtc_annual.csv") %>%
  filter(version == "main") %>% arrange(year)
y     <- main$MTC
years <- main$year
yr    <- years - mean(years)
n     <- length(y)

# Break dates are written as the first year of the new level:
# "after 2011-12" = step from fiscal year 2012-13 (year 2012).
# Bai-Perron 95% confidence intervals (script 14):
#   first break after 2010-11 to after 2012-13 -> step years 2011-2013
#   second break after 2013-14 to after 2018-19 -> step years 2014-2019
B1 <- 2011:2013
B2 <- 2014:2019

# ---- 2. Fit one configuration ---------------------------------
fit_config <- function(steps, yy = y) {
  d <- data.frame(y = yy, year = years, yr = yr)
  form <- "y ~ yr"
  for (k in seq_along(steps)) {
    d[[paste0("s", k)]] <- as.numeric(years >= steps[k])
    form <- paste0(form, " + s", k)
  }
  form <- as.formula(form)
  gr <- tryCatch(gls(form, data = d, correlation = corAR1(form = ~ year), method = "REML"),
                 error = function(e) NULL)
  gm <- tryCatch(gls(form, data = d, correlation = corAR1(form = ~ year), method = "ML"),
                 error = function(e) NULL)
  if (is.null(gr) || is.null(gm)) return(NULL)
  tt <- summary(gr)$tTable["yr", ]
  ci <- tryCatch(intervals(gr, which = "coef")$coef["yr", ],
                 error = function(e) c(NA, tt["Value"], NA))
  # ML estimates, shown for comparison with the original submission
  # (REML is used for inference because ML standard errors are
  # biased downward in short series)
  tm  <- summary(gm)$tTable["yr", ]
  cim <- tryCatch(intervals(gm, which = "coef")$coef["yr", ],
                  error = function(e) c(NA, tm["Value"], NA))
  data.frame(
    n_breaks = length(steps),
    breaks   = if (length(steps) == 0) "none" else paste("after", fy_label(steps - 1), collapse = "; "),
    trend    = 10 * unname(tt["Value"]),
    low      = 10 * unname(ci[1]), high = 10 * unname(ci[3]),
    se       = 10 * unname(tt["Std.Error"]),
    p        = unname(tt["p-value"]),
    phi      = unname(coef(gr$modelStruct$corStruct, unconstrained = FALSE)),
    AIC_ML   = AIC(gm),
    ML_trend = 10 * unname(tm["Value"]),
    ML_low   = 10 * unname(cim[1]), ML_high = 10 * unname(cim[3]),
    ML_p     = unname(tm["p-value"]))
}

# ---- 3. All configurations ------------------------------------
configs <- c(list(integer(0)), as.list(2009:2017),
             do.call(c, lapply(B1, function(a) lapply(B2, function(b) c(a, b)))))
tab <- bind_rows(lapply(configs, fit_config)) %>%
  distinct() %>%
  mutate(dAIC = AIC_ML - min(AIC_ML),
         weight = exp(-dAIC / 2) / sum(exp(-dAIC / 2))) %>%
  arrange(dAIC)

write.csv(tab %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_break_configurations.csv", row.names = FALSE)
cat("\n--- CHECK 1: remaining trend (deg C per decade) by break configuration ---\n")
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# Model-averaged trend (Burnham and Anderson): weighted mean and
# unconditional standard error, which adds the spread between
# configurations to the within-model standard error.
ma <- function(d, label) {
  w <- d$weight / sum(d$weight)
  est <- sum(w * d$trend)
  se  <- sum(w * sqrt(d$se^2 + (d$trend - est)^2))
  data.frame(set = label, n_models = nrow(d), trend = est, se = se,
             low = est - 1.96 * se, high = est + 1.96 * se,
             weight_two_breaks = sum(w[d$n_breaks == 2]),
             weight_one_break  = sum(w[d$n_breaks == 1]),
             weight_no_break   = sum(w[d$n_breaks == 0]))
}
mavg <- bind_rows(ma(tab, "All configurations"),
                  ma(filter(tab, n_breaks == 2), "Two-break configurations only"),
                  ma(filter(tab, n_breaks == 1), "One-break configurations only"))
write.csv(mavg %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_model_average.csv", row.names = FALSE)
cat("\n--- CHECK 2: model-averaged remaining trend ---\n")
print(mavg %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# ---- 4. Parametric bootstrap of the whole procedure -----------
# Fitted two-step model (steps 2012 and 2015) with AR(1) errors.
d0 <- data.frame(y = y, year = years, yr = yr,
                 s1 = as.numeric(years >= 2012), s2 = as.numeric(years >= 2015))
g2 <- gls(y ~ yr + s1 + s2, data = d0, correlation = corAR1(form = ~ year), method = "REML")
b  <- coef(g2)
phi_fit <- unname(coef(g2$modelStruct$corStruct, unconstrained = FALSE))
sig <- g2$sigma

ar1_noise <- function(phi, s) as.vector(arima.sim(list(ar = phi), n = n, sd = s * sqrt(1 - phi^2)))

choose_breaks <- function(yy) {
  bp  <- breakpoints(ts(yy, start = years[1]) ~ 1, h = 3)
  bic <- summary(bp)$RSS["BIC", ]
  nb  <- as.integer(names(which.min(bic)))
  if (nb == 0) return(integer(0))
  years[breakpoints(bp, breaks = nb)$breakpoints] + 1      # first year of the new level
}

one_run <- function(true_trend, phi) {
  mu <- b[1] + true_trend / 10 * yr + b["s1"] * d0$s1 + b["s2"] * d0$s2
  yy <- mu + ar1_noise(phi, sig)
  st <- choose_breaks(yy)
  f  <- fit_config(st, yy)
  if (is.null(f)) return(NULL)
  data.frame(true_trend = true_trend, phi = phi, n_found = length(st),
             found_both = length(st) == 2 && abs(st[1] - 2012) <= 1 && abs(st[2] - 2015) <= 1,
             est = f$trend, p = f$p)
}

scen <- expand.grid(true_trend = c(0, 10 * b["yr"]), phi = c(phi_fit, 0.6))
cat("\nRunning", N_BOOT, "artificial series per scenario (please wait)...\n")
boot <- bind_rows(lapply(seq_len(nrow(scen)), function(i)
  bind_rows(replicate(N_BOOT, one_run(scen$true_trend[i], scen$phi[i]), simplify = FALSE))))

bsum <- boot %>% group_by(true_trend, phi) %>%
  summarise(n_runs = n(),
            pct_two_breaks_found  = 100 * mean(n_found == 2),
            pct_both_dates_within_1yr = 100 * mean(found_both),
            pct_more_than_two = 100 * mean(n_found > 2),
            pct_one_break  = 100 * mean(n_found == 1),
            pct_no_break   = 100 * mean(n_found == 0),
            mean_est = mean(est), sd_est = sd(est),
            q025 = quantile(est, 0.025), q975 = quantile(est, 0.975),
            pct_sig_positive = 100 * mean(p < 0.05 & est > 0),
            pct_sig_negative = 100 * mean(p < 0.05 & est < 0),
            .groups = "drop") %>%
  mutate(true_trend = round(true_trend, 3), phi = round(phi, 3))

# Bootstrap interval for the observed estimate (basic method):
# observed - (quantiles of estimate - true value), fitted phi.
obs <- tab$trend[tab$breaks == "after 2011-12; after 2014-15"]
bb  <- boot %>% filter(abs(true_trend - 10 * b["yr"]) < 1e-9, abs(phi - phi_fit) < 1e-9)
bci <- obs - quantile(bb$est - 10 * b["yr"], c(0.975, 0.025))
ci_row <- data.frame(observed_trend = obs, basic_ci_low = unname(bci[1]),
                     basic_ci_high = unname(bci[2]), phi_used = phi_fit)
write.csv(ci_row %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
          "outputs/tables/rev3_bootstrap_interval.csv", row.names = FALSE)

write.csv(bsum %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
          "outputs/tables/rev3_procedure_bootstrap.csv", row.names = FALSE)
cat("\n--- CHECK 3: parametric bootstrap of break selection + trend estimation ---\n")
print(as.data.frame(bsum), row.names = FALSE)
cat("\nObserved remaining trend:", round(obs, 3),
    " | bootstrap 95% interval including break selection:",
    round(bci[1], 3), "to", round(bci[2], 3), "\n")

# ---- 5. Error structures, fitted by REML -----------------------
# One-step and two-step models with AR(1), ARMA(1,1) and AR(2)
# errors (script 14 fitted these by ML; REML is used here for
# consistency with the main estimates).
err <- bind_rows(lapply(list(`One step (after 2011-12)` = y ~ yr + s1,
                             `Two steps (after 2011-12 and 2014-15)` = y ~ yr + s1 + s2), function(f) {
  bind_rows(lapply(c("AR(1)", "ARMA(1,1)", "AR(2)"), function(nm) {
    cs <- switch(nm, `AR(1)` = corAR1(form = ~ year),
                 `ARMA(1,1)` = corARMA(form = ~ year, p = 1, q = 1),
                 `AR(2)` = corARMA(form = ~ year, p = 2, q = 0))
    g  <- gls(f, data = d0, correlation = cs, method = "REML")
    ci <- intervals(g, which = "coef")$coef["yr", ]
    data.frame(errors = nm, trend = 10 * ci[2], low = 10 * ci[1], high = 10 * ci[3],
               p = summary(g)$tTable["yr", "p-value"])
  }))
}), .id = "model")
rownames(err) <- NULL
write.csv(err %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
          "outputs/tables/rev3_error_structures_reml.csv", row.names = FALSE)
cat("\n--- CHECK 4: remaining trend with different error structures (REML) ---\n")
print(err %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
