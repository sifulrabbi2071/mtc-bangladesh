# =============================================================
# 04_robustness_groups.R
# MTC paper - Step 5a: which species groups drive the MTC trend,
# and is the trend robust to data breaks?
#
#   A. Leave-one-group-out: drop each group in turn, recompute
#      the MTC and its trend.
#   B. Decomposition: how much each group contributed to the
#      change in MTC between the first and last 5 years.
#        delta_MTC = sum_i (T_i - MTC_ref) * delta_share_i
#      A group lowers the MTC if it is cooler than average and its
#      share grows, or if it is warmer than average and its share
#      shrinks.
#   C. Period sensitivity: repeat the trend test without the
#      years affected by known data breaks.
#   D. Step or trend? The MTC drops once, between 2011-12 and
#      2012-13 (Pettitt test in 07). In that year the yearbooks
#      show an unexplained re-allocation of gill-net catch from
#      sea catfish to 'other marine fish' and an effort frame that
#      had not been updated (data/raw/yearbook_audit.csv). We test
#      (i) the trend inside each period and (ii) three models:
#      trend only, step only, and step + trend.
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/group_traits.csv
# Output: outputs/tables/logo_trends.csv
#         outputs/tables/decomposition.csv
#         outputs/tables/period_sensitivity.csv
#         outputs/tables/step_segments.csv
#         outputs/tables/step_models.csv
#         outputs/figures/fig03_decomposition.png
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Data: the 8 identified groups ------------------------
other  <- "Other marine fish incl. sardine, tuna"
traits <- read.csv("data/processed/group_traits.csv")

d <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(fiscal_year, year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != other) %>%
  left_join(traits %>% select(group, temp_mean_C), by = "group")

groups <- sort(unique(d$group))

# Helper: MTC per year from a data frame of groups
mtc_series <- function(x) {
  x %>%
    group_by(fiscal_year, year) %>%
    summarise(MTC = sum(temp_mean_C * catch_t) / sum(catch_t), .groups = "drop") %>%
    arrange(year)
}

# Helper: Sen's slope (per decade), 95% CI and Mann-Kendall p
trend_stats <- function(v) {
  s <- sens.slope(v)
  data.frame(sen_per_decade = round(10 * unname(s$estimates), 3),
             ci_low         = round(10 * s$conf.int[1], 3),
             ci_high        = round(10 * s$conf.int[2], 3),
             mk_p           = round(mk.test(v)$p.value, 4))
}

# ---- A. Leave-one-group-out ----------------------------------
logo <- bind_rows(
  data.frame(dropped = "none (main)", trend_stats(mtc_series(d)$MTC)),
  lapply(groups, function(g) {
    data.frame(dropped = g, trend_stats(mtc_series(filter(d, group != g))$MTC))
  })
)
# Also drop the two cool-water groups together
logo <- bind_rows(
  logo,
  data.frame(dropped = "Hilsa + Bombay duck",
             trend_stats(mtc_series(filter(d, !group %in% c("Hilsa", "Bombay duck")))$MTC))
)

write.csv(logo, "outputs/tables/logo_trends.csv", row.names = FALSE)
cat("\n--- CHECK A: trend after dropping one group (per decade) ---\n")
print(logo)

# ---- B. Decomposition of the MTC change ----------------------
first_yrs <- 2002:2006   # 2002-03 to 2006-07
last_yrs  <- 2020:2024   # 2020-21 to 2024-25

shares <- d %>%
  group_by(year) %>%
  mutate(share = catch_t / sum(catch_t)) %>%
  ungroup() %>%
  mutate(period = case_when(year %in% first_yrs ~ "first",
                            year %in% last_yrs  ~ "last")) %>%
  filter(!is.na(period)) %>%
  group_by(group, temp_mean_C, period) %>%
  summarise(share = mean(share), .groups = "drop") %>%
  pivot_wider(names_from = period, values_from = share)

mtc_first <- sum(shares$temp_mean_C * shares$first)
mtc_last  <- sum(shares$temp_mean_C * shares$last)
mtc_ref   <- (mtc_first + mtc_last) / 2

decomp <- shares %>%
  mutate(share_first_pct = round(100 * first, 1),
         share_last_pct  = round(100 * last, 1),
         temp_minus_ref  = round(temp_mean_C - mtc_ref, 2),
         contribution_C  = (temp_mean_C - mtc_ref) * (last - first)) %>%
  select(group, temp_mean_C, temp_minus_ref, share_first_pct,
         share_last_pct, contribution_C) %>%
  arrange(contribution_C)

cat("\n--- CHECK B: decomposition of the MTC change ---\n")
cat("MTC first 5 years:", round(mtc_first, 3),
    "| last 5 years:", round(mtc_last, 3),
    "| change:", round(mtc_last - mtc_first, 3), "\n")
cat("Sum of contributions:", round(sum(decomp$contribution_C), 3),
    "(must equal the change above)\n\n")
decomp$contribution_C <- round(decomp$contribution_C, 3)
print(as.data.frame(decomp))
write.csv(decomp, "outputs/tables/decomposition.csv", row.names = FALSE)

# Figure 3: contribution of each group
p <- ggplot(decomp, aes(x = contribution_C,
                        y = reorder(group, -contribution_C),
                        fill = contribution_C < 0)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = 0, colour = "grey30") +
  scale_fill_manual(values = c(`TRUE` = "#1b6ca8", `FALSE` = "#d1495b"),
                    labels = c(`TRUE` = "Lowers MTC", `FALSE` = "Raises MTC"),
                    name = NULL) +
  labs(x = "Contribution to MTC change (\u00B0C)", y = NULL,
       title = "Which groups changed the mean temperature of the catch?",
       subtitle = sprintf("Mean of 2020-21 to 2024-25 minus mean of 2002-03 to 2006-07: %+.2f \u00B0C",
                          mtc_last - mtc_first)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave("outputs/figures/fig03_decomposition.png", p, width = 8, height = 4.5, dpi = 300, bg = "white")
print(p)

# ---- C. Period sensitivity -----------------------------------
# 2008-09: reclassification of several groups (data issue flags)
# 2023-24: anomalously low marine shrimp catch
# 2024-25: new data source for marine catch
mtc_main <- mtc_series(d)

periods <- list(
  "Full: 2002-03 to 2024-25"            = mtc_main$year,
  "Without 2024-25 (new data source)"   = setdiff(mtc_main$year, 2024),
  "Without 2023-24 (shrimp anomaly)"    = setdiff(mtc_main$year, 2023),
  "After reclassification: 2009-10 on"  = mtc_main$year[mtc_main$year >= 2009],
  "2009-10 to 2022-23 (no breaks)"      = 2009:2022
)

period_sens <- bind_rows(lapply(names(periods), function(nm) {
  x <- mtc_main %>% filter(year %in% periods[[nm]])
  data.frame(period = nm, n_years = nrow(x), trend_stats(x$MTC))
}))

write.csv(period_sens, "outputs/tables/period_sensitivity.csv", row.names = FALSE)
cat("\n--- CHECK C: trend of the main MTC in different periods ---\n")
print(period_sens)

# ---- D. Step or trend? --------------------------------------
STEP_YEAR <- 2012   # first fiscal year after the break (2012-13)

mtc_versions <- list(
  main     = mtc_series(d),
  no_hilsa = mtc_series(filter(d, group != "Hilsa"))
)

# (i) trend inside each period
segments <- bind_rows(lapply(names(mtc_versions), function(v) {
  x <- mtc_versions[[v]]
  bind_rows(
    data.frame(mtc_version = v, period = "2002-03 to 2011-12",
               n_years = sum(x$year < STEP_YEAR),
               mean_MTC = round(mean(x$MTC[x$year < STEP_YEAR]), 3),
               trend_stats(x$MTC[x$year < STEP_YEAR])),
    data.frame(mtc_version = v, period = "2012-13 to 2024-25",
               n_years = sum(x$year >= STEP_YEAR),
               mean_MTC = round(mean(x$MTC[x$year >= STEP_YEAR]), 3),
               trend_stats(x$MTC[x$year >= STEP_YEAR]))
  )
}))
write.csv(segments, "outputs/tables/step_segments.csv", row.names = FALSE)

cat("\n--- CHECK D1: trend inside each period (per decade) ---\n")
print(segments)

# (ii) trend only vs step only vs step + trend (ordinary least
# squares; lower AIC = better model; step = MTC change at 2012-13)
step_models <- bind_rows(lapply(names(mtc_versions), function(v) {
  x <- mtc_versions[[v]] %>%
    mutate(decade = (year - 2002) / 10,
           step   = as.integer(year >= STEP_YEAR))
  m_trend <- lm(MTC ~ decade, data = x)
  m_step  <- lm(MTC ~ step, data = x)
  m_both  <- lm(MTC ~ decade + step, data = x)
  coef_or_na <- function(m, term, what) {
    cf <- summary(m)$coefficients
    if (term %in% rownames(cf)) unname(cf[term, what]) else NA_real_
  }
  bind_rows(lapply(list(`trend only` = m_trend, `step only` = m_step,
                        `step + trend` = m_both), function(m) {
    data.frame(trend_per_decade = round(coef_or_na(m, "decade", "Estimate"), 3),
               trend_p          = round(coef_or_na(m, "decade", "Pr(>|t|)"), 4),
               step_C           = round(coef_or_na(m, "step", "Estimate"), 3),
               step_p           = round(coef_or_na(m, "step", "Pr(>|t|)"), 4),
               adj_r2           = round(summary(m)$adj.r.squared, 3),
               AIC              = round(AIC(m), 1),
               resid_lag1_acf   = round(acf(resid(m), plot = FALSE)$acf[2], 2))
  }), .id = "model") %>%
    mutate(mtc_version = v, .before = 1)
}))
write.csv(step_models, "outputs/tables/step_models.csv", row.names = FALSE)

cat("\n--- CHECK D2: trend only vs step only vs step + trend ---\n")
cat("(lower AIC = better; step_C = change in MTC at 2012-13)\n")
print(step_models)

cat("\nDone. Saved logo_trends.csv, decomposition.csv, period_sensitivity.csv,",
    "step_segments.csv, step_models.csv and fig03_decomposition.png\n")
