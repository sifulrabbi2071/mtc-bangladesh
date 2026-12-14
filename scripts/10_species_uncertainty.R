# =============================================================
# 10_species_uncertainty.R
# MTC paper - Step 10: how much does the MTC trend depend on the
# representative species chosen for each group?
#
# Each species group in the national statistics is represented by
# 1-4 species, averaged with equal weights. The true composition
# of each group is unknown. Here we repeat the MTC analysis many
# times (Monte Carlo), each time with:
#   - a random, non-empty subset of the representative species of
#     every group, and
#   - random weights for those species (Dirichlet(1) weights,
#     i.e. every composition is equally likely), and optionally
#   - a random error added to each species' preferred temperature
#     (normal, SD = 0.5, 1 or 2 degrees C).
# For every run we store the Sen's slope, the Mann-Kendall p-value,
# whether a step model beats a trend model (AIC), the step size,
# and the Pettitt change point.
#
# Hilsa (Tenualosa ilisha) and Bombay duck (Harpadon nehereus) are
# single-species groups, so only their temperature error varies.
#
# Input : data/processed/marine_catch_long.csv
#         data/processed/species_traits.csv
#         data/processed/species_traits_regional.csv
# Output: outputs/tables/species_mc_runs.csv
#         outputs/tables/species_mc_summary.csv
#         outputs/figures/fig08_species_uncertainty.png
#
# Run time: about 1-3 minutes.
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)

dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

set.seed(2026, kind = "Mersenne-Twister")        # makes the random runs reproducible
N_RUNS    <- 2000     # Monte Carlo runs per scenario
STEP_YEAR <- 2012     # first year after the shift (2012-13)
OTHER     <- "Other marine fish incl. sardine, tuna"

# ---- 1. Read the data ----------------------------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != OTHER)

sp_aq  <- read.csv("data/processed/species_traits.csv") %>%
  filter(group != OTHER) %>%
  select(group, species, temp_C = temp_mean_C)
sp_reg <- read.csv("data/processed/species_traits_regional.csv") %>%
  filter(!grepl("^Other", group)) %>%
  select(group, species, temp_C = temp_io_mean_C)

groups <- sort(unique(catch$group))
years  <- sort(unique(catch$year))
C <- catch %>%
  pivot_wider(names_from = group, values_from = catch_t) %>%
  arrange(year)
C <- as.matrix(C[, groups])            # years x groups (tonnes)
P <- C / rowSums(C)                    # catch shares

cat("\n--- CHECK 1: groups and number of representative species ---\n")
print(table(sp_aq$group))

# ---- 2. Helper functions -------------------------------------
# Random non-empty subset of species + Dirichlet(1) weights
group_temp <- function(t, sd_err) {
  t <- t + rnorm(length(t), 0, sd_err)          # temperature error
  n <- length(t)
  k <- if (n == 1) 1 else sample.int(n, 1)      # subset size
  keep <- if (n == 1) 1 else sample.int(n, k)
  w <- rexp(length(keep))                        # Dirichlet(1)
  sum(w / sum(w) * t[keep])
}

# Statistics for one MTC series
series_stats <- function(m) {
  sen <- sens.slope(m)
  mk  <- mk.test(m)
  step <- as.numeric(years >= STEP_YEAR)
  aic_trend <- AIC(lm(m ~ years))
  aic_step  <- AIC(lm(m ~ step))
  pt <- pettitt.test(m)
  c(sen_per_decade = 10 * unname(sen$estimates),
    mk_p           = mk$p.value,
    delta_aic      = aic_trend - aic_step,   # > 0: step model better
    step_C         = unname(coef(lm(m ~ step))[2]),
    pettitt_year   = years[pt$estimate[1]],
    pettitt_p      = pt$p.value)
}

run_scenario <- function(sp, sd_err, label, n_runs = N_RUNS) {
  temps <- split(sp$temp_C, sp$group)[groups]
  out <- t(replicate(n_runs, {
    tg <- vapply(temps, group_temp, numeric(1), sd_err = sd_err)
    series_stats(as.vector(P %*% tg))
  }))
  data.frame(scenario = label, run = seq_len(n_runs), out)
}

# ---- 3. Observed (fixed species, equal weights) --------------
obs_t <- function(sp) vapply(split(sp$temp_C, sp$group)[groups], mean, numeric(1))
observed <- rbind(
  data.frame(scenario = "AquaMaps, observed", run = 0,
             t(series_stats(as.vector(P %*% obs_t(sp_aq))))),
  data.frame(scenario = "Regional niche, observed", run = 0,
             t(series_stats(as.vector(P %*% obs_t(sp_reg))))))
cat("\n--- CHECK 2: observed values (should match Table 3) ---\n")
print(observed %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# ---- 4. Monte Carlo scenarios --------------------------------
cat("\nRunning", N_RUNS, "runs per scenario (please wait)...\n")
runs <- bind_rows(
  run_scenario(sp_aq,  0,   "A. AquaMaps: species and weights"),
  run_scenario(sp_aq,  0.5, "B. A + 0.5 \u00B0C temperature error"),
  run_scenario(sp_aq,  1,   "C. A + 1 \u00B0C temperature error"),
  run_scenario(sp_aq,  2,   "D. A + 2 \u00B0C temperature error"),
  run_scenario(sp_reg, 0,   "E. Regional niche: species and weights")
)
write.csv(runs, "outputs/tables/species_mc_runs.csv", row.names = FALSE)

summary_mc <- runs %>%
  group_by(scenario) %>%
  summarise(
    n_runs                 = n(),
    sen_median             = median(sen_per_decade),
    sen_q025               = quantile(sen_per_decade, 0.025),
    sen_q975               = quantile(sen_per_decade, 0.975),
    pct_negative           = 100 * mean(sen_per_decade < 0),
    pct_sig_negative       = 100 * mean(sen_per_decade < 0 & mk_p < 0.05),
    pct_sig_positive       = 100 * mean(sen_per_decade > 0 & mk_p < 0.05),
    pct_step_better_dAIC2  = 100 * mean(delta_aic > 2),
    step_median            = median(step_C),
    step_q025              = quantile(step_C, 0.025),
    step_q975              = quantile(step_C, 0.975),
    pct_pettitt_2011_12    = 100 * mean(pettitt_year == STEP_YEAR - 1 & pettitt_p < 0.05),
    .groups = "drop") %>%
  mutate(across(where(is.numeric) & !n_runs, ~ round(.x, 3)))

write.csv(summary_mc, "outputs/tables/species_mc_summary.csv", row.names = FALSE)
cat("\n--- CHECK 3: Monte Carlo summary ---\n")
print(as.data.frame(summary_mc))

# ---- 5. Figure -----------------------------------------------
obs_line <- data.frame(
  scenario = unique(runs$scenario),
  obs = c(rep(observed$sen_per_decade[1], 4), observed$sen_per_decade[2]))

p <- ggplot(runs, aes(x = sen_per_decade)) +
  geom_histogram(bins = 60, fill = "#1b6ca8", colour = NA) +
  geom_vline(xintercept = 0, colour = "grey30") +
  geom_vline(data = obs_line, aes(xintercept = obs),
             colour = "#d1495b", linetype = "dashed") +
  facet_wrap(~ scenario, ncol = 1, scales = "free_y") +
  labs(x = "Sen's slope of the MTC (\u00B0C per decade)", y = "Number of runs",
       title = "MTC trend under uncertainty in the representative species",
       subtitle = "Red dashed line: published analysis (fixed species, equal weights)") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "bold"))

ggsave("outputs/figures/fig08_species_uncertainty.png", p,
       width = 7, height = 8, dpi = 300, bg = "white")
print(p)
cat("\nDone. Saved species_mc_runs.csv, species_mc_summary.csv and fig08_species_uncertainty.png\n")
