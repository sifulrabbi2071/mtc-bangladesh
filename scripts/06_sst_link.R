# =============================================================
# 06_sst_link.R
# MTC paper - Step 5b: does the MTC follow the sea temperature
# off Bangladesh?
#
# If the catch composition responds to ocean warming, the MTC
# should rise when SST rises (Cheung et al. 2013). Here we:
#   1. Build an annual SST series for the Bangladesh shelf
#      (HadISST, 1 degree, monthly), averaged over the fiscal year
#      (July-June) so it matches the catch statistics.
#   2. Test the SST trend (Mann-Kendall + Sen's slope).
#   3. Correlate MTC with SST at lags of 0, 1 and 2 years
#      (SST leading), both on the raw series and on year-to-year
#      differences. Differences remove the shared long-term trend,
#      which otherwise inflates correlations between two series.
#
# Input : data/processed/mtc_annual.csv          (from 03_mtc.R)
#         data/raw/hadisst_bd_2000_2025.csv      (downloaded once)
# Output: data/processed/sst_bd_annual.csv
#         outputs/tables/sst_trend.csv
#         outputs/tables/mtc_sst_correlation.csv
#         outputs/figures/fig06_mtc_vs_sst.png
#
# NOTE: if the download fails on your network, put the file
# hadisst_bd_2000_2025.csv (supplied separately) in data/raw/.
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(trend)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

# ---- 1. SST for the Bangladesh shelf -------------------------
# Box: 88-93 E, 18-23 N (1-degree cells centered 88.5-92.5 E,
# 18.5-22.5 N). Covers the main fishing grounds of the Bangladesh
# EEZ; land cells have no SST and are ignored.
sst_file <- "data/raw/hadisst_bd_2000_2025.csv"
if (!file.exists(sst_file)) {
  cat("Downloading HadISST for the Bangladesh shelf (about 0.4 MB)...\n")
  url <- paste0("https://coastwatch.pfeg.noaa.gov/erddap/griddap/erdHadISST.csv?",
                "sst%5B(2000-07-01):1:(2025-06-30)%5D",
                "%5B(22.5):1:(18.5)%5D%5B(88.5):1:(92.5)%5D")
  tmp <- tempfile(fileext = ".csv")
  download.file(url, tmp, mode = "wb", quiet = TRUE)
  read.csv(tmp, skip = 2, header = FALSE,
           col.names = c("time", "lat", "lon", "sst")) %>%
    write.csv(sst_file, row.names = FALSE)
}

sst_month <- read.csv(sst_file) %>%
  filter(!is.na(sst)) %>%
  mutate(date  = as.Date(substr(time, 1, 10)),
         month = as.integer(format(date, "%m")),
         yr    = as.integer(format(date, "%Y")),
         # fiscal year starting in July: Jul 2002 - Jun 2003 -> 2002
         year  = ifelse(month >= 7, yr, yr - 1)) %>%
  group_by(year, month) %>%
  summarise(sst = mean(sst), .groups = "drop")      # mean over cells

sst_year <- sst_month %>%
  group_by(year) %>%
  summarise(n_months = n(), sst_C = round(mean(sst), 3), .groups = "drop") %>%
  filter(n_months == 12)                            # complete years only

write.csv(sst_year, "data/processed/sst_bd_annual.csv", row.names = FALSE)

cat("\n--- CHECK 1: fiscal years with SST:", min(sst_year$year), "to",
    max(sst_year$year), "(", nrow(sst_year), "years ) ---\n")
print(as.data.frame(sst_year))

# ---- 2. SST trend over the study period ----------------------
trend_stats <- function(v) {
  s <- sens.slope(v)
  data.frame(sen_per_decade = round(10 * unname(s$estimates), 3),
             ci_low         = round(10 * s$conf.int[1], 3),
             ci_high        = round(10 * s$conf.int[2], 3),
             mk_p           = round(mk.test(v)$p.value, 4))
}

study <- sst_year %>% filter(year >= 2002, year <= 2024)
sst_trend <- data.frame(series = "SST Bangladesh shelf, 2002-03 to 2024-25",
                        trend_stats(study$sst_C))
write.csv(sst_trend, "outputs/tables/sst_trend.csv", row.names = FALSE)

cat("\n--- CHECK 2: SST trend (degrees C per decade) ---\n")
print(sst_trend)

# ---- 3. MTC vs SST correlations ------------------------------
mtc <- read.csv("data/processed/mtc_annual.csv") %>%
  filter(version %in% c("main", "no_hilsa")) %>%
  select(version, year, MTC)

cor_one <- function(x, y) {
  ok <- complete.cases(x, y)
  ct <- cor.test(x[ok], y[ok])
  data.frame(n = sum(ok), r = round(unname(ct$estimate), 3),
             p = round(ct$p.value, 4))
}

results <- list()
for (v in c("main", "no_hilsa")) {
  for (lag in 0:2) {
    d <- mtc %>%
      filter(version == v) %>%
      mutate(sst_year = year - lag) %>%
      left_join(sst_year %>% select(sst_year = year, sst_C), by = "sst_year") %>%
      arrange(year)
    results[[length(results) + 1]] <- data.frame(
      mtc_version = v, sst_lag_years = lag, series = "raw values",
      cor_one(d$MTC, d$sst_C))
    results[[length(results) + 1]] <- data.frame(
      mtc_version = v, sst_lag_years = lag, series = "year-to-year differences",
      cor_one(diff(d$MTC), diff(d$sst_C)))
  }
}
cors <- bind_rows(results)
write.csv(cors, "outputs/tables/mtc_sst_correlation.csv", row.names = FALSE)

cat("\n--- CHECK 3: correlation between MTC and SST ---\n")
cat("(positive r = MTC rises with SST, as expected under warming)\n")
print(cors)

# ---- 4. Figure 6: MTC and SST on one scale -------------------
# Both series converted to z-scores (mean 0, SD 1) so their
# directions can be compared.
fig_d <- mtc %>%
  filter(version == "main") %>%
  select(year, MTC) %>%
  left_join(sst_year %>% select(year, sst_C), by = "year") %>%
  mutate(`MTC (8 groups, AquaMaps)`  = as.numeric(scale(MTC)),
         `SST, Bangladesh shelf`     = as.numeric(scale(sst_C))) %>%
  select(year, `MTC (8 groups, AquaMaps)`, `SST, Bangladesh shelf`) %>%
  pivot_longer(-year, names_to = "series", values_to = "z")

p <- ggplot(fig_d, aes(x = year, y = z, colour = series)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.5,
              linetype = "dashed", formula = y ~ x) +
  scale_colour_manual(values = c("#1b6ca8", "#d1495b"), name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2024, 4),
                     labels = function(x) paste0(x, "-", substr(x + 1, 3, 4))) +
  labs(x = "Fiscal year", y = "Standardized value (z-score)",
       title = "Mean temperature of the catch vs sea surface temperature",
       subtitle = "Dashed lines: linear trends",
       caption = "SST: HadISST 1\u00B0 (Met Office Hadley Centre), 88-93\u00B0E, 18-23\u00B0N, July-June means.") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave("outputs/figures/fig06_mtc_vs_sst.png", p, width = 8, height = 5, dpi = 300, bg = "white")
print(p)

cat("\nDone. Saved sst_bd_annual.csv, sst_trend.csv, mtc_sst_correlation.csv",
    "and fig06_mtc_vs_sst.png\n")
