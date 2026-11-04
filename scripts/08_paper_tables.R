# =============================================================
# 08_paper_tables.R
# MTC paper - Step 6: build the three main tables of the paper
# from the results of scripts 02-07 and the yearbook audit.
#
#   Table 1: the eight species groups - representative species,
#            temperature (two sources), trophic level, maximum
#            length, vulnerability, catch share (first vs last
#            5 years).
#   Table 2: all trend tests in one place - MTC under every
#            version / temperature source / period, plus SST and
#            the other indicators; section F = the MTC inside the
#            periods before and after the 2012-13 step.
#   Table 3: data audit of the three DoF yearbooks around the
#            step (2011-12 to 2013-14): effort frame, mechanized
#            gill-net catch by group, industrial (trawl) catch.
#
# Input : files in data/processed/ and outputs/tables/
#         data/raw/yearbook_audit.csv (typed from the yearbooks)
# Output: outputs/tables/table1_groups.csv
#         outputs/tables/table2_trends.csv
#         outputs/tables/table3_data_audit.csv
#
# How to run: open the mtc_paper project in RStudio, open this
# file, then press Ctrl + Shift + Enter (or click "Source").
# =============================================================

# ---- 0. Packages ---------------------------------------------
library(dplyr)
library(tidyr)
library(trend)

other <- "Other marine fish incl. sardine, tuna"

# ---- 1. Table 1: species groups ------------------------------
traits   <- read.csv("data/processed/species_traits.csv")
regional <- read.csv("data/processed/species_traits_regional.csv")
life     <- read.csv("data/processed/species_life_history.csv")
decomp   <- read.csv("outputs/tables/decomposition.csv")

species_tab <- traits %>%
  select(group, species, temp_mean_C, trophic_level) %>%
  left_join(regional %>% select(species, temp_io_mean_C), by = "species") %>%
  left_join(life %>% select(species, max_length_cm, vulnerability), by = "species")

table1 <- species_tab %>%
  filter(group != other) %>%
  group_by(group) %>%
  summarise(representative_species = paste(species, collapse = "; "),
            temp_aquamaps_C        = round(mean(temp_mean_C), 1),
            temp_indian_ocean_C    = round(mean(temp_io_mean_C, na.rm = TRUE), 2),
            trophic_level          = round(mean(trophic_level), 2),
            max_length_cm          = round(mean(max_length_cm, na.rm = TRUE), 0),
            vulnerability          = round(mean(vulnerability, na.rm = TRUE), 0),
            .groups = "drop") %>%
  left_join(decomp %>% select(group, share_2002_06_pct = share_first_pct,
                              share_2020_24_pct = share_last_pct,
                              contribution_to_dMTC_C = contribution_C),
            by = "group") %>%
  arrange(temp_aquamaps_C)

write.csv(table1, "outputs/tables/table1_groups.csv", row.names = FALSE)
cat("\n--- TABLE 1: species groups ---\n")
print(as.data.frame(table1 %>% select(-representative_species)))

# ---- 2. Extra MTC versions for Table 2 -----------------------
# MTC with AquaMaps minimum and maximum preferred temperature
# (lower and upper edge of the thermal niche)
group_t <- traits %>%
  group_by(group) %>%
  summarise(t_min = mean(temp_min_C), t_max = mean(temp_max_C), .groups = "drop")

catch_g <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  filter(group != other) %>%
  left_join(group_t, by = "group")

edge <- catch_g %>%
  group_by(year) %>%
  summarise(MTC_min = sum(t_min * catch_t) / sum(catch_t),
            MTC_max = sum(t_max * catch_t) / sum(catch_t),
            .groups = "drop") %>%
  arrange(year)

trend_row <- function(label, v) {
  s <- sens.slope(v)
  data.frame(series = label, n_years = length(v),
             sen_per_decade = round(10 * unname(s$estimates), 3),
             ci_low  = round(10 * s$conf.int[1], 3),
             ci_high = round(10 * s$conf.int[2], 3),
             mk_p    = round(mk.test(v)$p.value, 4))
}

# ---- 3. Table 2: all trend tests -----------------------------
mtc_tr  <- read.csv("outputs/tables/mtc_trends.csv")
src_tr  <- read.csv("outputs/tables/mtc_temperature_source.csv")
per_tr  <- read.csv("outputs/tables/period_sensitivity.csv")
logo_tr <- read.csv("outputs/tables/logo_trends.csv")
sst_tr  <- read.csv("outputs/tables/sst_trend.csv")
ind     <- read.csv("data/processed/indicators_annual.csv") %>% arrange(year)

pick_mtc <- function(version, label) {
  x <- mtc_tr %>% filter(version == !!version, index == "MTC")
  data.frame(series = label, n_years = x$n_years,
             sen_per_decade = x$sen_slope_per_decade,
             ci_low = x$ci_low_per_decade, ci_high = x$ci_high_per_decade,
             mk_p = x$mk_p_value)
}

table2 <- bind_rows(
  data.frame(section = "A. MTC, main analysis",
             pick_mtc("main", "MTC, 8 groups, AquaMaps mean (main)")),
  data.frame(section = "B. MTC, composition",
             bind_rows(pick_mtc("no_hilsa", "MTC without hilsa (7 groups)"),
                       pick_mtc("all9", "MTC with 'Other marine fish' (9 groups)"),
                       logo_tr %>% filter(dropped == "Hilsa + Bombay duck") %>%
                         transmute(series = "MTC without hilsa and Bombay duck (6 groups)",
                                   n_years = 23L, sen_per_decade, ci_low, ci_high, mk_p))),
  data.frame(section = "C. MTC, temperature source",
             bind_rows(trend_row("MTC, AquaMaps minimum preferred temperature", edge$MTC_min),
                       trend_row("MTC, AquaMaps maximum preferred temperature", edge$MTC_max),
                       src_tr %>% filter(grepl("Indian", temperature_source)) %>%
                         transmute(series = "MTC, northern Indian Ocean thermal niche",
                                   n_years = 23L, sen_per_decade, ci_low, ci_high, mk_p))),
  data.frame(section = "D. MTC, period",
             per_tr %>% filter(!grepl("^Full", period)) %>%
               transmute(series = paste("MTC,", period), n_years,
                         sen_per_decade, ci_low, ci_high, mk_p)),
  data.frame(section = "E. Environment and other indicators",
             bind_rows(sst_tr %>% transmute(series = "SST, Bangladesh shelf (degrees C)",
                                            n_years = 23L, sen_per_decade, ci_low, ci_high, mk_p),
                       trend_row("Mean trophic level (MTL)", ind$MTL),
                       trend_row("Mean maximum length (MML, cm)", ind$MML),
                       trend_row("Mean vulnerability (MVC, 0-100)", ind$MVC),
                       trend_row("Hilsa share of catch (%)", ind$hilsa_share_pct),
                       trend_row("Industrial share of marine catch (%)", ind$industrial_share_pct))),
  data.frame(section = "F. MTC before and after the 2012-13 step",
             read.csv("outputs/tables/step_segments.csv") %>%
               transmute(series = paste0("MTC ", ifelse(mtc_version == "main",
                                                        "(main)", "(without hilsa)"),
                                         ", ", period),
                         n_years, sen_per_decade, ci_low, ci_high, mk_p))
)

write.csv(table2, "outputs/tables/table2_trends.csv", row.names = FALSE)
cat("\n--- TABLE 2: trend tests (Sen's slope per decade, 95% CI, Mann-Kendall p) ---\n")
print(as.data.frame(table2 %>% select(-section)))

# ---- 4. Table 3: yearbook data audit --------------------------
audit <- read.csv("data/raw/yearbook_audit.csv")
eight <- c("Hilsa", "Bombay duck", "Indian salmon", "Pomfret", "Jew fish",
           "Sea catfish", "Shark, skate and ray", "Shrimp/prawn")

# national catch of the 8 identified groups, to express the
# industrial part of it as a percentage
eight_total <- read.csv("data/processed/marine_catch_long.csv") %>%
  filter(group_comparable %in% eight) %>%
  group_by(fiscal_year) %>%
  summarise(eight_t = sum(marine_t), .groups = "drop")

ind_eight <- audit %>%
  filter(block == "catch_industrial_trawl") %>%
  group_by(fiscal_year) %>%
  summarise(`Industrial catch, all groups (t)` = sum(value),
            `Industrial catch, 8 identified groups (t)` = sum(value[item %in% eight]),
            .groups = "drop") %>%
  left_join(eight_total, by = "fiscal_year") %>%
  mutate(`Industrial share of the 8-group catch (%)` =
           round(100 * `Industrial catch, 8 identified groups (t)` / eight_t, 1)) %>%
  select(-eight_t) %>%
  pivot_longer(-fiscal_year, names_to = "item", values_to = "value")

effort_labels <- c(shrimp_trawlers = "Shrimp trawlers (no.)",
                   fish_trawlers = "Fish trawlers (no.)",
                   mechanized_boats = "Mechanized boats (no.)",
                   non_mechanized_boats = "Non-mechanized boats (no.)",
                   gill_nets = "Gill nets (units)",
                   set_bag_nets = "Set bag nets (units)",
                   long_lines = "Long lines (units)",
                   trammel_nets = "Trammel nets (units)")

table3 <- bind_rows(
  audit %>% filter(block == "effort", item %in% names(effort_labels)) %>%
    mutate(item = effort_labels[item]) %>% select(fiscal_year, item, value),
  audit %>% filter(block == "catch_mechanized_gill_net",
                   item %in% c("Sea catfish", "Pomfret", "Other marine fish")) %>%
    mutate(item = paste0("Mechanized gill net: ", item, " (t)")) %>%
    select(fiscal_year, item, value),
  ind_eight
) %>%
  pivot_wider(names_from = fiscal_year, values_from = value)

write.csv(table3, "outputs/tables/table3_data_audit.csv", row.names = FALSE)
cat("\n--- TABLE 3: yearbook data audit, 2011-12 to 2013-14 ---\n")
print(as.data.frame(table3))
rev10 <- audit %>% filter(block == "sector_revision")
cat("\nNote: industrial catch for 2010-11 is", rev10$value[1], "t in Table 36 but",
    rev10$value[2], "t in Table 37 of the same 2011-12 yearbook.\n")

cat("\nDone. Saved table1_groups.csv, table2_trends.csv and table3_data_audit.csv",
    "in outputs/tables/\n")
