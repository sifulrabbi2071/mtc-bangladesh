# =============================================================
# 20_database_harmonized.R
# MTC paper - Step 20 (journal revision, Reviewer 1, comment 6):
# harmonized comparison of the national, FAO and Sea Around Us
# (SAU) series, and the effect of the year assignment.
#
#   1. Harmonized SAU comparison. The SAU taxa are assigned to the
#      eight national groups. The SAU MTC is then calculated in
#      four ways over the same years (2002-03 to 2018-19):
#        (a) group level: every taxon gets the AquaMaps value of its
#            national group (as in the national analysis);
#        (b) mixed: taxa identified to species get their own
#            AquaMaps value, higher taxa get the group value;
#        (c) species level, eight groups only: species-level taxa
#            of the eight groups only;
#        (d) species level, all taxa (as in the original analysis).
#      (a) and (b) use exactly the same catch, so any difference
#      between them is caused only by taxonomic aggregation.
#      The national eight-group MTC is given for the same years.
#   2. Year assignment. FAO and SAU report calendar years and the
#      national statistics July-June fiscal years. The main analysis
#      assigns calendar year Y to the fiscal year ending in June of
#      Y. The alternative assigns it to the fiscal year starting in
#      July of Y. For both, the agreement of the totals with the
#      national statistics and the trend and break tests are shown.
#
# Input : data/raw/sau_eez50_bangladesh.csv
#         data/processed/sau_species_traits.csv (from script 12)
#         data/processed/marine_catch_long.csv, group_traits.csv
#         FAO FishStat capture data (R package 'fishstat')
# Output: outputs/tables/rev3_sau_taxa_groups.csv
#         outputs/tables/rev3_sau_harmonized.csv
#         outputs/tables/rev3_year_alignment.csv
#
# How to run: open the project in RStudio, open this file, then
# click "Source". Run script 12 first.
# =============================================================

# ---- 0. Packages and settings --------------------------------
library(dplyr)
library(tidyr)
library(trend)
library(fishstat)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
OTHER <- "Other marine fish incl. sardine, tuna"
fy_label <- function(y) paste0(y, "-", substr(y + 1, 3, 4))

# ---- 1. Data --------------------------------------------------
dof <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(fy = year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop")
gT <- read.csv("data/processed/group_traits.csv") %>% select(group, T_group = temp_mean_C)
sau_raw <- read.csv("data/raw/sau_eez50_bangladesh.csv")
sau_tr  <- read.csv("data/processed/sau_species_traits.csv") %>% select(scientific_name, T_species = temp_C)

# ---- 2. SAU taxa assigned to the national groups --------------
# Assignment by taxon. Taxa not listed belong to none of the eight
# groups. In the SAU reported layer, the national shrimp/prawn catch
# appears mainly as "Miscellaneous marine crustaceans" and Acetes
# (from 2007-08 their sum with the penaeid taxa is within 2% of the
# national shrimp/prawn catch), so these taxa are assigned to
# shrimp/prawn. A sensitivity variant keeps only the penaeid taxa.
sharks <- c("Elasmobranchii", "Batoidea", "Prionace glauca", "Isurus", "Isurus oxyrinchus",
            "Alopias", "Alopias vulpinus", "Alopias pelagicus", "Mobula birostris",
            "Carcharhinus obscurus", "Carcharhinus falciformis", "Carcharhinus longimanus",
            "Carcharhinus limbatus")
shrimp <- c("Penaeidae", "Penaeus", "Penaeus monodon", "Penaeus semisulcatus", "Penaeus japonicus",
            "Penaeus merguiensis", "Penaeus indicus", "Metapenaeus", "Metapenaeus tenuipes",
            "Metapenaeus brevicornis", "Metapenaeus monoceros", "Parapenaeopsis stylifera",
            "Ganjampenaeopsis uncta")
shrimp_other <- c("Acetes", "Sergestidae", "Miscellaneous marine crustaceans", "Decapoda")
taxon_group <- bind_rows(
  data.frame(scientific_name = c("Tenualosa ilisha", "Tenualosa toli"), group = "Hilsa"),
  data.frame(scientific_name = "Harpadon nehereus", group = "Bombay duck"),
  data.frame(scientific_name = c("Pampus argenteus", "Pampus chinensis", "Parastromateus niger"), group = "Pomfret"),
  data.frame(scientific_name = c("Polynemidae", "Leptomelanosoma indicum", "Eleutheronema tetradactylum",
                                 "Polynemus paradiseus"), group = "Indian salmon"),
  data.frame(scientific_name = c("Sciaenidae", "Pterotolithus maculatus"), group = "Jew fish"),
  data.frame(scientific_name = "Ariidae", group = "Sea catfish"),
  data.frame(scientific_name = sharks, group = "Shark, skate and ray"),
  data.frame(scientific_name = c(shrimp, shrimp_other), group = "Shrimp/prawn"))

sau <- sau_raw %>% mutate(fy = year - 1) %>% filter(fy >= 2002) %>%
  left_join(taxon_group, by = "scientific_name") %>%
  left_join(sau_tr, by = "scientific_name") %>%
  mutate(species_level = grepl("^[A-Z][a-z]+ [a-z]+$", scientific_name))

# Check of the shrimp/prawn assignment against the national catch
shr <- sau %>% filter(reporting_status == "Reported", group == "Shrimp/prawn") %>%
  group_by(fy) %>% summarise(sau_t = sum(tonnes)) %>%
  inner_join(dof %>% filter(group == "Shrimp/prawn") %>% select(fy, national_t = catch_t), by = "fy") %>%
  mutate(diff_pct = 100 * (sau_t / national_t - 1))
cat("\n--- CHECK 0: shrimp/prawn, SAU reported (assigned taxa) vs national ---\n")
print(as.data.frame(shr %>% mutate(across(where(is.numeric), ~ round(.x, 1)))))

# Which taxa went to which group, and how much catch is at species level
tax_tab <- sau %>% filter(reporting_status == "Reported", !is.na(group)) %>%
  group_by(group, scientific_name, species_level) %>%
  summarise(catch_t = sum(tonnes), has_T = any(!is.na(T_species)), .groups = "drop") %>%
  group_by(group) %>% mutate(pct_of_group = 100 * catch_t / sum(catch_t)) %>% ungroup() %>%
  arrange(group, desc(catch_t))
write.csv(tax_tab %>% mutate(across(where(is.numeric), ~ round(.x, 2))),
          "outputs/tables/rev3_sau_taxa_groups.csv", row.names = FALSE)
cov_tab <- sau %>% filter(reporting_status == "Reported") %>%
  summarise(pct_in_8_groups = 100 * sum(tonnes[!is.na(group)]) / sum(tonnes),
            pct_species_level_with_T = 100 * sum(tonnes[!is.na(T_species)]) / sum(tonnes),
            pct_8_groups_species_level_with_T = 100 * sum(tonnes[!is.na(group) & !is.na(T_species)]) /
                                                sum(tonnes[!is.na(group)]))
cat("\n--- CHECK 1: coverage of the SAU reported catch (%) ---\n"); print(round(cov_tab, 1))
cat("\nShare of each group's SAU catch reported at species level (%):\n")
print(as.data.frame(tax_tab %>% group_by(group) %>%
        summarise(pct_species_level = round(sum(pct_of_group[species_level]), 1))))

# ---- 3. MTC variants -------------------------------------------
test_series <- function(fy, m) {
  s <- sens.slope(m); pt <- pettitt.test(m)
  data.frame(first = fy_label(min(fy)), last = fy_label(max(fy)), n_years = length(m),
             sen_per_decade = 10 * unname(s$estimates),
             ci_low = 10 * s$conf.int[1], ci_high = 10 * s$conf.int[2], mk_p = mk.test(m)$p.value,
             pettitt_after = fy_label(fy[pt$estimate[1]]), pettitt_p = pt$p.value,
             delta_aic_trend_minus_step = AIC(lm(m ~ fy)) - AIC(lm(m ~ as.numeric(fy >= 2012))))
}
mtc_sau <- function(d, temp_col) {
  d %>% filter(!is.na(.data[[temp_col]])) %>% group_by(fy) %>%
    summarise(MTC = sum(.data[[temp_col]] * tonnes) / sum(tonnes), .groups = "drop") %>% arrange(fy)
}
variants <- function(layer_label, d) {
  d8 <- d %>% filter(!is.na(group)) %>% left_join(gT, by = "group") %>%
    mutate(T_mixed = ifelse(!is.na(T_species), T_species, T_group))
  v <- list(
    `(a) Group level, eight groups`               = mtc_sau(d8, "T_group"),
    `(b) Species where identified, else group`    = mtc_sau(d8, "T_mixed"),
    `(c) Species level only, eight groups`        = mtc_sau(d8 %>% filter(!is.na(T_species)), "T_species"),
    `(d) Species level, all taxa`                 = mtc_sau(d, "T_species"))
  bind_rows(lapply(names(v), function(nm) cbind(data = layer_label, variant = nm,
                                                 test_series(v[[nm]]$fy, v[[nm]]$MTC))))
}
rep_only <- sau %>% filter(reporting_status == "Reported")
penaeid_only <- rep_only %>% mutate(group = ifelse(scientific_name %in% shrimp_other, NA, group))
nat <- dof %>% filter(group != OTHER, fy %in% 2002:2018) %>% inner_join(gT, by = "group") %>%
  group_by(fy) %>% summarise(MTC = sum(T_group * catch_t) / sum(catch_t)) %>% arrange(fy)
harm <- bind_rows(
  variants("SAU reported", rep_only),
  variants("SAU reported + unreported", sau),
  variants("SAU reported, shrimp/prawn = penaeid taxa only", penaeid_only),
  cbind(data = "National statistics", variant = "Group level, eight groups", test_series(nat$fy, nat$MTC)))
write.csv(harm %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_sau_harmonized.csv", row.names = FALSE)
cat("\n--- CHECK 2: harmonized comparison, 2002-03 to 2018-19 ---\n")
print(as.data.frame(harm %>% select(data, variant, sen_per_decade, ci_low, ci_high, mk_p, pettitt_after, pettitt_p) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- 4. Year assignment ----------------------------------------
fs_country <- fishstat::country
bgd <- fs_country$country[fs_country$iso3 == "BGD"]
fao_raw <- fishstat::capture %>% filter(country == bgd, area == 57, measure == "Q_tlw")
dof_tot <- dof %>% group_by(fy) %>% summarise(national_t = sum(catch_t))
fao_map <- c(HIL = "Hilsa", BUC = "Bombay duck", CRU = "Shrimp/prawn",
             CAX = "Sea catfish", OYD = "Indian salmon", SKX = "Shark, skate and ray")
six <- unname(fao_map)

align <- bind_rows(lapply(c(-1, 0), function(shift) {
  lab <- if (shift == -1) "Calendar year Y = fiscal year ending June Y (main)" else
                          "Calendar year Y = fiscal year starting July Y (alternative)"
  fao <- fao_raw %>% mutate(fy = year + shift)
  sauy <- sau_raw %>% filter(reporting_status == "Reported") %>% mutate(fy = year + shift)
  tot <- dof_tot %>%
    left_join(fao %>% group_by(fy) %>% summarise(fao_t = sum(value)), by = "fy") %>%
    left_join(sauy %>% group_by(fy) %>% summarise(sau_t = sum(tonnes)), by = "fy") %>%
    filter(fy >= 2007, !is.na(fao_t))
  # sea catfish, the group in which the 2012-13 break appears
  cf <- dof %>% filter(group == "Sea catfish") %>% select(fy, nat = catch_t) %>%
    left_join(fao %>% filter(species == "CAX") %>% group_by(fy) %>% summarise(fao = sum(value)), by = "fy") %>%
    filter(fy >= 2007, !is.na(fao))
  # FAO six-group MTC under this assignment
  f6 <- fao %>% filter(species %in% names(fao_map), fy >= 2007) %>%
    mutate(group = fao_map[species]) %>% group_by(fy, group) %>% summarise(t = sum(value), .groups = "drop") %>%
    inner_join(gT, by = "group") %>% group_by(fy) %>%
    summarise(MTC = sum(T_group * t) / sum(t)) %>% arrange(fy) %>% filter(fy <= max(dof$fy))
  data.frame(assignment = lab,
             median_abs_diff_total_FAO_pct = median(abs(100 * (tot$fao_t / tot$national_t - 1))),
             median_abs_diff_total_SAU_pct = median(abs(100 * (tot$sau_t / tot$national_t - 1)), na.rm = TRUE),
             median_abs_diff_seacatfish_FAO_pct = median(abs(100 * (cf$fao / cf$nat - 1))),
             cbind(series = "FAO, 6 groups", test_series(f6$fy, f6$MTC)))
}))
write.csv(align %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
          "outputs/tables/rev3_year_alignment.csv", row.names = FALSE)
cat("\n--- CHECK 3: year assignment ---\n")
print(as.data.frame(align %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
