# =============================================================
# 00_run_all.R
# MTC paper - run the whole analysis from start to finish.
#
# Runs scripts 01 to 23 in order. Fig. 1 (workflow diagram) is drawn
# separately with Python: python scripts/fig1_workflow.py Use it to check that everything
# still works after a change, or to rebuild every table and figure
# for the final version of the paper.
#
# Needs internet for 02, 07 and 12 (FishBase / SeaLifeBase), and
# once for 12 to install the 'fishstat' package (FAO data).
# Needs these files in data/raw/ (supplied or downloaded once):
#   species_national.csv, sector_production.csv, catch_data.xlsx (representative species),
#   hadisst_io_2010_2019.csv, occurrences_io.csv,
#   hadisst_bd_2000_2025.csv, yearbook_audit.csv,
#   sau_eez50_bangladesh.csv, bangladesh_eez_marineregions.geojson,
#   species_country_records.csv
#
# How to run: open the project in RStudio (double-click the .Rproj
# file), open this file, then press Ctrl + Shift + Enter (or click
# "Source"). All paths are relative to the project folder.
# =============================================================

scripts <- c("01_explore_marine.R",
             "02_species_traits.R",
             "03_mtc.R",
             "04_robustness_groups.R",
             "05_regional_niche.R",
             "06_sst_link.R",
             "07_fishing_signal.R",
             "08_paper_tables.R",
             "09_paper_figures.R",
             "10_species_uncertainty.R",
             "11_power_simulation.R",
             "12_independent_data.R",
             "13_paper_figures_robustness.R",
             "14_revision_analyses.R",
             "15_second_review.R",
             # added in the journal revision
             "16_breaks_uncertainty.R",
             "17_power_extended.R",
             "18_regional_niche_sensitivity.R",
             "19_aggregation_bounds.R",
             "20_database_harmonized.R",
             "21_sst_map.R",
             "22_revision_figures.R",
             "23_species_presence.R")

for (s in scripts) {
  cat("\n\n==============================\n Running", s,
      "\n==============================\n")
  # local = new.env() keeps each script's objects separate
  source(file.path("scripts", s), local = new.env())
}

cat("\n\nALL DONE. Tables are in outputs/tables/, figures in outputs/figures/.\n")
writeLines(capture.output(sessionInfo()), "outputs/session_info.txt")
cat("R and package versions saved to outputs/session_info.txt\n")
