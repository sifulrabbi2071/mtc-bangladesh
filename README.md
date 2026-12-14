# Mean temperature of the catch in Bangladesh marine fisheries, 2002–2025

Code and data for the manuscript:

> Rabbi, M.S.I., Parven, A. *Is the catch warming at the tropical edge? Mean temperature of the catch in Bangladesh marine fisheries, 2002–2025.* Submitted to *Regional Studies in Marine Science*.

The R scripts in this repository (and one Python script for the workflow diagram, Fig. 1) reproduce every table and figure in the manuscript and its Supplementary Material from the input data. Version 1.1.0 adds the analyses of the journal revision (scripts 16–23).

## Abstract

The mean temperature of the catch (MTC) is widely used to detect warming effects on fisheries, but its reliability in coarsely reported tropical fisheries is poorly known. We calculated the MTC of the Bangladesh marine catch for 2002–03 to 2024–25 from national statistics for eight species groups, using whole-range (AquaMaps) and regional (northern Indian Ocean) thermal preferences. We tested for trends and breaks, audited the yearbooks, simulated power and compared the series with Food and Agriculture Organization and Sea Around Us data. Shelf sea surface temperature rose by 0.11 °C per decade, whereas the AquaMaps-based MTC fell by 0.28 °C per decade. The decline occurred mainly in two breaks, after 2011–12 and 2014–15; the first coincided with unexplained yearbook changes. The decline depended jointly on hilsa and Bombay duck, whose whole-range preferences, 3–7 °C below their regional values, inflated its size in °C. Regional preferences of the groups spanned only 0.28 °C, within their sampling uncertainty. With both breaks modeled, the remaining trend was +0.02 °C per decade (95% confidence interval −0.10 to +0.15), including the shelf warming rate. In simulations with both breaks, a conventional trend test never detected rises of 0.11 and 0.19 °C per decade, and a model given the true break dates detected them in 49% and 88% of series. Both international databases showed the same sea catfish fall, offering no independent check. These group-level statistics therefore provide neither a robust test of a warming-related shift in catch composition nor evidence that no biological response occurred.

## Repository structure

```
mtc-bangladesh/
├── mtc-bangladesh.Rproj      RStudio project file (open this first)
├── scripts/                  R scripts 00–23 (run in numerical order) and fig1_workflow.py
├── data/
│   ├── raw/                  input data (see "Data sources" below)
│   └── processed/            intermediate files created by the scripts
└── outputs/
    ├── tables/               all tables produced by the scripts
    └── figures/paper/        publication figures (PDF and PNG)
```

| Script | Purpose |
|---|---|
| 01_explore_marine.R | National marine catch by species group; comparable groups |
| 02_species_traits.R | Species traits from FishBase/SeaLifeBase (rfishbase) |
| 03_mtc.R | Mean temperature of the catch (MTC) and mean trophic level |
| 04_robustness_groups.R | Leave-one-group-out analysis, decomposition, step models |
| 05_regional_niche.R | Regional thermal niche from OBIS/GBIF records and HadISST |
| 06_sst_link.R | Shelf SST and its relationship with the MTC |
| 07_fishing_signal.R | Fishing-related indicators (MML, MVC, shares) |
| 08_paper_tables.R | Tables 1–3 of the manuscript |
| 09_paper_figures.R | Figures 2–4 and supplementary figures S2–S3 |
| 10_species_uncertainty.R | Monte Carlo analysis of representative species |
| 11_power_simulation.R | Power simulation of the original submission (superseded by script 17) |
| 12_independent_data.R | Comparison with FAO FishStat and Sea Around Us |
| 13_paper_figures_robustness.R | Figure 7 and supplementary figure S1 |
| 14_revision_analyses.R | Break-point, autocorrelation-corrected and sensitivity analyses |
| 15_second_review.R | Regional-niche bootstrap, two-step model, decomposition from 2009–10 |
| 16_breaks_uncertainty.R | Remaining trend under 28 break configurations (model averaging), parametric bootstrap of break selection, error structures (REML) |
| 17_power_extended.R | Extended power simulation: two breaks, uncertain break dates, AR(1) noise, three tests, minimum detectable trend |
| 18_regional_niche_sensitivity.R | Regional niches for alternative spatial domains and seasons |
| 19_aggregation_bounds.R | Unidentified catch ("other marine fish") and changes in composition within groups |
| 20_database_harmonized.R | Sea Around Us harmonized with the national groups; assignment of calendar to fiscal years |
| 21_sst_map.R | Map of the SST cells and the Bangladesh EEZ (Fig. S4) |
| 22_revision_figures.R | Figures 5 and 6 |
| 23_species_presence.R | Evidence of presence in Bangladesh for the representative species |
| fig1_workflow.py | Figure 1 (workflow diagram; Python, matplotlib) |
| 00_run_all.R | Runs scripts 01–23 in order |

## How to reproduce the results

1. Install R (version 4.3 or later) and RStudio.
2. Open `mtc-bangladesh.Rproj` in RStudio. All paths are relative to the project folder.
3. Install the packages once:

   ```r
   install.packages(c("dplyr", "tidyr", "ggplot2", "readxl", "rfishbase", "trend", "nlme",
                      "strucchange", "modifiedmk", "fishstat", "scales", "jsonlite",
                      "sf", "maps", "mapdata"))
   ```

4. Run the whole analysis:

   ```r
   source("scripts/00_run_all.R")
   ```

An internet connection is needed because scripts 02 and 07 query FishBase and SeaLifeBase through rfishbase (data release 26.06). Random-number seeds are fixed, and a full run (about 1 hour, most of it for the power simulation of script 17) reproduces every file in `outputs/tables`. Fig. 1 is drawn with `python scripts/fig1_workflow.py` (requires matplotlib).

## Data sources

| File | Source |
|---|---|
| `data/raw/species_national.csv`, `sector_production.csv` | Fisheries Statistical Yearbooks of the Department of Fisheries, Bangladesh, compiled by Rabbi (2026), https://doi.org/10.5281/zenodo.23466909 |
| `data/raw/catch_data.xlsx` (sheet `group_species`) | Representative species of each catch group, with names checked against WoRMS and FishBase/SeaLifeBase (this study) |
| `data/raw/yearbook_audit.csv` | Transcribed from the Fisheries Statistical Yearbooks for 2011–12, 2012–13 and 2013–14 (Fisheries Resources Survey System, Department of Fisheries, Dhaka) |
| `data/raw/occurrences_io.csv` | Occurrence records from OBIS (https://obis.org) and GBIF (https://www.gbif.org), retrieved 24 October 2026 |
| `data/raw/hadisst_io_2010_2019.csv`, `hadisst_bd_2000_2025.csv` | HadISST sea surface temperature (Met Office Hadley Centre; Rayner et al., 2003), extracted through NOAA ERDDAP |
| `data/raw/sau_eez50_bangladesh.csv` | Sea Around Us catch reconstruction for the Bangladesh EEZ, data version 50.1 (https://www.seaaroundus.org), downloaded 2 November 2026 |
| FAO capture production | Retrieved by script 12 with the R package fishstat (version 2026.1.0.0) |
| `data/raw/bangladesh_eez_marineregions.geojson` | Bangladesh Exclusive Economic Zone (MRGID 8481), Maritime Boundaries Geodatabase version 12 (Flanders Marine Institute, 2023; https://www.marineregions.org; CC BY 4.0), downloaded 14 December 2026 |
| `data/raw/species_country_records.csv` | Country records for Bangladesh and importance to fisheries of the 27 representative species, from the FishBase and SeaLifeBase species and country tables (version 25.04), checked against the FishBase website on 14 December 2026 |

Third-party data are included only to make the analysis reproducible. They remain subject to the terms and citation requirements of their original providers; please cite the original sources when reusing them.

## License

The R code is released under the MIT License (see `LICENSE`). The derived tables and figures are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0). Third-party input data remain under the terms of their providers (see above).

## Citation

If you use this code or data, please cite the article (once published) and this repository (see `CITATION.cff`).

## Contact

Md Siful Islam Rabbi, Department of Fisheries and Marine Science, Noakhali Science and Technology University, Noakhali-3814, Bangladesh.
