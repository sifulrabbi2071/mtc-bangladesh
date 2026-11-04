# Mean temperature of the catch in Bangladesh marine fisheries, 2002–2025

Code and data for the manuscript:

> Rabbi, M.S.I., Parven, A. *Is the catch warming at the tropical edge? Mean temperature of the catch in Bangladesh marine fisheries, 2002–2025.* Submitted to *Regional Studies in Marine Science*.

The R scripts in this repository reproduce every table and figure in the manuscript and its Supplementary Material from the input data.

## Abstract

The mean temperature of the catch (MTC) is widely used to detect ocean-warming effects on fisheries, but its reliability in tropical fisheries with coarse catch statistics is poorly known. We calculated the MTC of the Bangladesh marine catch for 2002–03 to 2024–25 from national statistics for eight species groups, using whole-range (AquaMaps) and regional (northern Indian Ocean) thermal preferences. We tested for trends and breaks, audited the yearbooks, simulated power and compared the series with Food and Agriculture Organization (FAO) and Sea Around Us data. Shelf sea surface temperature rose by 0.11 °C per decade, whereas the AquaMaps-based MTC fell by 0.28 °C per decade. The decline occurred mainly in two breaks, after 2011–12 and 2014–15; the first coincided with simultaneous falls in several warm-water groups and unexplained changes in the yearbooks. The decline depended jointly on hilsa and Bombay duck, whose whole-range preferences, 3–7 °C below their regional values, inflated its size in °C. Regional preferences differed among groups by only 0.28 °C, less than their sampling uncertainty, and could not rank the groups reliably. With both breaks allowed for, no trend remained, but its confidence interval included rises at the rate of shelf warming, and with the breaks present a conventional trend test would have missed even a strong warming signal. Both international databases contained the same fall in sea catfish catch and the same low MTC in 2012–13, offering no independent check. Group-level catch statistics therefore cannot provide an informative test of warming in this fishery.

## Repository structure

```
mtc-bangladesh/
├── mtc-bangladesh.Rproj      RStudio project file (open this first)
├── scripts/                  R scripts 00–15 (run in numerical order)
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
| 09_paper_figures.R | Figures 2–5 and supplementary figures S2–S3 |
| 10_species_uncertainty.R | Monte Carlo analysis of representative species |
| 11_power_simulation.R | Power simulation |
| 12_independent_data.R | Comparison with FAO FishStat and Sea Around Us |
| 13_paper_figures_robustness.R | Figures 6–7 and supplementary figure S1 |
| 14_revision_analyses.R | Break-point, autocorrelation-corrected and sensitivity analyses |
| 15_second_review.R | Regional-niche bootstrap, two-step model, decomposition from 2009–10 |
| 00_run_all.R | Runs scripts 01–15 in order |

## How to reproduce the results

1. Install R (version 4.3 or later) and RStudio.
2. Open `mtc-bangladesh.Rproj` in RStudio. All paths are relative to the project folder.
3. Install the packages once:

   ```r
   install.packages(c("dplyr", "tidyr", "ggplot2", "readxl", "rfishbase", "trend", "nlme",
                      "strucchange", "modifiedmk", "fishstat", "scales", "jsonlite"))
   ```

4. Run the whole analysis:

   ```r
   source("scripts/00_run_all.R")
   ```

An internet connection is needed because scripts 02 and 07 query FishBase and SeaLifeBase through rfishbase (data release 26.06). Random-number seeds are fixed, and a full run (about 5–10 minutes) reproduces every file in `outputs/tables` exactly.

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

Third-party data are included only to make the analysis reproducible. They remain subject to the terms and citation requirements of their original providers; please cite the original sources when reusing them.

## License

The R code is released under the MIT License (see `LICENSE`). The derived tables and figures are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0). Third-party input data remain under the terms of their providers (see above).

## Citation

If you use this code or data, please cite the article (once published) and this repository (see `CITATION.cff`).

## Contact

Md Siful Islam Rabbi, Department of Fisheries and Marine Science, Noakhali Science and Technology University, Noakhali-3814, Bangladesh.
