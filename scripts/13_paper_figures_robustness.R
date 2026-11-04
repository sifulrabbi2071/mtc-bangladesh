# =============================================================
# 13_paper_figures_robustness.R
# MTC paper - publication versions of the figures from scripts
# 10-12, in the same style as 09_paper_figures.R.
#
#   Fig. 6  Power of the MTC analysis to detect a warming signal
#   Fig. 7  (a) MTC from national, FAO and Sea Around Us data
#           (b) Sea catfish catch in the three databases
#   Fig. S1 MTC trend under uncertainty in the representative
#           species (Monte Carlo)
# (Figure numbers follow the Regional Studies in Marine Science
#  version of the manuscript; PNG and PDF versions are saved.)
#
# Input : outputs/tables/power_simulation.csv
#         outputs/tables/independent_mtc_annual.csv
#         outputs/tables/species_mc_runs.csv
#         data/processed/marine_catch_long.csv
#         data/raw/sau_eez50_bangladesh.csv
# Output: outputs/figures/paper/Fig6, Fig7 and FigS1 (PNG and PDF)
#
# How to run: run scripts 10-12 first, then open this file and
# click "Source".
# =============================================================

# ---- 0. Packages and common style -----------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

out_dir <- "outputs/figures/paper"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

W_FULL <- 17 / 2.54
BLUE <- "#1b6ca8"; ORANGE <- "#e08214"; RED <- "#c0392b"; GREEN <- "#4d9221"; GREY <- "grey45"
SST_TREND <- 0.109

theme_paper <- theme_classic(base_size = 9) +
  theme(axis.text  = element_text(colour = "black"),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        axis.line  = element_line(colour = "black", linewidth = 0.3),
        legend.key.size = unit(0.35, "cm"),
        legend.title = element_text(size = 8),
        legend.text  = element_text(size = 7.5),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8, hjust = 0),
        plot.margin = margin(4, 6, 4, 4))

fy_labels <- function(x) paste0(x, "\u2013", substr(x + 1, 3, 4))
minus <- scales::label_number(style_negative = "minus")   # true minus sign on axes
x_fy <- scale_x_continuous(breaks = seq(2002, 2024, 4), labels = fy_labels,
                           limits = c(2002, 2024.3),
                           expand = expansion(mult = c(0.01, 0.02)))

# ---- Fig. 7: power analysis -----------------------------------
pw <- read.csv("outputs/tables/power_simulation.csv") %>%
  filter(true_scale == "AquaMaps") %>%
  select(break_2012, target_C_per_decade,
         `AquaMaps MTC|MK`           = power_AquaMaps_MTC,
         `Regional-niche MTC|MK`     = power_Regional_MTC,
         `AquaMaps MTC|ST`           = power_stepmodel_AquaMaps,
         `Regional-niche MTC|ST`     = power_stepmodel_Regional) %>%
  pivot_longer(-c(break_2012, target_C_per_decade), names_to = "k", values_to = "power") %>%
  separate(k, c("measured", "test"), sep = "\\|") %>%
  mutate(test = factor(ifelse(test == "MK", "Mann\u2013Kendall test", "Step + trend model"),
                       levels = c("Mann\u2013Kendall test", "Step + trend model"))) %>%
  mutate(panel = ifelse(break_2012, "b  Observed 2012\u201313 break added",
                        "a  No break"),
         panel = factor(panel, levels = c("a  No break",
                                          "b  Observed 2012\u201313 break added")))

fig7 <- ggplot(pw, aes(target_C_per_decade, power, colour = measured, linetype = test,
                       shape = measured)) +
  geom_hline(yintercept = 80, linetype = "dotted", colour = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = SST_TREND, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = c(BLUE, ORANGE), name = "Signal measured with") +
  scale_shape_manual(values = c(16, 17), name = "Signal measured with") +
  scale_linetype_manual(values = c("solid", "22"), name = "Test") +
  scale_x_continuous(breaks = c(0, 0.05, 0.10, 0.15, 0.20)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Simulated warming-driven trend in the MTC (\u00B0C per decade)",
       y = "Power (% of simulated series\nwith a significant increase)") +
  theme_paper + theme(legend.position = "bottom", legend.box = "vertical",
                      legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.05, "cm"))
ggsave(file.path(out_dir, "Fig6.png"), fig7, width = W_FULL, height = 3.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig6.pdf"), fig7, width = W_FULL, height = 3.6, device = cairo_pdf, bg = "white")

# ---- Fig. 8: national, FAO and Sea Around Us data --------------
mt <- read.csv("outputs/tables/independent_mtc_annual.csv") %>%
  group_by(series) %>% mutate(anom = MTC - mean(MTC)) %>% ungroup() %>%
  mutate(series = recode(series,
    "National, 8 groups (main)" = "National, 8 groups (main analysis)",
    "National, same 6 groups"   = "National, 6 groups reported by FAO",
    "FAO, 6 groups"             = "FAO FishStat, 6 groups",
    "SAU reported, species level" = "Sea Around Us, reported catch (species level)",
    "SAU reported + unreported, species level" = "Sea Around Us, total catch (species level)"))
lev8 <- c("National, 8 groups (main analysis)", "National, 6 groups reported by FAO",
          "FAO FishStat, 6 groups", "Sea Around Us, reported catch (species level)",
          "Sea Around Us, total catch (species level)")
mt$series <- factor(mt$series, levels = lev8)
col8 <- setNames(c(BLUE, "#6baed6", RED, GREEN, "grey55"), lev8)
lt8  <- setNames(c("solid", "solid", "22", "solid", "22"), lev8)

p8a <- ggplot(mt, aes(fy, anom, colour = series, linetype = series)) +
  geom_vline(xintercept = 2011.5, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_line(linewidth = 0.55) + geom_point(size = 1, show.legend = FALSE) +
  scale_colour_manual(values = col8, name = NULL) +
  scale_linetype_manual(values = lt8, name = NULL) +
  x_fy + scale_y_continuous(labels = minus) + labs(x = NULL, y = "MTC anomaly (\u00B0C)", tag = "a") +
  guides(colour = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) +
  theme_paper + theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))

# Sea catfish in the three databases (FAO year Y = fiscal year Y-1 to Y)
fy_dof <- read.csv("data/processed/marine_catch_long.csv") %>%
  filter(group_comparable == "Sea catfish") %>%
  group_by(fy = year) %>% summarise(t = sum(marine_t), .groups = "drop") %>%
  mutate(source = "National statistics")
bgd <- fishstat::country$country[fishstat::country$iso3 == "BGD"]
fy_fao <- fishstat::capture %>%
  filter(country == bgd, area == 57, measure == "Q_tlw", species == "CAX", year >= 2003) %>%
  group_by(fy = year - 1) %>% summarise(t = sum(value), .groups = "drop") %>%
  mutate(source = "FAO FishStat")
fy_sau <- read.csv("data/raw/sau_eez50_bangladesh.csv") %>%
  filter(scientific_name == "Ariidae", reporting_status == "Reported", year >= 2003) %>%
  group_by(fy = year - 1) %>% summarise(t = sum(tonnes), .groups = "drop") %>%
  mutate(source = "Sea Around Us (reported)")
cf <- bind_rows(fy_dof, fy_fao, fy_sau) %>%
  mutate(source = factor(source, levels = c("National statistics", "FAO FishStat",
                                            "Sea Around Us (reported)")))

p8b <- ggplot(cf, aes(fy, t / 1000, colour = source, shape = source)) +
  geom_vline(xintercept = 2011.5, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.5, stroke = 0.6) +
  scale_colour_manual(values = c(BLUE, RED, GREEN), name = NULL) +
  scale_shape_manual(values = c(16, 1, 2), name = NULL) +
  x_fy + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Fiscal year", y = "Sea catfish catch (thousand t)", tag = "b") +
  theme_paper + theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))

draw8 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = c(1.2, 1))))
  print(p8a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p8b, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
}
png(file.path(out_dir, "Fig7.png"), width = W_FULL, height = 6.4, units = "in",
    res = 300, bg = "white", type = "cairo")
draw8(); invisible(dev.off())
cairo_pdf(file.path(out_dir, "Fig7.pdf"), width = W_FULL, height = 6.4, bg = "white")
draw8(); invisible(dev.off())

# ---- Fig. S1: Monte Carlo species uncertainty -----------------
runs <- read.csv("outputs/tables/species_mc_runs.csv")
lab_s <- c(A = "a  AquaMaps: random species and weights",
           B = "b  As (a) + temperature error, SD 0.5 \u00B0C",
           C = "c  As (a) + temperature error, SD 1 \u00B0C",
           D = "d  As (a) + temperature error, SD 2 \u00B0C",
           E = "e  Regional niche: random species and weights")
runs$panel <- factor(lab_s[substr(runs$scenario, 1, 1)], levels = lab_s)
obs <- data.frame(panel = factor(lab_s, levels = lab_s),
                  obs = c(rep(-0.276, 4), -0.011))   # published values (Table 3)

figS2 <- ggplot(runs, aes(sen_per_decade)) +
  geom_histogram(bins = 70, fill = BLUE, colour = NA) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.3) +
  geom_vline(data = obs, aes(xintercept = obs), colour = RED, linetype = "dashed", linewidth = 0.5) +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_x_continuous(labels = minus) +
  labs(x = "Sen's slope of the MTC (\u00B0C per decade)", y = "Number of runs") +
  theme_paper
ggsave(file.path(out_dir, "FigS1.png"), figS2, width = W_FULL, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "FigS1.pdf"), figS2, width = W_FULL, height = 7.2, device = cairo_pdf, bg = "white")

cat("Done. Saved Fig6, Fig7 and FigS1 (PNG and PDF) in", out_dir, "\n")
