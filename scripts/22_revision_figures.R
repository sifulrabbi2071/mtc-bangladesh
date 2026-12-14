# =============================================================
# 22_revision_figures.R
# MTC paper - Step 22 (journal revision): figures that changed in
# the revision.
#   Fig. 5  new panel (b): regional niche of each group with its 95%
#           bootstrap interval (Reviewer 1, minor comment 3). Drawn
#           here because it needs the bootstrap of script 15.
#   Fig. 6  power analysis redrawn from the extended simulation of
#           script 17 (Reviewer 1, comment 5).
#   Fig. S4 (map of the SST cells and the EEZ) is drawn by script 21,
#   and Fig. 1 (workflow diagram) by scripts/fig1_workflow.py.
#
# Input : outputs/tables/rev2_tio_group_ci.csv, rev3_power_extended.csv
#         data/processed/species_traits_regional.csv,
#         marine_catch_long.csv
# Output: outputs/figures/paper/Fig5 and Fig6 (PNG and PDF)
#
# How to run: open the project in RStudio, open this file, then
# click "Source". Run scripts 09, 15 and 17 first.
# =============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

out_dir <- "outputs/figures/paper"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

W_FULL <- 17 / 2.54           # 17 cm in inches
BLUE   <- "#1b6ca8"; RED <- "#c0392b"; GREY <- "grey45"
DEG    <- "\u00B0C"
other  <- "Other marine fish incl. sardine, tuna"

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

# labels for the two documented breaks in the national statistics
break_labels <- function(y) list(
  annotate("text", x = 2008, y = y, label = "Reclassification", hjust = -0.06, vjust = 1,
           size = 2.3, colour = "grey30"),
  annotate("text", x = 2024, y = y, label = "New source", hjust = 1.06, vjust = 1,
           size = 2.3, colour = "grey30"))
x_fy <- scale_x_continuous(breaks = seq(2002, 2024, 4), labels = fy_labels,
                           expand = expansion(mult = c(0.01, 0.02)))

save_fig <- function(p, name, h) {
  ggsave(file.path(out_dir, name), p, width = W_FULL, height = h,
         dpi = 300, bg = "white")
  # vector version for the journal (PDF with embedded fonts)
  ggsave(file.path(out_dir, sub("\\.png$", ".pdf", name)), p, width = W_FULL, height = h,
         device = cairo_pdf, bg = "white")
}

# ---- Fig. 2: marine catch by species group ---------------------
catch <- read.csv("data/processed/marine_catch_long.csv") %>%
  group_by(year, group = group_comparable) %>%
  summarise(catch_t = sum(marine_t), .groups = "drop") %>%
  mutate(group = ifelse(group == other, "Other marine fish (incl. sardine, tuna)", group))

# ---- Fig. 5: thermal niche sources (revised: panel b added) -------
reg <- read.csv("data/processed/species_traits_regional.csv")
# panel a: difference between the two sources for every species
# (regional niche minus AquaMaps; positive = AquaMaps value is cooler)
d5 <- reg %>%
  mutate(in_main = ifelse(grepl("^Other", group), "Other marine fish (sensitivity only)",
                          "Main analysis (8 groups)"),
         species = reorder(species, difference_C))
p5a <- ggplot(d5, aes(difference_C, species)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = difference_C, yend = species), colour = "grey75", linewidth = 0.3) +
  geom_point(aes(size = n_cells_io, fill = in_main), shape = 21, colour = "white") +
  scale_fill_manual(values = c(BLUE, "grey55"), name = NULL) +
  scale_size_continuous(range = c(1.2, 3.6), breaks = c(25, 50, 100), name = "Occupied 1\u00B0 cells") +
  scale_x_continuous(labels = minus) +
  labs(x = paste0("Regional niche \u2212 AquaMaps (", DEG, ")"), y = NULL, tag = "a") +
  guides(fill = guide_legend(ncol = 1, order = 1), size = guide_legend(nrow = 1, order = 2)) +
  theme_paper + theme(axis.text.y = element_text(face = "italic", size = 6.3),
                      legend.position = "bottom", legend.box = "vertical",
                      legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.02, "cm"),
                      plot.tag = element_text(face = "bold", size = 10))

traits <- read.csv("data/processed/species_traits.csv")
gt <- reg %>% group_by(group) %>%
  summarise(T_aq = mean(temp_aquamaps_C), T_io = mean(temp_io_mean_C), .groups = "drop")
src_groups <- unique(catch$group[catch$group != "Other marine fish (incl. sardine, tuna)"])
src <- catch %>% filter(group != "Other marine fish (incl. sardine, tuna)") %>%
  left_join(gt, by = "group") %>%
  group_by(year) %>%
  summarise(`AquaMaps (whole range)` = sum(T_aq * catch_t) / sum(catch_t),
            `Regional niche` = sum(T_io * catch_t) / sum(catch_t), .groups = "drop") %>%
  pivot_longer(-year, names_to = "source", values_to = "MTC") %>%
  group_by(source) %>% mutate(anom = MTC - mean(MTC)) %>% ungroup()
# panel c: anomalies standardized by the range of group preferences on each scale
rng <- c(`AquaMaps (whole range)` = diff(range(gt$T_aq[gt$group %in% unique(src_groups)])),
         `Regional niche` = diff(range(gt$T_io[gt$group %in% unique(src_groups)])))
src <- src %>% mutate(std_anom = 100 * anom / rng[source])
cat("Group ranges used for Fig. 5c:", round(rng, 3), "\n")

# panel b: regional niche of each group with its 95% bootstrap interval
# (2,000 resamples of the occupied cells; script 15)
ci5 <- read.csv("outputs/tables/rev2_tio_group_ci.csv") %>%
  mutate(group = reorder(group, T_io))
p5ci <- ggplot(ci5, aes(T_io, group)) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.25, colour = "#e08214", linewidth = 0.5) +
  geom_point(size = 1.6, colour = "#e08214") +
  labs(x = paste0("Regional niche of group (", DEG, ")"), y = NULL, tag = "b") +
  theme_paper + theme(plot.tag = element_text(face = "bold", size = 10))

p5b <- ggplot(src, aes(year, anom, colour = source)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  scale_colour_manual(values = c(BLUE, "#e08214"), name = NULL) +
  x_fy + scale_y_continuous(labels = minus) +
  labs(x = NULL, y = paste0("MTC anomaly (", DEG, ")"), tag = "c") +
  theme_paper + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
                      plot.tag = element_text(face = "bold", size = 10))

p5c <- ggplot(src, aes(year, std_anom, colour = source)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  scale_colour_manual(values = c(BLUE, "#e08214"), guide = "none") +
  x_fy + scale_y_continuous(labels = minus) +
  labs(x = "Fiscal year", y = "Anomaly (% of group range)", tag = "d") +
  theme_paper + theme(plot.tag = element_text(face = "bold", size = 10))

draw5 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 2, widths = unit(c(0.5, 0.5), "npc"),
                                             heights = unit(c(0.30, 0.37, 0.33), "npc"))))
  print(p5a,  vp = viewport(layout.pos.row = 1:3, layout.pos.col = 1))
  print(p5ci, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p5b,  vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(p5c,  vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
}
png(file.path(out_dir, "Fig5.png"), width = W_FULL, height = 6.4, units = "in", res = 300, bg = "white", type = "cairo")
draw5(); invisible(dev.off())
cairo_pdf(file.path(out_dir, "Fig5.pdf"), width = W_FULL, height = 6.4, bg = "white")
draw5(); invisible(dev.off())


# ---- Fig. 6: power analysis (revised, script 17) -----------------
SST_TREND <- 0.109
pw <- read.csv("outputs/tables/rev3_power_extended.csv") %>%
  filter(true_scale == "AquaMaps", noise == "block", measured == "AquaMaps MTC", dir == "pos",
         breaks %in% c("none", "first", "both_random")) %>%
  mutate(panel = factor(recode(breaks,
                               none = "a  No break",
                               first = "b  First break (after 2011\u201312)",
                               both_random = "c  Both breaks, dates uncertain"),
                        levels = c("a  No break", "b  First break (after 2011\u201312)",
                                   "c  Both breaks, dates uncertain")),
         test = factor(recode(test,
                              `Mann-Kendall` = "Mann\u2013Kendall test (breaks ignored)",
                              `BP + GLS` = "Breaks estimated (Bai\u2013Perron), then step + trend model",
                              `Known breaks + GLS` = "Breaks at true dates, step + trend model"),
                       levels = c("Mann\u2013Kendall test (breaks ignored)",
                                  "Breaks estimated (Bai\u2013Perron), then step + trend model",
                                  "Breaks at true dates, step + trend model")))
fig6 <- ggplot(pw, aes(signal, pct, colour = test, fill = test, linetype = test)) +
  geom_hline(yintercept = 80, linetype = "dotted", colour = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = SST_TREND, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.1) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = c(RED, "#e08214", BLUE), name = NULL) +
  scale_fill_manual(values = c(RED, "#e08214", BLUE), name = NULL) +
  scale_linetype_manual(values = c("solid", "22", "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.30, 0.10), labels = function(x) sprintf("%.1f", x)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = paste0("Simulated warming-driven trend in the MTC (", DEG, " per decade)"),
       y = "Power (% of simulated series\nwith a significant increase)") +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
  theme_paper + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                      panel.spacing.x = unit(0.4, "cm"))
ggsave(file.path(out_dir, "Fig6.png"), fig6, width = W_FULL, height = 3.9, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig6.pdf"), fig6, width = W_FULL, height = 3.9, device = cairo_pdf, bg = "white")
cat("Saved Fig5 and Fig6.\n")
