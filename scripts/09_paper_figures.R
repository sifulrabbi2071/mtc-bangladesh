# =============================================================
# 09_paper_figures.R
# MTC paper - publication versions of Figs 2-4 and Figs S2-S3.
#
# Same data as the working figures of scripts 01-07, redrawn for
# the journal: no titles inside the figures (the captions carry
# them), one consistent style, panel letters, white background,
# 17 cm (full page) width, 300 dpi.
#
#   Fig. 2  Marine catch by species group
#   Fig. 3  MTC (three versions) with the two period means
#   Fig. 4  Group contributions to the change in MTC
#   (Fig. 5 is drawn by script 22.)
#   Fig. S3 Catch indicators and SST with change points
#   Fig. S2 Standardized MTC and SST
#
# Input : files in data/processed/ and outputs/tables/
# Output: outputs/figures/paper/Fig2-Fig4 and FigS2, FigS3 (PNG and PDF)
#
# How to run: run scripts 01-08 first (or 00_run_all.R), then
# open this file and click "Source".
# =============================================================

# ---- 0. Packages and common style -----------------------------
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

order_g <- catch %>% group_by(group) %>% summarise(m = mean(catch_t)) %>%
  arrange(m) %>% pull(group)
order_g <- c("Other marine fish (incl. sardine, tuna)",
             setdiff(rev(order_g), "Other marine fish (incl. sardine, tuna)"))

pal <- c("Other marine fish (incl. sardine, tuna)" = "grey80",
         "Hilsa" = "#1b6ca8", "Bombay duck" = "#e08214", "Shrimp/prawn" = "#8073ac",
         "Jew fish" = "#7fbc41", "Pomfret" = "#c51b7d", "Sea catfish" = "#b35806",
         "Shark, skate and ray" = "#2d004b", "Indian salmon" = "#fdb863")

p2 <- ggplot(catch %>% mutate(group = factor(group, levels = rev(order_g))),
             aes(year, catch_t / 1000, fill = group)) +
  geom_area(colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = c(2008, 2024), linetype = "dashed", colour = "grey30", linewidth = 0.3) +
  break_labels(max(aggregate(catch_t ~ year, catch, sum)$catch_t) / 1000 * 1.06) +
  scale_fill_manual(values = pal, name = "Species group", breaks = order_g) +
  x_fy + scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Fiscal year", y = "Marine catch (thousand t)") +
  theme_paper
save_fig(p2, "Fig2.png", 3.2)

# ---- Fig. 3: MTC, three versions, with period means -----------
mtc <- read.csv("data/processed/mtc_annual.csv") %>%
  mutate(version = factor(version, levels = c("main", "no_hilsa", "all9"),
                          labels = c("8 identified groups (main)",
                                     "Without hilsa (7 groups)",
                                     "All 9 groups")))
seg <- mtc %>% filter(version == "8 identified groups (main)") %>%
  mutate(period = ifelse(year < 2012, "before", "after")) %>%
  group_by(period) %>%
  summarise(x0 = min(year), x1 = max(year), m = mean(MTC), .groups = "drop")

p3 <- ggplot(mtc, aes(year, MTC, colour = version)) +
  geom_vline(xintercept = c(2008, 2024), linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_segment(data = seg, aes(x = x0, xend = x1, y = m, yend = m),
               inherit.aes = FALSE, colour = BLUE, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.1) +
  break_labels(max(mtc$MTC) + 0.08) +
  scale_colour_manual(values = c(BLUE, RED, GREY), name = NULL) +
  x_fy + labs(x = "Fiscal year", y = paste0("Mean temperature of the catch (", DEG, ")")) +
  theme_paper + theme(legend.position = "top")
save_fig(p3, "Fig3.png", 3.4)

# ---- Fig. 4: decomposition --------------------------------------
dec <- read.csv("outputs/tables/decomposition.csv") %>%
  mutate(label = sprintf("%.1f%% \u2192 %.1f%%", share_first_pct, share_last_pct),
         niche = ifelse(temp_minus_ref < 0, "Cooler than reference", "Warmer than reference"))

p4 <- ggplot(dec, aes(contribution_C, reorder(group, -contribution_C), fill = niche)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = label), hjust = 1.08, size = 2.5, colour = "black",
            data = dec %>% mutate(contribution_C = pmin(contribution_C, 0))) +
  scale_fill_manual(values = c("Cooler than reference" = BLUE, "Warmer than reference" = "#e08214"),
                    name = "Group thermal preference") +
  scale_x_continuous(expand = expansion(mult = c(0.35, 0.03)), labels = minus) +
  labs(x = paste0("Contribution to change in MTC (", DEG, ")"), y = NULL) +
  theme_paper + theme(legend.position = "top")
save_fig(p4, "Fig4.png", 3.0)

# ---- Fig. 5 -----------------------------------------------------
# Fig. 5 is drawn by script 22 (revised version with a panel showing
# the bootstrap intervals of the regional niches from script 15).

# ---- Fig. 6: indicators with change points ----------------------
ind <- read.csv("data/processed/indicators_annual.csv")
it  <- read.csv("outputs/tables/indicator_trends.csv")
lab <- c(MTC = paste0("a  MTC (", DEG, ")"), MTL = "b  Mean trophic level",
         MML = "c  Mean maximum length (cm)", MVC = "d  Mean vulnerability (0\u2013100)",
         hilsa_share_pct = "e  Hilsa share of 8-group catch (%)",
         industrial_share_pct = "f  Industrial share of marine catch (%)",
         SST = paste0("g  SST, Bangladesh shelf (", DEG, ")"))
long <- ind %>% select(year, all_of(names(lab))) %>%
  pivot_longer(-year, names_to = "indicator") %>%
  mutate(indicator = factor(indicator, levels = names(lab), labels = lab))
cp <- it %>% filter(pettitt_p < 0.05) %>%
  mutate(x = as.integer(substr(change_after, 1, 4)) + 0.5,
         indicator = factor(indicator, levels = names(lab), labels = lab))

p6 <- ggplot(long, aes(year, value)) +
  geom_vline(data = cp, aes(xintercept = x), linetype = "dashed", colour = RED, linewidth = 0.35) +
  geom_line(colour = BLUE, linewidth = 0.5) + geom_point(colour = BLUE, size = 0.8) +
  facet_wrap(~ indicator, ncol = 2, scales = "free_y") +
  scale_x_continuous(breaks = seq(2002, 2024, 6), labels = fy_labels) +
  labs(x = "Fiscal year", y = NULL) + theme_paper
save_fig(p6, "FigS3.png", 6.6)   # Supplementary Fig. S3 (indicators)

# ---- Fig. S2: standardized MTC and SST --------------------------
s1 <- ind %>% transmute(year, `MTC (8 groups)` = as.numeric(scale(MTC)),
                        `SST, Bangladesh shelf` = as.numeric(scale(SST))) %>%
  pivot_longer(-year, names_to = "series", values_to = "z")
pS1 <- ggplot(s1, aes(year, z, colour = series)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", linewidth = 0.4) +
  scale_colour_manual(values = c(BLUE, RED), name = NULL) +
  x_fy + scale_y_continuous(labels = minus) + labs(x = "Fiscal year", y = "Standardized value (z-score)") +
  theme_paper + theme(legend.position = "top")
save_fig(pS1, "FigS2.png", 3.2)   # Supplementary Fig. S2 (MTC and SST)

cat("\nDone. Publication figures saved in", out_dir, "\n")
