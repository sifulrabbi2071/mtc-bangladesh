# =============================================================
# fig1_workflow.py
# MTC paper - Fig. 1: analytical workflow (diagram).
# Revised for the journal revision: the "Analyses" and
# "Robustness" rows now include the analyses added in response
# to the reviewers.
#
# Output: outputs/figures/paper/Fig1.png and Fig1.pdf
# How to run (from the project folder):  python scripts/fig1_workflow.py
# Needs matplotlib; uses the Inter font if installed, otherwise
# the default sans-serif font.
# =============================================================

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib import font_manager

if any("Inter" in f.name for f in font_manager.fontManager.ttflist):
    plt.rcParams["font.family"] = "Inter"
plt.rcParams["pdf.fonttype"] = 42

NAVY, BORDER, ARROW = "#1d4e6f", "#2b5876", "#5f6f7e"
FILL = {"data": "#e8f0f7", "proc": "#f2f4f6", "anal": "#ffffff",
        "rob": "#fbf0e4", "inf": "#f2f4f6"}
EDGE_ROB = "#c4892a"

W, H = 7.3, 7.6
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 104); ax.axis("off")

def box(x, y, w, h, fill, edge=BORDER, lw=1.0, r=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fill, ec=edge, lw=lw))

def text(x, y, title, body, color="black", size=6.4, tsize=6.9):
    lines = [(title, "bold", tsize)] + [(b, "normal", size) for b in body]
    step = 1.95
    y0 = y + step * (len(lines) - 1) / 2
    for i, (s, wgt, sz) in enumerate(lines):
        ax.text(x, y0 - i * step, s, ha="center", va="center", fontsize=sz, fontweight=wgt, color=color)

def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color=ARROW, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=7))

def label(y, h, s):
    box(1.5, y, 4.2, h, NAVY, edge=NAVY, r=0.8)
    ax.text(3.6, y + h / 2, s, rotation=90, ha="center", va="center", fontsize=7.2,
            fontweight="bold", color="white")

X0, GAP, N = 8.5, 1.6, 5
BW = (100 - 1.0 - X0 - GAP * (N - 1)) / N
cx = [X0 + i * (BW + GAP) + BW / 2 for i in range(N)]

# rows: (y, height)
R_DATA, R_PROC, R_SER, R_ANA, R_ROB, R_INF = (88, 14), (69.5, 12.5), (54, 11), (35, 14), (16.5, 13), (2, 8)

# Data
label(*R_DATA, "Data")
data = [("Marine catch", ["DoF yearbooks", "2002–03 to 2024–25", "9–11 reported groups", "(Rabbi, 2026)"]),
        ("Species traits", ["FishBase, SeaLifeBase", "27 species (rfishbase)", "preferred temperature,", "TL, L$_{\\mathrm{max}}$, vulnerability"]),
        ("Occurrences", ["OBIS and GBIF", "10,247 records", "northern Indian Ocean", "30–100°E, 15°S–30°N"]),
        ("Sea surface temp.", ["HadISST", "1°, monthly", "(Rayner et al., 2003)"]),
        ("Yearbooks", ["DoF, 2011–12 to", "2013–14", "effort frame and", "gear-specific catch"])]
for c, (t, b) in zip(cx, data):
    box(c - BW / 2, R_DATA[0], BW, R_DATA[1], FILL["data"])
    text(c, R_DATA[0] + R_DATA[1] / 2, t, b)

# Processing
label(*R_PROC, "Processing")
proc = [("Comparable groups", ["sardine, tuna merged", "into other marine fish;", "8 identified groups", "plus 1 residual group"]),
        ("Group traits", ["unweighted mean of", "1–4 representative", "species per group"]),
        ("Regional niche", ["mean SST (2010–2019)", "of occupied 1° cells,", "each cell counted once"]),
        ("Shelf SST", ["88–93°E, 18–23°N", "July–June means", "2000–01 to 2024–25"]),
        ("Data audit", ["values transcribed", "and checked against", "printed totals"])]
for c, (t, b) in zip(cx, proc):
    box(c - BW / 2, R_PROC[0], BW, R_PROC[1], FILL["proc"])
    text(c, R_PROC[0] + R_PROC[1] / 2, t, b)
    arrow(c, R_DATA[0], c, R_PROC[0] + R_PROC[1])
# SST also feeds the regional niche
ax.plot([cx[3] - 3, cx[3] - 3, cx[2] + 3], [R_DATA[0], R_DATA[0] - 2.2, R_DATA[0] - 2.2], color=ARROW, lw=0.8)
arrow(cx[2] + 3, R_DATA[0] - 2.2, cx[2] + 3, R_PROC[0] + R_PROC[1])

# Annual series
label(*R_SER, "Annual series")
box(X0, R_SER[0], 100 - 1.0 - X0, R_SER[1], NAVY, edge=NAVY)
ax.text(50 + X0 / 2 - 0.5, R_SER[0] + 7.6, "Annual series, 2002–03 to 2024–25", ha="center", va="center",
        fontsize=7.4, fontweight="bold", color="white")
ax.text(50 + X0 / 2 - 0.5, R_SER[0] + 5.0, "MTC (8 groups; without hilsa; 9 groups)  ·  MTL  ·  MML  ·  MVC",
        ha="center", va="center", fontsize=6.6, color="white")
ax.text(50 + X0 / 2 - 0.5, R_SER[0] + 2.6, "hilsa share  ·  industrial share  ·  shelf SST  ·  audit table (2011–12 to 2013–14)",
        ha="center", va="center", fontsize=6.6, color="white")
for c in cx:
    arrow(c, R_PROC[0], c, R_SER[0] + R_SER[1])

# Analyses
label(*R_ANA, "Analyses")
ana = [("Trends and breaks", ["Mann–Kendall, Sen’s slope", "Pettitt, Bai–Perron", "step models (AIC), AR(1)", "model averaging,", "bootstrap of breaks"]),
       ("Group contributions", ["leave-one-group-out", "decomposition", "of ΔMTC"]),
       ("Sensitivity", ["thermal source: AquaMaps", "min, mean, max vs", "regional niche; domain", "and season; period", "exclusions"]),
       ("Climate link", ["MTC–SST correlation", "lags 0–2 years", "raw and year-to-year", "differences"]),
       ("Fishing signal", ["MML, MVC, MTL", "hilsa and industrial", "shares", "yearbook audit"])]
for c, (t, b) in zip(cx, ana):
    box(c - BW / 2, R_ANA[0], BW, R_ANA[1], FILL["anal"])
    text(c, R_ANA[0] + R_ANA[1] / 2, t, b)
    arrow(c, R_SER[0], c, R_ANA[0] + R_ANA[1])

# Robustness
label(*R_ROB, "Robustness")
RW = 100 - 1.0 - X0
box(X0, R_ROB[0], RW, R_ROB[1], FILL["rob"], edge=EDGE_ROB, lw=1.1)
rc = [X0 + RW / 6, X0 + RW / 2, X0 + 5 * RW / 6]
for xx in [X0 + RW / 3, X0 + 2 * RW / 3]:
    ax.plot([xx, xx], [R_ROB[0] + 1.5, R_ROB[0] + R_ROB[1] - 1.5], color=EDGE_ROB, lw=0.6, alpha=0.6)
rob = [("Species and unidentified catch", ["Monte Carlo, 2,000 runs: random", "species subsets, weights and", "temperature errors; drift within", "groups; other marine fish 15–29 °C"]),
       ("Statistical power", ["signals of 0–0.30 °C per decade;", "no, one or two breaks with", "uncertain dates; three tests;", "minimum detectable trend"]),
       ("International databases", ["FAO FishStat (6 groups)", "Sea Around Us: harmonized", "groups and 72 species", "year assignment tested"])]
for c, (t, b) in zip(rc, rob):
    text(c, R_ROB[0] + R_ROB[1] / 2, t, b)
for c in cx:
    arrow(c, R_ANA[0], c, R_ROB[0] + R_ROB[1])

# Inference
label(*R_INF, "Inference")
box(X0, R_INF[0], RW, R_INF[1], FILL["inf"], edge="#7d8a96")
ax.text(50 + X0 / 2 - 0.5, R_INF[0] + 5.3, "Is the change in catch composition consistent with", ha="center", va="center",
        fontsize=7.2, fontweight="bold")
ax.text(50 + X0 / 2 - 0.5, R_INF[0] + 2.7, "ocean warming, fishing and management, or a break in the catch statistics?",
        ha="center", va="center", fontsize=6.9)
for c in rc:
    arrow(c, R_ROB[0], c, R_INF[0] + R_INF[1])

os.makedirs("outputs/figures/paper", exist_ok=True)
fig.savefig("outputs/figures/paper/Fig1.png", dpi=300, facecolor="white")
fig.savefig("outputs/figures/paper/Fig1.pdf", facecolor="white")
print("Saved Fig1.png and Fig1.pdf")
