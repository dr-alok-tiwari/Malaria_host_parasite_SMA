"""Figure 2 - analytic cohort derivation.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from paths import data, FIGDIR
from figstyle import setup, save

setup()

SRC_FC, SRC_EC = "#DCE8F4", "#2166AC"
MAIN_FC, MAIN_EC = "#FFFFFF", "#333333"
EXCL_FC, EXCL_EC = "#F2F2F2", "#8C8C8C"
SENS_FC, SENS_EC = "#FBE5D0", "#D95F02"
EXT_FC, EXT_EC = "#EDEDED", "#5A5A5A"

fig, ax = plt.subplots(figsize=(6.7, 6.4))
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")


def box(x, y, w, h, text, fc, ec, bold=False, fs=6.8, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                 boxstyle="round,pad=0,rounding_size=1.2",
                 facecolor=fc, edgecolor=ec, linewidth=0.8,
                 linestyle=ls, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            color="#1A1A1A", zorder=3,
            fontweight="bold" if bold else "normal", linespacing=1.4)


def arrow(p0, p1, color="#333333", lw=0.9, style="-|>"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=8,
                 linewidth=lw, color=color, shrinkA=0, shrinkB=0, zorder=1))


def elbow(x0, y0, x1, y1, color="#333333", lw=0.9):
    if abs(y1 - y0) < 1e-9:
        arrow((x0, y0), (x1, y0), color, lw)
    else:
        arrow((x0, y0), (x1, y0), color, lw, style="-")
        arrow((x1, y0), (x1, y1), color, lw)


CX, CW = 27, 46
CMID = CX + CW / 2

# ------------------------------------------------------------ data sources
box(2, 87, 45, 12,
    "GSE255403 — Kenya\nWhole-blood host RNA-seq\n66 children aged 0–59 months\n"
    "(25 SMA, 41 non-SMA) · 53,286 genes",
    SRC_FC, SRC_EC, fs=6.4)
box(53, 87, 45, 12,
    "GSE316842 — Kenya\n$\\it{P.\\ falciparum}$ RNA-seq\n60 children aged 0–59 months\n"
    "(20 SMA, 40 non-SMA) · 3,200 transcripts",
    SRC_FC, SRC_EC, fs=6.4)

# ------------------------------------------------------------- matching
box(CX, 72, CW, 9.5,
    "Exact matching on participant identifier\n60 matched participants (20 SMA, 40 non-SMA)\n"
    "no probabilistic linkage",
    MAIN_FC, MAIN_EC, fs=6.5)
arrow((24.5, 87), (CMID - 8, 81.5), SRC_EC)
arrow((75.5, 87), (CMID + 8, 81.5), SRC_EC)

# ---------------------------------------------------- exclusion (right)
box(74, 59.5, 26, 11.5,
    "Excluded from the\nprimary cohort\n5 HbSS (4 SMA, 1 non-SMA)\nFisher exact $P$ = 0.038",
    EXCL_FC, EXCL_EC, fs=6.1)
elbow(CMID, 65.5, 74, 65.5, EXCL_EC, 0.8)

# -------------------------------------------- sensitivity cohort (left)
box(0.5, 58.0, 24.5, 13.0,
    "Sensitivity cohort\nall 60 matched participants\nsex + three-level genotype\n"
    "16,625 host / 3,200 parasite\ngenes after filtering",
    SENS_FC, SENS_EC, fs=5.9)
elbow(CMID, 69.5, 25, 69.5, SENS_EC, 0.8)

# -------------------------------------------------------- primary cohort
box(CX, 51, CW, 10.5,
    "Primary cohort\n55 participants (16 SMA, 39 non-SMA)\n28 female, 27 male · 6 HbAS, 49 HbAA",
    MAIN_FC, MAIN_EC, fs=6.8)
arrow((CMID, 72), (CMID, 61.5))

# ------------------------------------------------------- gene filtering
box(CX, 37, CW, 8.5,
    "Expression filter: counts per million ≥ 1\nin at least 16 samples (smaller phenotype group)",
    MAIN_FC, MAIN_EC, fs=6.5)
arrow((CMID, 51), (CMID, 45.5))

box(4, 23, 42, 9,
    "Host transcriptome analysed\n53,286 → 16,532 genes",
    SRC_FC, SRC_EC, fs=6.6)
box(54, 23, 42, 9,
    "Parasite transcriptome analysed\n3,200 → 3,197 transcripts",
    SRC_FC, SRC_EC, fs=6.6)
arrow((CMID - 6, 37), (25, 32), MAIN_EC)
arrow((CMID + 6, 37), (75, 32), MAIN_EC)

# --------------------------------------------------- external comparison
box(10, 5.5, 80, 11,
    "External comparison — GSE1124/GPL96, Gabon\n"
    "10 pooled Affymetrix U133A arrays (5 severe anaemia, 5 uncomplicated malaria),\n"
    "four children per pool · 9,154 gene symbols shared with the host analysis\n"
    "used only for aggregate host-effect direction concordance",
    EXT_FC, EXT_EC, fs=6.2, ls=(0, (3, 2)))
arrow((25, 23), (25, 16.5), EXT_EC, 0.8)
ax.text(25.9, 19.9, "host effects only", fontsize=5.9, color=EXT_EC,
        ha="left", va="center")

# ------------------------------------------------------------- footnote
ax.text(50, 1.6,
        "SMA: haemoglobin <6.0 g/dL; non-SMA: haemoglobin ≥6.0 g/dL "
        "(source-study definition).",
        fontsize=6.1, color="#4D4D4D", ha="center", va="center")

print(save(fig, "Fig2_cohort_derivation"))
