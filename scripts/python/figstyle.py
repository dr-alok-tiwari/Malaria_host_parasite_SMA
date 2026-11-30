"""Shared style for Malaria Journal figures.

Liberation Sans is metrically identical to Arial; switch rcParams to
'Arial' when running on a machine that has it installed.
"""
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import FIGDIR

FONT = "Liberation Sans"     # metric-compatible with Arial
DPI = 600

# Palette -------------------------------------------------------------
UP    = "#B2182B"   # higher in SMA  (matches red = up in Fig. 7)
DOWN  = "#2166AC"   # lower in SMA   (matches blue = down in Fig. 7)
NS    = "#C8C8C8"   # not significant
SMA    = "#1F4E79"  # dark blue  - SMA group
NONSMA = "#9EC5E0"  # light blue - non-SMA group
GREY  = "#4D4D4D"

MODEL = {"Baseline": "#333333", "+ SVs": "#1F78B4", "+ maturity": "#D95F02"}


def setup():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "DejaVu Sans"],
        "pdf.fonttype": 42,          # embed TrueType, editable in Illustrator
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 150,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })


def panel(ax, letter, x=-0.14, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")


def save(fig, stem):
    """Write vector PDF/EPS plus a 600-dpi TIFF and a PNG preview."""
    outs = []
    for ext in ("pdf", "eps"):
        p = os.path.join(FIGDIR, f"{stem}.{ext}")
        fig.savefig(p)
        outs.append(p)
    p = os.path.join(FIGDIR, f"{stem}.tiff")
    fig.savefig(p, dpi=DPI, pil_kwargs={"compression": "tiff_lzw"})
    outs.append(p)
    p = os.path.join(FIGDIR, f"{stem}.png")
    fig.savefig(p, dpi=DPI)
    outs.append(p)
    plt.close(fig)
    return outs
