"""Figure 1 - study workflow and robustness framework.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from paths import data, FIGDIR
from figstyle import setup, save

setup()

PRIMARY_FC, PRIMARY_EC = "#DCE8F4", "#2166AC"
SENS_FC, SENS_EC = "#FBE5D0", "#D95F02"
SYNTH_FC, SYNTH_EC = "#E4E4E4", "#333333"

fig, ax = plt.subplots(figsize=(6.7, 5.5))
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")


def box(x, y, w, h, text, fc, ec, bold=False, fs=7.0, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                 boxstyle="round,pad=0,rounding_size=1.4",
                 facecolor=fc, edgecolor=ec, linewidth=0.8,
                 linestyle=ls, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color="#1A1A1A", zorder=3,
            fontweight="bold" if bold else "normal", linespacing=1.35)


def arrow(p0, p1, color, style="-|>", lw=0.9):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=8,
                 linewidth=lw, color=color, shrinkA=0, shrinkB=0, zorder=1))


# ------------------------------------------------- primary pathway (left)
LX, LW, BH = 4, 38, 9.2
stages = [
    "Participant matching\n(exact identifier linkage; n=55)",
    "Organism-specific\ndifferential expression",
    "Host pathway and\nregulator analysis",
    "Parasite developmental-\nmaturity estimation",
    "Host–parasite integration\n(gene and pathway level)",
]
ys = [85, 71.5, 58, 44.5, 31]
for s, y in zip(stages, ys):
    box(LX, y, LW, BH, s, PRIMARY_FC, PRIMARY_EC, fs=6.9)
for a, b in zip(ys[:-1], ys[1:]):
    arrow((LX + LW / 2, a), (LX + LW / 2, b + BH), PRIMARY_EC)

# ---------------------------------------------- sensitivity column (right)
RX, RW, RH = 56, 40, 8.0
sens = [
    (85.6, "Independent re-implementation in R\nand data-integrity audit"),
    (72.1, "Surrogate-variable adjustment\n(latent technical structure)"),
    (58.6, "Whole-blood cell-composition adjustment\nand correlation-adjusted gene-set testing"),
    (45.1, "Parasite developmental-maturity\nadjustment"),
    (31.6, "Permutation family-wise control and\nstepwise adjustment of the coupling"),
]
for y, t in sens:
    box(RX, y, RW, RH, t, SENS_FC, SENS_EC, fs=6.6)
for (sy, _), ly in zip(sens, ys):
    arrow((LX + LW, ly + BH / 2), (RX, sy + RH / 2), SENS_EC,
          style="<|-|>", lw=0.75)

box(RX, 20.3, RW, 9.4,
    "Applied throughout: HbSS-inclusive cohort,\nparasite RNA-fraction adjustment,\n"
    "external direction concordance (GSE1124)",
    SENS_FC, SENS_EC, fs=6.4)

# --------------------------------------------------------------- synthesis
box(LX, 10.0, 92, 7.8,
    "Robustness synthesis — each principal finding graded\n"
    "against the analyses applied to it",
    SYNTH_FC, SYNTH_EC, bold=True, fs=7.4)
arrow((LX + LW / 2, ys[-1]), (LX + LW / 2, 17.8), PRIMARY_EC)
arrow((RX + RW / 2, 20.3), (RX + RW / 2, 17.8), SENS_EC)

# ------------------------------------------------------------------ legend
ax.add_patch(FancyBboxPatch((4, 1.0), 7.0, 3.0,
             boxstyle="round,pad=0,rounding_size=1.0",
             facecolor=PRIMARY_FC, edgecolor=PRIMARY_EC, linewidth=0.8,
             clip_on=False))
ax.text(12.5, 2.5, "primary inferential pathway", fontsize=6.6, va="center",
        clip_on=False)
ax.add_patch(FancyBboxPatch((48, 1.0), 7.0, 3.0,
             boxstyle="round,pad=0,rounding_size=1.0",
             facecolor=SENS_FC, edgecolor=SENS_EC, linewidth=0.8,
             clip_on=False))
ax.text(56.5, 2.5, "sensitivity analysis stress-testing that stage",
        fontsize=6.6, va="center", clip_on=False)

print(save(fig, "Fig1_study_workflow"))
