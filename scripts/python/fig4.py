"""Figure 4 - host differential expression (SMA vs non-SMA, n = 55)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from adjustText import adjust_text
from paths import data, FIGDIR
from figstyle import setup, save, UP, DOWN, NS

setup()

res = pd.read_csv(data("host_differential_expression.csv")).dropna(subset=["padj"])
res = res.set_index("gene_name")
res["y"] = -np.log10(res["padj"].clip(lower=1e-300))
sig = res["padj"] < 0.05
up = sig & (res["log2FoldChange"] > 0)
dn = sig & (res["log2FoldChange"] < 0)

# lead transcripts by FDR, plus the erythroid/hypoxia and interferon genes
# discussed in the text
LABEL = {
    "FAM83A": (-6, 5, "right"), "SLC6A19": (-6, 3, "right"),
    "CA2": (7, 2, "left"), "CA1": (8, -6, "left"),
    "NOTCH3": (-7, 2, "right"), "TMCC2": (-8, 7, "right"),
    "ATP6V0CP4": (9, 3, "left"), "SLC2A1": (-9, -9, "right"),
    "CITED2": (-9, 2, "right"), "DEPP1": (10, -7, "left"),
    "RCCD1": (-8, 2, "right"), "GBP1": (-8, 2, "right"),
}

fig, ax = plt.subplots(figsize=(3.9, 3.6))
ax.scatter(res.loc[~sig, "log2FoldChange"], res.loc[~sig, "y"], s=2,
           c=NS, linewidths=0, rasterized=True, zorder=1)
ax.scatter(res.loc[dn, "log2FoldChange"], res.loc[dn, "y"], s=4, c=DOWN,
           linewidths=0, rasterized=True, zorder=2,
           label=f"Lower in SMA ({int(dn.sum())})")
ax.scatter(res.loc[up, "log2FoldChange"], res.loc[up, "y"], s=4, c=UP,
           linewidths=0, rasterized=True, zorder=2,
           label=f"Higher in SMA ({int(up.sum())})")
ax.axhline(-np.log10(0.05), ls=(0, (3, 3)), lw=0.6, c="0.35", zorder=3)
ax.axvline(0, lw=0.6, c="0.75", zorder=0)

texts = []
for g in LABEL:
    if g not in res.index:
        continue
    gx, gy = res.loc[g, "log2FoldChange"], res.loc[g, "y"]
    ax.scatter(gx, gy, s=14, facecolors="none",
               edgecolors=UP if gx > 0 else DOWN, linewidths=0.7, zorder=4)
    texts.append(ax.text(gx, gy, g, fontsize=6.5, fontstyle="italic",
                         color="0.15", zorder=5))
# let the labels find their own space: hand-set offsets collided
# (NOTCH3/TMCC2, FAM83A/SLC6A19) once the panel was reduced to one column
adjust_text(texts, ax=ax, expand=(1.6, 2.1), force_text=(0.8, 1.2),
            force_static=(0.3, 0.5), max_move=40,
            arrowprops=dict(arrowstyle="-", lw=0.4, color="0.55",
                            shrinkA=0, shrinkB=2))

ax.set_xlabel("log$_2$ fold change (SMA / non-SMA)")
ax.set_ylabel("$-$log$_{10}$ FDR")
ax.set_xlim(-4.8, 5.9)
ax.set_ylim(-0.4, 11.0)
ax.legend(loc="upper left", handletextpad=0.2, borderpad=0.1,
          labelspacing=0.25, markerscale=2.2)
ax.text(0.5, -0.235, "1,624 of 16,532 genes at FDR < 0.05",
        transform=ax.transAxes, ha="center", va="top", fontsize=6.8, color="0.3")

print(save(fig, "Fig4_host_DE"))
