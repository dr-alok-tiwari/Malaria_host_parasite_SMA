"""Figure 8 - parasite differential expression (SMA vs non-SMA, n = 55)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN, NS

setup()

res = pd.read_csv(data("pf_de_baseline.csv"), index_col=0).dropna(subset=["padj"])
ann = pd.read_excel(data("GSE316842_Pf_RNA_read_counts.xlsx"))
sym = ann.set_index("pfKE01_geneID")["Gene symbol in plasmodb"].astype(str)

res["y"] = -np.log10(res["padj"].clip(lower=1e-300))
sig = res["padj"] < 0.05
up = sig & (res["log2FoldChange"] > 0)
dn = sig & (res["log2FoldChange"] < 0)

# short display label: gene symbol where annotated, else the numeric suffix
def label(g):
    s = sym.get(g, "nan")
    if s.lower() not in ("nan", "none", "", "n/a") and not s.startswith("PfKE01"):
        return s
    return g.replace("PfKE01_", "")

LABEL = ["PfKE01_090007150", "PfKE01_080024800", "PfKE01_140017300",
         "PfKE01_010016500", "PfKE01_130026100", "PfKE01_060016500",
         "PfKE01_130065300", "PfKE01_140010000"]

fig, ax = plt.subplots(figsize=(3.4, 3.3))
ax.scatter(res.loc[~sig, "log2FoldChange"], res.loc[~sig, "y"], s=3,
           c=NS, linewidths=0, rasterized=True, zorder=1)
ax.scatter(res.loc[dn, "log2FoldChange"], res.loc[dn, "y"], s=14, c=DOWN,
           edgecolors="white", linewidths=0.3, zorder=3, label="Lower in SMA (12)")
ax.scatter(res.loc[up, "log2FoldChange"], res.loc[up, "y"], s=14, c=UP,
           edgecolors="white", linewidths=0.3, zorder=3, label="Higher in SMA (9)")
ax.axhline(-np.log10(0.05), ls=(0, (3, 3)), lw=0.6, c="0.35", zorder=2)
ax.axvline(0, lw=0.6, c="0.75", zorder=0)

OFF = {"PfKE01_010016500": (8, 6, "left"),
       "PfKE01_130065300": (-6, 7, "right"),
       "PfKE01_060016500": (2, 8, "center"),
       "PfKE01_130026100": (8, 2, "left"),
       "PfKE01_140010000": (-8, 3, "right"),
       "PfKE01_140017300": (-8, 4, "right"),
       "PfKE01_080024800": (-8, 3, "right"),
       "PfKE01_090007150": (-6, 8, "right")}
for g in LABEL:
    if g not in res.index:
        continue
    dx, dy, ha = OFF.get(g, (7, 4, "left"))
    ax.annotate(label(g), (res.loc[g, "log2FoldChange"], res.loc[g, "y"]),
                textcoords="offset points", xytext=(dx, dy), ha=ha,
                fontsize=6.5, fontstyle="italic", color="0.15",
                arrowprops=dict(arrowstyle="-", lw=0.4, color="0.55",
                                shrinkA=0, shrinkB=2))

ax.set_xlabel("log$_2$ fold change (SMA / non-SMA)")
ax.set_ylabel("$-$log$_{10}$ FDR")
ax.set_xlim(-3.9, 4.3)
ax.set_ylim(-0.15, 5.6)
ax.legend(loc="upper left", handletextpad=0.3, borderpad=0.1, labelspacing=0.25)
ax.text(0.99, 0.02, "21 of 3,197 transcripts at FDR < 0.05",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="0.3")

print(save(fig, "Fig8_parasite_DE"))
