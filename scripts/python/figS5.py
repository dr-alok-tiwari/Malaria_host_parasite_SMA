"""Supplementary Figure S5 - sensitivity of organism-level effects to HbSS inclusion."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from paths import data, FIGDIR
from figstyle import setup, save, panel

setup()

BOTH, ONLY_P, ONLY_S, NEITHER = "#1B5E20", "#E8A33D", "#7FA8CC", "#CFCFCF"

host_p = pd.read_csv(data("host_differential_expression.csv")).set_index("gene_id")
host_s = pd.read_csv(data("host_de_sens60.csv"), index_col=0)
# the deposited parasite DE table is the source for Table 3 and the text;
# pf_de_baseline.csv is an independent refit and gave a different rho
para_p = pd.read_csv(data("parasite_differential_expression.csv")
                     ).set_index("pfKE01_geneID")[["baseMean", "log2FoldChange",
                                                   "lfcSE", "stat", "pvalue", "padj"]]
para_s = pd.read_csv(data("pf_de_sens60.csv"), index_col=0)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6),
                         gridspec_kw={"wspace": 0.30})

for ax, (P, S, title, letter, lim) in zip(axes, [
        (host_p, host_s, "Host", "a", 4.6),
        (para_p, para_s, "Parasite", "b", 3.6)]):
    J = P.join(S, rsuffix="_s").dropna(subset=["padj", "padj_s"])
    cat = np.where((J.padj < 0.05) & (J.padj_s < 0.05), "both",
           np.where(J.padj < 0.05, "prim",
           np.where(J.padj_s < 0.05, "sens", "none")))
    for k, col, lab, z in [("none", NEITHER, "Neither", 2),
                           ("sens", ONLY_S, "Sensitivity only", 3),
                           ("prim", ONLY_P, "Primary only", 4),
                           ("both", BOTH, "Both", 5)]:
        m = cat == k
        ax.scatter(J.log2FoldChange[m], J.log2FoldChange_s[m],
                   s=4 if title == "Host" else 9, c=col, linewidths=0,
                   rasterized=True, zorder=z, label=f"{lab} ({int(m.sum()):,})")
    ax.plot([-lim, lim], [-lim, lim], ls=(0, (3, 3)), lw=0.6, c="0.35", zorder=6)
    ax.axhline(0, lw=0.5, c="0.85"); ax.axvline(0, lw=0.5, c="0.85")
    rho = spearmanr(J.log2FoldChange, J.log2FoldChange_s).statistic
    ax.text(0.03, 0.96, f"Spearman $\\rho$ = {rho:.3f}", transform=ax.transAxes,
            fontsize=7, color="0.3", va="top")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("log$_2$ fold change, primary cohort (n = 55)")
    ax.set_ylabel("log$_2$ fold change, HbSS-inclusive (n = 60)")
    ax.set_title(title, pad=5, fontsize=8.5)
    ax.legend(loc="lower right", markerscale=2.4, handletextpad=0.2,
              borderpad=0.15, labelspacing=0.25)
    panel(ax, letter, x=-0.19)

print(save(fig, "FigS5_HbSS_sensitivity"))
