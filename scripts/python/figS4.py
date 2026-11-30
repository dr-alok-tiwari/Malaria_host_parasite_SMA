"""Supplementary Figure S4 - external host-effect direction concordance (GSE1124).

Rebuilt on the corrected probe-to-gene aggregation: probe P values are combined
within each gene by Simes and the gene direction is the mean of the probe
differences, replacing selection of the minimum-P probe.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, binomtest
from adjustText import adjust_text
from paths import data, FIGDIR
from figstyle import setup, save, panel

setup()

rep = pd.read_csv(data("gse1124_gene_level_simes.csv"))
rep = rep.rename(columns={"diff_mean": "diff", "p_simes": "p"}).set_index("symbol")
h = pd.read_csv(data("host_differential_expression.csv")).dropna(subset=["gene_name", "padj"])
h = h.sort_values("padj").drop_duplicates("gene_name")   # one row per symbol
M = h.merge(rep, left_on="gene_name", right_index=True)
big = M[(M.padj < 0.05) & (M.log2FoldChange.abs() >= 1)].copy()
big["conc"] = (big.log2FoldChange * big["diff"]) > 0
nc, nt = int(big.conc.sum()), len(big)
pb = binomtest(nc, nt).pvalue
rho, prho = spearmanr(M.log2FoldChange, M["diff"])

CONC, DISC = "#2166AC", "#E8A33D"
fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 3.5),
                                 gridspec_kw={"wspace": 0.34})

# --- panel a -----------------------------------------------------------
for k, col, lab in [(True, CONC, "Concordant"), (False, DISC, "Discordant")]:
    s = big[big.conc == k]
    ax_a.scatter(s.log2FoldChange, s["diff"], s=13, c=col, linewidths=0.3,
                 edgecolors="white", zorder=3, label=f"{lab} ({len(s)})")
ax_a.axhline(0, lw=0.6, c="0.6"); ax_a.axvline(0, lw=0.6, c="0.6")
LAB = ["PRTN3", "TMCC2", "SLC2A1", "CA1", "KCNH2", "NOTCH3", "IDO1", "KRT5",
       "TFF3", "ADAMTS2"]
texts = []
for g in LAB:
    r = big[big.gene_name == g]
    if len(r):
        r = r.iloc[0]
        texts.append(ax_a.text(r.log2FoldChange, r["diff"], g, fontsize=6,
                               fontstyle="italic", color="0.15", zorder=5))
# hand-set offsets collided (PRTN3/TMCC2, KCNH2/CA1)
adjust_text(texts, ax=ax_a, expand=(1.5, 1.9), force_text=(0.6, 1.0),
            arrowprops=dict(arrowstyle="-", lw=0.4, color="0.55",
                            shrinkA=0, shrinkB=2))
ax_a.set_xlabel("Kenya RNA-seq log$_2$FC (SMA / non-SMA)")
ax_a.set_ylabel("Gabon array log$_2$ difference\n(severe vs uncomplicated)")
ax_a.set_title(f"Large-effect host genes (n = {nt})", pad=5, fontsize=8.5)
ax_a.text(0.02, 0.97, f"{nc}/{nt} concordant ({100*nc/nt:.1f}%)\n"
          f"exact binomial $P$ = {pb:.1e}", transform=ax_a.transAxes,
          va="top", fontsize=6.8, color="0.3")
ax_a.legend(loc="lower right", handletextpad=0.2, borderpad=0.15, labelspacing=0.25)
panel(ax_a, "a", x=-0.24)

# --- panel b -----------------------------------------------------------
hb = ax_b.hexbin(M.log2FoldChange, M["diff"], gridsize=45, bins="log",
                 cmap="viridis", mincnt=1, linewidths=0)
z = np.polyfit(M.log2FoldChange, M["diff"], 1)
xs = np.linspace(M.log2FoldChange.min(), M.log2FoldChange.max(), 50)
ax_b.plot(xs, np.polyval(z, xs), color="#B2182B", lw=1.0, zorder=4)
ax_b.set_xlabel("Kenya log$_2$FC")
ax_b.set_ylabel("Gabon log$_2$ difference")
ax_b.set_title(f"All shared genes (n = {len(M):,})", pad=5, fontsize=8.5)
ax_b.text(0.02, 0.97, f"Spearman $\\rho$ = {rho:.3f}", transform=ax_b.transAxes,
          va="top", fontsize=6.8, color="0.3")
cb = fig.colorbar(hb, ax=ax_b, fraction=0.04, pad=0.02)
cb.set_label("Genes", fontsize=7)
cb.ax.tick_params(labelsize=6.5)
cb.outline.set_linewidth(0.5)
panel(ax_b, "b", x=-0.24)

print(save(fig, "FigS4_external_concordance"))
print(f"{nc}/{nt}  P={pb:.3g}  shared={len(M)}  rho={rho:.3f}")
