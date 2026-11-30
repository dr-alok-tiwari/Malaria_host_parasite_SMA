"""Supplementary Figure S2 - robustness of gene-level effects to surrogate-variable adjustment."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN, NS

setup()

b = pd.read_csv(data("host_differential_expression.csv")).set_index("gene_id")
s = pd.read_csv(data("host_de_sva.csv"), index_col=0)
J = b.join(s, rsuffix="_sv").dropna(subset=["padj", "padj_sv"])

BOTH, ONLY_B, ONLY_S, NEITHER = "#1B5E20", "#B2182B", "#2166AC", "#CFCFCF"
cat = np.where((J.padj < 0.05) & (J.padj_sv < 0.05), "both",
       np.where(J.padj < 0.05, "base",
       np.where(J.padj_sv < 0.05, "sv", "none")))

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 3.5),
                                 gridspec_kw={"width_ratios": [1.05, 1.0], "wspace": 0.42})

# --- panel a -----------------------------------------------------------
for k, col, lab in [("none", NEITHER, "Neither"), ("sv", ONLY_S, "SV-adjusted only"),
                    ("base", ONLY_B, "Baseline only"), ("both", BOTH, "Both")]:
    m = cat == k
    ax_a.scatter(J.log2FoldChange[m], J.log2FoldChange_sv[m], s=3, c=col,
                 linewidths=0, rasterized=True,
                 label=f"{lab} ({int(m.sum()):,})", zorder=2 if k == "none" else 3)
lim = 4.6
ax_a.plot([-lim, lim], [-lim, lim], ls=(0, (3, 3)), lw=0.6, c="0.35", zorder=4)
ax_a.axhline(0, lw=0.5, c="0.8"); ax_a.axvline(0, lw=0.5, c="0.8")
LEAD = ["CA1", "SLC2A1", "CITED2", "NOTCH3", "GBP1", "FAM83A"]
gn = J["gene_name"] if "gene_name" in J else pd.Series(index=J.index, dtype=str)
for g in LEAD:
    hit = J[gn == g]
    if len(hit):
        r = hit.iloc[0]
        ax_a.annotate(g, (r.log2FoldChange, r.log2FoldChange_sv),
                      textcoords="offset points", xytext=(7, -4), fontsize=6,
                      fontstyle="italic", color="0.15", zorder=6,
                      arrowprops=dict(arrowstyle="-", lw=0.4, color="0.55",
                                      shrinkA=0, shrinkB=2))
        ax_a.scatter([r.log2FoldChange], [r.log2FoldChange_sv], s=12,
                     facecolors="none", edgecolors="0.15", linewidths=0.6, zorder=5)
rho = J[["log2FoldChange", "log2FoldChange_sv"]].corr(method="spearman").iloc[0, 1]
# the denominator matters: genes without an adjusted P in either model are
# excluded, so the category counts are over evaluable pairs, not all 16,532
ax_a.text(0.03, 0.95, f"Spearman $\\rho$ = {rho:.2f}\n{len(J):,} genes with\n"
          "estimates in both models", transform=ax_a.transAxes,
          fontsize=6.5, color="0.3", va="top", linespacing=1.4)
ax_a.set_xlabel("log$_2$ fold change, baseline model")
ax_a.set_ylabel("log$_2$ fold change, + surrogate variables")
ax_a.set_xlim(-lim, lim); ax_a.set_ylim(-lim, lim)
ax_a.set_title("Host", pad=5, fontsize=8.5)
ax_a.legend(loc="lower right", markerscale=2.6, handletextpad=0.2,
            borderpad=0.15, labelspacing=0.25)
panel(ax_a, "a", x=-0.19)

# --- panel b: parasite transcripts with 95% CI -------------------------
pb = pd.read_csv(data("pf_de_baseline.csv"), index_col=0)
ps = pd.read_csv(data("pf_de_sva.csv"), index_col=0)
CORE = ["PfKE01_090007150", "PfKE01_130026100", "PfKE01_060016500",
        "PfKE01_120034200", "PfKE01_130065300", "PfKE01_140017300",
        "PfKE01_080024800"]
sig = pb[pb.padj < 0.05].sort_values("log2FoldChange", ascending=False).index
sens = [g for g in sig if g not in CORE]
order = list(reversed(sens)) + [None] + list(reversed(CORE))
NAMES = {"PfKE01_090007150": "090007150", "PfKE01_130026100": "SPB (130026100)",
         "PfKE01_060016500": "H3 (060016500)", "PfKE01_080024800": "PLP5 (080024800)",
         "PfKE01_090009800": "RhopH3 (090009800)", "PfKE01_070010900": "RAMA (070010900)",
         "PfKE01_120006100": "VAR2CSA (120006100)", "PfKE01_050029600": "SMC6 (050029600)",
         "PfKE01_030006700": "PRP46 (030006700)"}
MOD = {"Baseline": "#333333", "+ SVs": "#7FA8CC"}
yt, yl = [], []
for y, g in enumerate(order):
    if g is None:
        ax_b.axhline(y, color="0.8", lw=0.6, ls=(0, (2, 2))); continue
    yt.append(y); yl.append(NAMES.get(g, g.replace("PfKE01_", "")))
    for res, lab, dy in ((pb, "Baseline", -0.17), (ps, "+ SVs", 0.17)):
        lfc, se, fdr = res.loc[g, "log2FoldChange"], res.loc[g, "lfcSE"], res.loc[g, "padj"]
        ax_b.plot([lfc - 1.96 * se, lfc + 1.96 * se], [y + dy, y + dy],
                  color=MOD[lab], lw=0.8, zorder=2)
        ax_b.scatter([lfc], [y + dy], s=14, zorder=3,
                     facecolors=MOD[lab] if fdr < 0.05 else "white",
                     edgecolors=MOD[lab], linewidths=0.8)
ax_b.axvline(0, color="0.75", lw=0.6)
ax_b.set_yticks(yt); ax_b.set_yticklabels(yl, fontsize=6)
ax_b.set_ylim(-0.8, len(order) - 0.2)
ax_b.set_xlabel("log$_2$ fold change (SMA / non-SMA)")
ax_b.set_title("Parasite", pad=5, fontsize=8.5)
ncore, ntot = len(CORE), len(order)
ax_b.text(1.01, 1 - (ncore / 2) / ntot, "Robust core", transform=ax_b.transAxes,
          rotation=270, va="center", fontsize=6.5, color="0.35")
ax_b.text(1.01, (len(sens) / 2) / ntot, "SV-sensitive", transform=ax_b.transAxes,
          rotation=270, va="center", fontsize=6.5, color="0.35")
hb = [plt.Line2D([], [], marker="o", ls="-", color=MOD[k], mfc=MOD[k], ms=4, label=k)
      for k in MOD]
hb.append(plt.Line2D([], [], marker="o", ls="", mfc="white", mec="0.4", ms=4,
                     label="FDR $\\geq$ 0.05"))
ax_b.legend(handles=hb, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3,
            handletextpad=0.25, columnspacing=1.0, handlelength=1.2)
panel(ax_b, "b", x=-0.42)

print(save(fig, "FigS2_SV_robustness"))
