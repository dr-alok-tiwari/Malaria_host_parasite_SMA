"""Figure 9 - parasite developmental maturity and maturity-adjusted DE."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy.stats import spearmanr
from paths import data, FIGDIR
from figstyle import setup, save, panel, SMA, NONSMA, MODEL

setup()

C = pd.read_csv(data("maturity_corr.csv"), index_col=0)
binmeta = pd.read_csv(data("binmeta.csv"), index_col=0)
idx = pd.read_csv(data("maturity_index.csv"), index_col=0).iloc[:, 0]
meta = pd.read_csv(data("pf_meta_primary.csv"), index_col=0).loc[C.index]
base = pd.read_csv(data("pf_de_baseline.csv"), index_col=0)
mat = pd.read_csv(data("pf_de_maturity.csv"), index_col=0)
sva = pd.read_csv(data("pf_de_sva.csv"), index_col=0)

# Panel d is driven by the deposited 21-transcript adjustment table, the same
# source as Table 4, so that the filled/open symbols cannot disagree with the
# table or the text. (The independent maturity refit puts PfKE01_130042200 at
# FDR 0.043 rather than 0.070; the deposited run is authoritative.)
_dep = pd.read_csv(data("parasite_21_genes_stage_adjusted.csv")
                   ).set_index("gene_id")
base = pd.DataFrame({"log2FoldChange": _dep.lfc_base, "padj": _dep.padj_base})
sva = pd.DataFrame({"log2FoldChange": _dep.lfc_sva, "padj": _dep.padj_sva})
mat = pd.DataFrame({"log2FoldChange": _dep.lfc_stage, "padj": _dep.padj_stage})
sv = pd.read_csv(data("parasite_svs.csv"), index_col=0).loc[C.index]
counts = pd.read_csv(data("pf_counts_primary.csv"), index_col=0)

is_sma = (meta.SMA == 1).values
pt = binmeta["pseudotime"].values
STAGE_BAND = {"ring": "#FDEBD9", "early_troph": "#FBD3B4",
              "late_troph": "#F3A683", "schizont": "#D98880"}

fig = plt.figure(figsize=(7.2, 5.2))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.1],
              height_ratios=[1, 1], wspace=0.75, hspace=0.95)
ax_a = fig.add_subplot(gs[0, 0])
sub = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], wspace=0.95)
ax_b = fig.add_subplot(sub[0, 0])
ax_c = fig.add_subplot(sub[0, 1])
ax_d = fig.add_subplot(gs[:, 1])

# --- panel a: correlation of each sample with the 20 pseudotime bins ----
# Plotted against bin index: on the original log pseudotime axis the tick
# labels (2x10^-1, 3x10^-1, 4x10^-1 ...) collided and were unreadable.
nb = len(binmeta)
xb = np.arange(1, nb + 1)
for i, b in enumerate(binmeta.index):
    ax_a.axvspan(i + 0.5, i + 1.5, color=STAGE_BAND[binmeta.major_stage[b]],
                 lw=0, zorder=0)
for s_, sma in zip(C.index, is_sma):
    ax_a.plot(xb, C.loc[s_].values, lw=0.7, alpha=0.85 if sma else 0.55,
              color=SMA if sma else NONSMA, zorder=3 if sma else 2)
ax_a.set_xlabel("Malaria Cell Atlas pseudotime bin")
ax_a.set_ylabel("Spearman $\\rho$ with sample")
ax_a.set_title("Correlation with the asexual cycle", pad=7)
ax_a.set_xlim(0.5, nb + 0.5)
ax_a.set_xticks([1, 5, 10, 15, 20])
panel(ax_a, "a", x=-0.22)

# --- panel b: trophozoite-shift index by phenotype ----------------------
libsize = counts.sum(axis=0)
low = libsize < 0.2 * libsize.median()
groups = [idx[~is_sma].values, idx[is_sma].values]
bp = ax_b.boxplot(groups, widths=0.55, patch_artist=True, showfliers=False,
                  medianprops=dict(color="0.2", lw=0.9),
                  whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                  boxprops=dict(lw=0.6))
for pt_, col in zip(bp["boxes"], [NONSMA, SMA]):
    pt_.set_facecolor(col); pt_.set_alpha(0.55)
rng = np.random.default_rng(0)
for k, mask in enumerate([~is_sma, is_sma]):
    xj = 1 + k + rng.uniform(-0.14, 0.14, mask.sum())
    lo = low.values[mask]
    ax_b.scatter(xj[~lo], idx[mask].values[~lo], s=5, c="0.25", zorder=3, linewidths=0)
    ax_b.scatter(xj[lo], idx[mask].values[lo], s=16, marker="x", c="0.25",
                 zorder=3, linewidths=0.7)
ax_b.set_xticks([1, 2])
ax_b.set_xticklabels([f"non-SMA\n(n = {(~is_sma).sum()})", f"SMA\n(n = {is_sma.sum()})"], fontsize=6.5)
ax_b.set_ylabel("Trophozoite-shift index")
ax_b.set_title("Maturity by phenotype", pad=7, fontsize=8.5)
ax_b.set_ylim(idx.min() - 0.02, idx.max() + 0.09)
ax_b.text(0.02, 0.97, "adjusted $P$ = 0.24", transform=ax_b.transAxes,
          ha="left", va="top", fontsize=7, color="0.3")
panel(ax_b, "b", x=-0.42, y=1.12)

# --- panel c: parasite SV1 against the maturity index --------------------
rho_c = spearmanr(sv["SV1"], idx.loc[sv.index]).statistic
ax_c.scatter(idx.loc[sv.index], sv["SV1"], s=9, linewidths=0.3,
             edgecolors="white", c=[SMA if s_ else NONSMA for s_ in is_sma], zorder=3)
z = np.polyfit(idx.loc[sv.index], sv["SV1"], 1)
xs = np.linspace(idx.min(), idx.max(), 50)
ax_c.plot(xs, np.polyval(z, xs), color="0.4", lw=0.8, zorder=2)
ax_c.set_xlabel("Trophozoite-shift index")
ax_c.set_ylabel("Parasite SV1")
ax_c.set_title("SV1 vs maturity", pad=7, fontsize=8.5)
ax_c.text(0.97, 0.95, f"$\\rho$ = {rho_c:.2f}", transform=ax_c.transAxes,
          ha="right", va="top", fontsize=7, color="0.3")
panel(ax_c, "c", x=-0.42, y=1.12)

# --- panel d: baseline vs maturity-adjusted effects ---------------------
CORE = ["PfKE01_090007150", "PfKE01_130026100", "PfKE01_060016500",
        "PfKE01_120034200", "PfKE01_130065300", "PfKE01_140017300",
        "PfKE01_080024800"]
sig = base[base.padj <= 0.05].sort_values("log2FoldChange", ascending=False).index
sens = [g for g in sig if g not in CORE]
order = list(reversed(sens)) + [None] + list(reversed(CORE))

names = {"PfKE01_090007150": "090007150", "PfKE01_130026100": "SPB (130026100)",
         "PfKE01_060016500": "H3 (060016500)", "PfKE01_120034200": "120034200",
         "PfKE01_130065300": "130065300", "PfKE01_140017300": "140017300",
         "PfKE01_080024800": "PLP5 (080024800)", "PfKE01_090009800": "RhopH3 (090009800)",
         "PfKE01_070010900": "RAMA (070010900)", "PfKE01_120006100": "VAR2CSA (120006100)",
         "PfKE01_050029600": "SMC6 (050029600)", "PfKE01_030006700": "PRP46 (030006700)"}

yt, yl = [], []
for y, g in enumerate(order):
    if g is None:
        ax_d.axhline(y, color="0.8", lw=0.6, ls=(0, (2, 2)))
        continue
    yt.append(y); yl.append(names.get(g, g.replace("PfKE01_", "")))
    for res, lab in ((base, "Baseline"), (sva, "+ SVs"), (mat, "+ maturity")):
        fdr = res.loc[g, "padj"]
        ax_d.scatter(res.loc[g, "log2FoldChange"], y, s=18, zorder=3,
                     facecolors=MODEL[lab] if fdr < 0.05 else "white",
                     edgecolors=MODEL[lab], linewidths=0.8)
ax_d.axvline(0, color="0.75", lw=0.6)
ax_d.set_yticks(yt); ax_d.set_yticklabels(yl, fontsize=6.5)
ax_d.set_ylim(-0.7, len(order) - 0.3)
ax_d.set_xlabel("log$_2$ fold change (SMA / non-SMA)")
ax_d.set_title("Parasite differential expression under adjustment", pad=4)
ncore = len(CORE); ntot = len(order)
ax_d.text(1.01, 1 - (ncore / 2) / ntot, "Robust core", transform=ax_d.transAxes,
          rotation=270, va="center", fontsize=7, color="0.35")
ax_d.text(1.01, (len(sens) / 2) / ntot, "Adjustment-sensitive", transform=ax_d.transAxes,
          rotation=270, va="center", fontsize=7, color="0.35")
panel(ax_d, "d", x=-0.42)

# --- legends -----------------------------------------------------------
ax_a.legend(handles=[plt.Line2D([], [], color=SMA, lw=1.2, label="SMA"),
                     plt.Line2D([], [], color=NONSMA, lw=1.2, label="non-SMA")],
            loc="lower left", handlelength=1.4, borderpad=0.1, labelspacing=0.25)
ax_d.legend(handles=[plt.Line2D([], [], marker="o", ls="", mfc=MODEL["Baseline"],
                                mec=MODEL["Baseline"], ms=4, label="Baseline"),
                     plt.Line2D([], [], marker="o", ls="", mfc=MODEL["+ SVs"],
                                mec=MODEL["+ SVs"], ms=4, label="+ SVs"),
                     plt.Line2D([], [], marker="o", ls="", mfc=MODEL["+ maturity"],
                                mec=MODEL["+ maturity"], ms=4, label="+ maturity"),
                     plt.Line2D([], [], marker="o", ls="", mfc="white", mec="0.35",
                                ms=4, label="FDR $\\geq$ 0.05")],
            loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=4,
            handletextpad=0.3, columnspacing=1.4)
bands = [plt.Rectangle((0, 0), 1, 1, fc=STAGE_BAND[s_], ec="none",
                       label=s_.replace("_", " ").replace("troph", "trophozoite"))
         for s_ in ["ring", "early_troph", "late_troph", "schizont"]]
fig.legend(handles=bands, loc="upper left", bbox_to_anchor=(0.055, 0.525),
           ncol=2, handlelength=1.0, handleheight=0.9, columnspacing=0.8,
           labelspacing=0.3, fontsize=6.5)

print(save(fig, "Fig9_parasite_maturity"))
