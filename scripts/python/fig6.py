"""Figure 6 - whole-blood cell composition and composition-adjusted host effects."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from paths import data, FIGDIR
from figstyle import setup, save, panel, SMA, NONSMA

setup()

sv = pd.read_csv(data("SV_vs_cell_scores_spearman.csv"), index_col=0)
de = pd.read_csv(data("host_DE_composition_adjusted.csv"))
cs = pd.read_csv(data("cell_scores_primary55.csv"), index_col=0)
st = pd.read_csv(data("cell_scores_vs_SMA.csv"), index_col=0)

CELLS = list(sv.columns)
MODELS = [("lfc_base", "padj_base", "Baseline", "#333333"),
          ("lfc_M1_leukocyte", "padj_M1_leukocyte", "+ leucocytes", "#E8A33D"),
          ("lfc_M2_plus_retic", "padj_M2_plus_retic", "+ leuco. + retic.", "#B2182B")]
LEAD = ["FAM83A", "SLC6A19", "CA1", "CA2", "TMCC2", "SLC2A1", "NOTCH3",
        "DEPP1", "CITED2", "GBP1"]

fig = plt.figure(figsize=(7.2, 6.6))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.25],
              width_ratios=[1.15, 1.0], wspace=0.48, hspace=0.52)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
gs_c = gs[1, :].subgridspec(2, 4, wspace=0.55, hspace=0.62)

# --- panel a: SVs vs cell-marker scores --------------------------------
im = ax_a.imshow(sv.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
ax_a.set_xticks(range(len(CELLS)))
ax_a.set_xticklabels([c.replace("_", " ") for c in CELLS], rotation=45,
                     ha="right", fontsize=6.5)
ax_a.set_yticks(range(len(sv)))
ax_a.set_yticklabels(sv.index, fontsize=7)
for i in range(sv.shape[0]):
    for j in range(sv.shape[1]):
        v = sv.values[i, j]
        ax_a.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.8,
                  color="white" if abs(v) > 0.6 else "0.15")
ax_a.set_xticks(np.arange(-0.5, len(CELLS)), minor=True)
ax_a.set_yticks(np.arange(-0.5, len(sv)), minor=True)
ax_a.grid(which="minor", color="white", lw=0.8)
ax_a.tick_params(which="minor", length=0)
for s in ax_a.spines.values():
    s.set_visible(False)
ax_a.set_title("Host surrogate variables vs cell-marker scores", pad=6, fontsize=8.5)
cb = fig.colorbar(im, ax=ax_a, fraction=0.045, pad=0.02)
cb.set_label("Spearman $\\rho$", fontsize=7)
cb.ax.tick_params(labelsize=6.5); cb.outline.set_linewidth(0.5)
panel(ax_a, "a", x=-0.16, y=1.05)

# --- panel b: lead genes under three models ----------------------------
sub = de[de.symbol.isin(LEAD)].set_index("symbol").loc[LEAD[::-1]]
y = np.arange(len(sub))
off = np.linspace(-0.22, 0.22, len(MODELS))
for (lc, pc, lab, col), o in zip(MODELS, off):
    v, f = sub[lc].values, sub[pc].values
    sig = f < 0.05
    ax_b.scatter(v[sig], y[sig] + o, s=17, c=col, zorder=3, linewidths=0)
    ax_b.scatter(v[~sig], y[~sig] + o, s=17, facecolors="white", edgecolors=col,
                 linewidths=0.8, zorder=3)
ax_b.axvline(0, color="0.75", lw=0.6)
ax_b.set_yticks(y); ax_b.set_yticklabels(sub.index, fontsize=6.5, fontstyle="italic")
ax_b.set_ylim(-0.7, len(sub) - 0.3)
ax_b.set_xlabel("log$_2$ fold change (SMA / non-SMA)")
ax_b.set_title("Lead host genes under adjustment", pad=6, fontsize=8.5)
h = [plt.Line2D([], [], marker="o", ls="", mfc=c, mec=c, ms=4, label=l)
     for _, _, l, c in MODELS]
h.append(plt.Line2D([], [], marker="o", ls="", mfc="white", mec="0.4", ms=4,
                    label="FDR $\\geq$ 0.05"))
ax_b.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
            handletextpad=0.25, columnspacing=1.0, labelspacing=0.35)
panel(ax_b, "b", x=-0.26, y=1.05)

# --- panel c: marker scores by phenotype -------------------------------
is_sma = (cs.SMA == "SMA").values
for k, cell in enumerate(CELLS):
    ax = fig.add_subplot(gs_c[k // 4, k % 4])
    groups = [cs[cell].values[~is_sma], cs[cell].values[is_sma]]
    bp = ax.boxplot(groups, widths=0.58, patch_artist=True, showfliers=False,
                    medianprops=dict(color="0.2", lw=0.9),
                    whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                    boxprops=dict(lw=0.6))
    for b, c in zip(bp["boxes"], [NONSMA, SMA]):
        b.set_facecolor(c); b.set_alpha(0.6)
    rng = np.random.default_rng(k)
    for j, m in enumerate([~is_sma, is_sma]):
        ax.scatter(1 + j + rng.uniform(-0.15, 0.15, m.sum()), cs[cell].values[m],
                   s=3.5, c="0.25", zorder=3, linewidths=0)
    ax.set_xticks([1, 2]); ax.set_xticklabels(["non-SMA", "SMA"], fontsize=6)
    ax.tick_params(axis="y", labelsize=6)
    r = st.loc[cell]
    ax.set_title(f"{cell.replace('_', ' ')}\n$P$={r.p:.2g}  FDR={r.FDR:.2f}",
                 fontsize=6.8, pad=3)
    if k % 4 == 0:
        ax.set_ylabel("Marker score\n(mean log$_2$ CPM)", fontsize=6.8)
    if k == 0:
        panel(ax, "c", x=-0.55, y=1.30)

print(save(fig, "Fig6_cell_composition"))
