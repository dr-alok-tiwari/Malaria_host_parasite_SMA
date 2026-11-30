"""Supplementary Figure S3 - inferred transcription-factor activity (decoupleR / DoRothEA)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN, SMA, NONSMA

setup()

tf = pd.read_csv(data("TF_activity_contrast.csv"), index_col=0)
per = pd.read_csv(data("TF_activity_per_sample_scores.csv"))
meta = pd.read_csv(data("pf_meta_primary.csv"), index_col=0)

MODELS = [("score.baseline", "FDR.baseline", "Baseline", "#333333"),
          ("score.SVs", "FDR.SVs", "+ SVs", "#7FA8CC"),
          ("score.leukocytes", "FDR.leukocytes", "+ leucocytes", "#E8A33D"),
          ("score.leuko_retic", "FDR.leuko_retic", "+ leuco. + retic.", "#B2182B")]

expr = tf[tf.tf_expressed]
top = expr.reindex(expr["score.baseline"].abs().sort_values(ascending=False).index)[:18]
top = top.iloc[::-1]

PRESPEC = ["STAT1", "STAT2", "IRF1", "IRF9", "KLF1", "NFE2", "HIF1A",
           "MYC", "GATA1", "TAL1", "SPI1", "FOXO3", "CEBPB", "ATF4"]

fig = plt.figure(figsize=(7.2, 6.8))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.0],
              height_ratios=[1.25, 1.0], wspace=0.55, hspace=0.62)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, :])

# --- panel a: most strongly altered expressed regulators ---------------
y = np.arange(len(top))
vals = top["score.baseline"].values
cols = [UP if v > 0 else DOWN for v in vals]
alpha = [1.0 if r else 0.42 for r in top["robust"].values]
for yi, v, c, al in zip(y, vals, cols, alpha):
    ax_a.barh(yi, v, color=c, alpha=al, height=0.72, lw=0)
ax_a.axvline(0, color="0.5", lw=0.6)
ax_a.set_yticks(y)
ax_a.set_yticklabels(top.index, fontsize=6.5, fontstyle="italic")
ax_a.set_xlabel("Activity $t$-score (SMA vs non-SMA)")
ax_a.set_title("Most altered regulators expressed in blood", pad=5, fontsize=8.5)
ax_a.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=UP, label="Higher in SMA"),
                     plt.Rectangle((0, 0), 1, 1, fc=DOWN, label="Lower in SMA"),
                     plt.Rectangle((0, 0), 1, 1, fc="0.45", alpha=0.42,
                                   label="not robust")],
            loc="upper center", bbox_to_anchor=(0.5, -0.155), ncol=3,
            handlelength=1.0, borderpad=0.1, labelspacing=0.3, columnspacing=1.0)
panel(ax_a, "a", x=-0.26, y=1.02)

# --- panel b: pre-specified regulators under four models ---------------
pres = [t for t in PRESPEC if t in tf.index][::-1]
yb = np.arange(len(pres))
off = np.linspace(-0.27, 0.27, len(MODELS))
for (sc, fd, lab, col), o in zip(MODELS, off):
    s = tf.loc[pres, sc].values
    f = tf.loc[pres, fd].values
    sig = f < 0.05
    ax_b.scatter(s[sig], yb[sig] + o, s=16, c=col, zorder=3, linewidths=0)
    ax_b.scatter(s[~sig], yb[~sig] + o, s=16, facecolors="white", edgecolors=col,
                 linewidths=0.8, zorder=3)
ax_b.axvline(0, color="0.5", lw=0.6)
ax_b.set_yticks(yb)
ax_b.set_yticklabels(pres, fontsize=6.5, fontstyle="italic")
ax_b.set_ylim(-0.7, len(pres) - 0.3)
ax_b.set_xlabel("Activity $t$-score (SMA vs non-SMA)")
ax_b.set_title("Pre-specified regulators", pad=5, fontsize=8.5)
h = [plt.Line2D([], [], marker="o", ls="", mfc=c, mec=c, ms=4, label=l)
     for _, _, l, c in MODELS]
h.append(plt.Line2D([], [], marker="o", ls="", mfc="white", mec="0.4", ms=4,
                    label="FDR $\\geq$ 0.05"))
ax_b.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.155), ncol=3,
            handletextpad=0.25, columnspacing=1.0, labelspacing=0.35)
panel(ax_b, "b", x=-0.26, y=1.02)

# --- panel c: per-sample activity for the panel-a regulators -----------
mat = per.pivot(index="source", columns="sid", values="Freq")
sel = [t for t in top.index[::-1] if t in mat.index]
order = list(meta.index[meta.SMA == 0]) + list(meta.index[meta.SMA == 1])
order = [s for s in order if s in mat.columns]
Z = mat.loc[sel, order]
Z = Z.sub(Z.mean(axis=1), axis=0).div(Z.std(axis=1), axis=0)
im = ax_c.imshow(Z.values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
ax_c.set_yticks(range(len(sel)))
ax_c.set_yticklabels(sel, fontsize=6, fontstyle="italic")
ax_c.set_xticks([])
nn = int((meta.SMA == 0).sum())
ax_c.axvline(nn - 0.5, color="black", lw=0.9)
ax_c.text(nn / 2, -1.6, f"non-SMA (n = {nn})", ha="center", fontsize=7)
ax_c.text(nn + (len(order) - nn) / 2, -1.6,
          f"SMA (n = {len(order) - nn})", ha="center", fontsize=7)
ax_c.set_xlabel("Participants")
ax_c.set_title("Per-sample regulator activity (row-standardised)", pad=20, fontsize=8.5)
cb = fig.colorbar(im, ax=ax_c, fraction=0.018, pad=0.015)
cb.set_label("z-score", fontsize=7)
cb.ax.tick_params(labelsize=6.5)
cb.outline.set_linewidth(0.5)
for s in ax_c.spines.values():
    s.set_visible(False)
panel(ax_c, "c", x=-0.075, y=1.06)

print(save(fig, "FigS3_TF_activity"))
