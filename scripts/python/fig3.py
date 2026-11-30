"""Figure 3 - sample-level mapping and unsupervised transcriptomic structure.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.stats import spearmanr, mannwhitneyu
from paths import data, FIGDIR
from figstyle import setup, save, panel, SMA, NONSMA

setup()

ac = pd.read_csv(data("analytic_cohort.csv")).set_index("subject_id")
meta = pd.read_csv(data("pf_meta_primary.csv"), index_col=0)

def t_ellipse(ax, x, y, color, level=0.68):
    """Multivariate t 68% ellipse, as stat_ellipse(type = 't', level = 0.68)."""
    if len(x) < 4:
        return
    P = np.column_stack([x, y])
    mu = P.mean(0)
    S = np.cov(P.T)
    vals, vecs = np.linalg.eigh(S)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    from scipy.stats import f as fdist
    n, p = len(P), 2
    r = p * (n - 1) / (n - p) * fdist.ppf(level, p, n - p)
    w, h = 2 * np.sqrt(vals * r)
    ang = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    ax.add_patch(Ellipse(mu, w, h, angle=ang, fill=False, edgecolor=color,
                         lw=0.7, zorder=2))

fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6),
                         gridspec_kw={"wspace": 0.30, "hspace": 0.52})

SPECS = [("host", "Host transcriptome", "host_Total mapping rate",
          "Host mapping rate", "a", "c"),
         ("parasite", "Parasite transcriptome", "parasite_Total mapping rate",
          "Parasite mapping rate", "b", "d")]

for col, (org, title, rate, boxtitle, la, lc) in enumerate(SPECS):
    P = pd.read_csv(data(f"{org}_pca_final.csv"), index_col=0)
    grp = (meta.loc[P.index, "SMA"] == 1).values

    # --- PCA panel -----------------------------------------------------
    ax = axes[0, col]
    for m, c, lab in [(~grp, NONSMA, "non-SMA"), (grp, SMA, "SMA")]:
        t_ellipse(ax, P.PC1.values[m], P.PC2.values[m], c)
        ax.scatter(P.PC1.values[m], P.PC2.values[m], s=16, c=c,
                   edgecolors="0.25", linewidths=0.35, zorder=3, label=lab)
    r = spearmanr(P.PC1, P.depth)
    ps = "$P$ < 0.001" if r.pvalue < 0.001 else f"$P$ = {r.pvalue:.3f}"
    ax.set_xlabel(f"PC1 ({P.ev1.iloc[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({P.ev2.iloc[0]:.1f}%)")
    ax.set_title(title, pad=11, fontsize=8.5)
    ax.text(0.5, 1.015, f"PC1 vs read depth: |$\\rho$| = {abs(r.statistic):.2f}, {ps}",
            transform=ax.transAxes, ha="center", fontsize=6.5, color="0.35")
    if col == 0:
        ax.legend(loc="best", handletextpad=0.2, borderpad=0.15, labelspacing=0.25)
    panel(ax, la, x=-0.20, y=1.06)

    # --- mapping-rate panel --------------------------------------------
    ax = axes[1, col]
    v = 100 * ac.loc[P.index, rate].values
    groups = [v[~grp], v[grp]]
    bp = ax.boxplot(groups, widths=0.44, patch_artist=False, showfliers=False,
                    medianprops=dict(color="0.2", lw=1.0),
                    whiskerprops=dict(lw=0.55), capprops=dict(lw=0.55),
                    boxprops=dict(lw=0.55, color="0.2"))
    rng = np.random.default_rng(col)
    for j, (m, c) in enumerate([(~grp, NONSMA), (grp, SMA)]):
        ax.scatter(1 + j + rng.uniform(-0.15, 0.15, m.sum()), v[m], s=11, c=c,
                   edgecolors="0.3", linewidths=0.25, zorder=3, alpha=0.95)
    pw = mannwhitneyu(v[~grp], v[grp]).pvalue
    ybar = v.max() * 1.10
    ax.plot([1, 2], [ybar, ybar], lw=0.5, color="0.3")
    ax.text(1.5, ybar, f"$P$ = {pw:.3f}", ha="center", va="bottom", fontsize=6.5,
            color="0.2")
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"non-SMA\n(n = {int((~grp).sum())})",
                        f"SMA\n(n = {int(grp.sum())})"], fontsize=6.8)
    ax.set_ylabel("Mapped reads (%)")
    ax.set_ylim(0, ybar * 1.16)
    ax.set_title(boxtitle, pad=5, fontsize=8.5)
    panel(ax, lc, x=-0.20, y=1.04)
    med_n, med_s = np.median(v[~grp]), np.median(v[grp])
    print(f"{org}: non-SMA median {med_n:.1f}%, SMA {med_s:.1f}%, P = {pw:.3f}")

print(save(fig, "Fig3_QC_PCA"))
