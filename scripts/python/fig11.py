"""Figure 11 - pathway-level host-parasite coordination."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.stats import spearmanr
from paths import data, FIGDIR
from figstyle import setup, save, panel, SMA, NONSMA

setup()

pc = pd.read_csv(data("pathway_parasite_residual_correlations.csv"))
pc = pc[pc.level == "primary"]
cd = pd.read_csv(data("coordination_decomposition.csv"))
feat = pd.read_csv(data("integration_features_primary55.csv"), index_col=0)
meta = pd.read_csv(data("pf_meta_primary.csv"), index_col=0).loc[feat.index]

PATH = ["INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "HEME_METABOLISM",
        "HYPOXIA", "NOTCH_SIGNALING", "ADIPOGENESIS", "APICAL_JUNCTION",
        "MYOGENESIS", "XENOBIOTIC_METABOLISM"]
PARA = ["090007150", "PLP5 (080024800)", "140017300", "130065300",
        "SPB (130026100)", "H3 (060016500)", "120034200", "CORE_SCORE"]

M = pc.pivot(index="host", columns="parasite", values="rho").loc[PATH, PARA]
F = pc.pivot(index="host", columns="parasite", values="FDR").loc[PATH, PARA]
W = pc.pivot(index="host", columns="parasite", values="p_FWER_perm").loc[PATH, PARA]

fig = plt.figure(figsize=(7.5, 4.6))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.35, 1.0],
              height_ratios=[1, 1], wspace=0.95, hspace=0.75)
ax_a = fig.add_subplot(gs[:, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, 1])

# --- panel a: residual correlation heatmap -----------------------------
im = ax_a.imshow(M.values, cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto")
ax_a.set_xticks(range(len(PARA)))
ax_a.set_xticklabels([("Composite core score" if c == "CORE_SCORE" else c)
                      for c in PARA], rotation=45, ha="right", fontsize=6.5)
ax_a.set_yticks(range(len(PATH)))
NICE = {"INTERFERON_ALPHA_RESPONSE": "Interferon-\u03b1 response",
        "INTERFERON_GAMMA_RESPONSE": "Interferon-\u03b3 response",
        "HEME_METABOLISM": "Heme metabolism", "HYPOXIA": "Hypoxia",
        "NOTCH_SIGNALING": "Notch signaling", "ADIPOGENESIS": "Adipogenesis",
        "APICAL_JUNCTION": "Apical junction", "MYOGENESIS": "Myogenesis",
        "XENOBIOTIC_METABOLISM": "Xenobiotic metabolism"}
ax_a.set_yticklabels([NICE.get(p, p.replace("_", " ").capitalize()) for p in PATH],
                     fontsize=6.5)
for i in range(len(PATH)):
    for j in range(len(PARA)):
        r = M.values[i, j]
        mark = ("**" if W.values[i, j] < 0.05 else
                "*" if F.values[i, j] < 0.05 else
                "+" if F.values[i, j] < 0.10 else "")
        ax_a.text(j, i - 0.08, f"{r:.2f}", ha="center", va="center", fontsize=5.6,
                  color="white" if abs(r) > 0.42 else "0.15")
        if mark:
            ax_a.text(j, i + 0.28, mark, ha="center", va="center", fontsize=6.5,
                      color="white" if abs(r) > 0.42 else "0.15")
ax_a.set_xticks(np.arange(-0.5, len(PARA)), minor=True)
ax_a.set_yticks(np.arange(-0.5, len(PATH)), minor=True)
ax_a.grid(which="minor", color="white", lw=0.8)
ax_a.tick_params(which="minor", length=0)
for s in ax_a.spines.values():
    s.set_visible(False)
ax_a.set_title("Host pathway scores vs parasite core features", pad=6, fontsize=8.5)
ax_a.set_xlabel("Parasite robust-core feature", labelpad=6)
# narrower bar, tighter to panel a: it previously ran into the
# y-axis labels of panel c
cb = fig.colorbar(im, ax=ax_a, fraction=0.022, pad=0.012)
cb.set_label("Residual $\\rho$", fontsize=7)
cb.ax.tick_params(labelsize=6.5)
cb.outline.set_linewidth(0.5)
ax_a.text(0.0, -0.30, "+ FDR < 0.10   * FDR < 0.05   ** permutation FWER < 0.05",
          transform=ax_a.transAxes, fontsize=6.3, color="0.35")
panel(ax_a, "a", x=-0.34, y=1.02)

# --- panel b: IFN-gamma score vs SPB, both residualised ----------------
D = pd.DataFrame({"pheno": (meta.SMA == 1).astype(float),
                  "sex": (meta.Sex == "MALE").astype(float),
                  "HbAS": (meta["genetic variants"] == "HbAS").astype(float)},
                 index=feat.index)
Xd = np.column_stack([np.ones(len(D)), D.values])

def resid(v):
    b, *_ = np.linalg.lstsq(Xd, v.values, rcond=None)
    return v.values - Xd @ b

rx = resid(feat["INTERFERON_GAMMA_RESPONSE"])
ry = resid(feat["SPB (130026100)"])
is_sma = (meta.SMA == 1).values
ax_b.scatter(rx[~is_sma], ry[~is_sma], s=10, c=NONSMA, linewidths=0.3,
             edgecolors="white", zorder=3, label="non-SMA")
ax_b.scatter(rx[is_sma], ry[is_sma], s=10, c=SMA, linewidths=0.3,
             edgecolors="white", zorder=3, label="SMA")
z = np.polyfit(rx, ry, 1)
xs = np.linspace(rx.min(), rx.max(), 50)
ax_b.plot(xs, np.polyval(z, xs), color="0.4", lw=0.8, zorder=2)
rho_b = spearmanr(rx, ry).statistic
ax_b.set_xlabel("Host interferon-$\\gamma$ score (residual)")
ax_b.set_ylabel("Parasite $SPB$ (residual)")
ax_b.set_title("Interferon-$\\gamma$ vs $SPB$", pad=5, fontsize=8.5)
ax_b.text(0.03, 0.05, f"$\\rho$ = {rho_b:.2f}", transform=ax_b.transAxes,
          fontsize=7, color="0.3")
ax_b.legend(loc="upper right", handletextpad=0.2, borderpad=0.1, labelspacing=0.2)
panel(ax_b, "b", x=-0.30, y=1.04)

# --- panel c: stepwise adjustment --------------------------------------
STEPS = ["Phenotype, sex, HbAS", "+ host neutrophils", "+ host reticulocytes",
         "+ parasite maturity", "+ parasite read depth", "All of the above"]
PAIRS = {"HYPOXIA ~ SPB (130026100)": ("Hypoxia $\\sim$ $SPB$", "#B2182B"),
         "INTERFERON_GAMMA_RESPONSE ~ SPB (130026100)": ("IFN-$\\gamma$ $\\sim$ $SPB$", "#2166AC")}
for pair, (lab, col) in PAIRS.items():
    sub = cd[cd.pair == pair].set_index("adjustment").loc[STEPS]
    y = np.arange(len(STEPS))[::-1]
    filled = sub["p"].values < 0.05
    ax_c.scatter(sub["rho"].values[filled], y[filled], s=20, c=col, zorder=3, label=lab)
    ax_c.scatter(sub["rho"].values[~filled], y[~filled], s=20, facecolors="white",
                 edgecolors=col, linewidths=0.9, zorder=3)
ax_c.axvline(0, color="0.75", lw=0.6)
ax_c.set_yticks(np.arange(len(STEPS))[::-1])
ax_c.set_yticklabels(STEPS, fontsize=6.5)
ax_c.set_xlabel("Residual Spearman $\\rho$")
ax_c.set_title("Stepwise adjustment", pad=5, fontsize=8.5)
ax_c.set_xlim(-0.62, 0.08)
h, l = ax_c.get_legend_handles_labels()
h.append(plt.Line2D([], [], marker="o", ls="", mfc="white", mec="0.35", ms=4))
l.append("$P \\geq$ 0.05")
ax_c.legend(handles=h, labels=l, loc="upper center", bbox_to_anchor=(0.45, -0.38),
            ncol=3, handletextpad=0.25, columnspacing=1.0)
panel(ax_c, "c", x=-0.30, y=1.04)

print(save(fig, "Fig11_pathway_integration"))
