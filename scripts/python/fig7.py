"""Figure 7 - robustness of Hallmark pathway signals across six analyses."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from paths import data, FIGDIR
from figstyle import setup, save

setup()

fg = pd.read_csv(data("fgsea_Hallmark.csv"), index_col=0)
ca = pd.read_csv(data("camera_Hallmark.csv"), index_col=0)
cc = pd.read_csv(data("camera_hallmark_composition_adjusted.csv"), index_col=0)

COLS = [
    ("fgsea\nbaseline", fg["padj_base"], np.sign(fg["NES_base"])),
    ("fgsea\n+ SVs", fg["padj_sva"], np.sign(fg["NES_sva"])),
    ("CAMERA\nbaseline", ca["FDR_base"], ca["direction_base"].map({"Up": 1, "Down": -1})),
    ("CAMERA\n+ SVs", ca["FDR_sva"], ca["direction_sva"].map({"Up": 1, "Down": -1})),
    ("CAMERA\n+ leuko", cc["FDR_M1"], cc["dir_M1"].map({"Up": 1, "Down": -1})),
    ("CAMERA\n+ leuko\n+ retic", cc["FDR_M2"], cc["dir_M2"].map({"Up": 1, "Down": -1})),
]

paths = sorted(set().union(*[set(s.index) for _, s, _ in COLS]))
F = pd.DataFrame({lab: s.reindex(paths) for lab, s, _ in COLS})
D = pd.DataFrame({lab: d.reindex(paths) for lab, _, d in COLS})
keep = (F < 0.05).sum(axis=1) >= 2
F, D = F[keep], D[keep]
order = (F < 0.05).sum(axis=1).sort_values(kind="stable").index
F, D = F.loc[order], D.loc[order]

signed = -np.log10(F.clip(lower=1e-12)) * D
size = (-np.log10(F.clip(lower=1e-12))).clip(upper=12)

fig, ax = plt.subplots(figsize=(7.2, 0.20 * len(F) + 2.0))
xs, ys = np.meshgrid(np.arange(F.shape[1]), np.arange(F.shape[0]))
sc = ax.scatter(xs.ravel(), ys.ravel(), c=signed.values.ravel(),
                s=(4 + 9 * size.values.ravel()),
                cmap="RdBu_r", vmin=-11, vmax=11,
                edgecolors=np.where((F.values < 0.05).ravel(), "black", "none"),
                linewidths=0.55, zorder=3)
ax.set_xticks(range(F.shape[1]))
ax.set_xticklabels(F.columns, fontsize=6.5)
ax.set_yticks(range(len(F)))
# .title() mangles the MSigDB names (Il6 Jak Stat3, Tgf Beta, Pi3K Akt Mtor),
# so acronyms and Greek letters are spelled out explicitly.
FIX = {
    "IL6_JAK_STAT3_SIGNALING": "IL6\u2013JAK\u2013STAT3 signaling",
    "PI3K_AKT_MTOR_SIGNALING": "PI3K\u2013AKT\u2013mTOR signaling",
    "TGF_BETA_SIGNALING": "TGF-\u03b2 signaling",
    "WNT_BETA_CATENIN_SIGNALING": "WNT\u2013\u03b2-catenin signaling",
    "UV_RESPONSE_DN": "UV response (down)",
    "UV_RESPONSE_UP": "UV response (up)",
    "KRAS_SIGNALING_DN": "KRAS signaling (down)",
    "KRAS_SIGNALING_UP": "KRAS signaling (up)",
    "TNFA_SIGNALING_VIA_NFKB": "TNF\u03b1 signaling via NF-\u03baB",
    "IL2_STAT5_SIGNALING": "IL2\u2013STAT5 signaling",
    "INTERFERON_ALPHA_RESPONSE": "Interferon-\u03b1 response",
    "INTERFERON_GAMMA_RESPONSE": "Interferon-\u03b3 response",
    "REACTIVE_OXYGEN_SPECIES_PATHWAY": "Reactive oxygen species",
    "EPITHELIAL_MESENCHYMAL_TRANSITION": "Epithelial\u2013mesenchymal transition",
    "P53_PATHWAY": "p53 pathway",
    "MYC_TARGETS_V1": "MYC targets V1",
    "MYC_TARGETS_V2": "MYC targets V2",
    "G2M_CHECKPOINT": "G2M checkpoint",
    "E2F_TARGETS": "E2F targets",
    "DNA_REPAIR": "DNA repair",
    "MTORC1_SIGNALING": "mTORC1 signaling",
    "UNFOLDED_PROTEIN_RESPONSE": "Unfolded protein response",
    "ESTROGEN_RESPONSE_EARLY": "Estrogen response (early)",
    "ESTROGEN_RESPONSE_LATE": "Estrogen response (late)",
}
def pretty(p):
    k = p.replace("HALLMARK_", "")
    if k in FIX:
        return FIX[k]
    return k.replace("_", " ").capitalize()
ax.set_yticklabels([pretty(p) for p in F.index], fontsize=6.5)
ax.set_ylim(-0.8, len(F) - 0.2)
ax.set_xlim(-0.6, F.shape[1] - 0.4)
ax.grid(axis="y", color="0.92", lw=0.5, zorder=0)
ax.set_axisbelow(True)
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)

cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
cb.set_label("Signed $-$log$_{10}$ FDR\n(red = higher in SMA)", fontsize=6.8)
cb.ax.tick_params(labelsize=6.5)
cb.outline.set_linewidth(0.5)

h = [plt.scatter([], [], s=4 + 9 * v, c="0.6", edgecolors="none",
                 label=f"{v:.0f}") for v in (1.3, 5, 10)]
leg = ax.legend(handles=h, title="$-$log$_{10}$\nFDR", loc="upper left",
                bbox_to_anchor=(1.26, 0.46), labelspacing=1.0, borderpad=0.4,
                handletextpad=0.8, title_fontsize=6.8, fontsize=6.5)
ax.add_artist(leg)
ax.text(1.26, 0.12, "Black outline:\nFDR < 0.05", transform=ax.transAxes,
        fontsize=6.5, va="top", color="0.3")
ax.set_title("Hallmark pathway robustness across six analyses", pad=8, fontsize=8.5)

n6 = int((F < 0.05).all(axis=1).sum())
print(f"significant in all six: {n6}")
print([p for p in F.index if (F.loc[p] < 0.05).all()])
fig.subplots_adjust(right=0.62)
print(save(fig, "Fig7_hallmark_robustness"))
