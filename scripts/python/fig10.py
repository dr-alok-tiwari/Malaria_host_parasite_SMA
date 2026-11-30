"""Figure 10 - exploratory cross-organism integration (gene level)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN, SMA, NONSMA

setup()

cor = pd.read_csv(data("cross_organism_correlations.csv"))
sc = pd.read_csv(data("cross_organism_scores.csv"), index_col=0)

sig = cor[cor.padj < 0.05].copy()
psym = sig.parasite_symbol.replace(["none", "nan", ""], np.nan)
psym = psym.fillna(sig.parasite_gene_id.str.replace("PfKE01_", "Pf", regex=False))
sig["label"] = sig.host_symbol + "\u2013" + psym
sig = sig.sort_values("rho")

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 3.4),
                                 gridspec_kw={"width_ratios": [1.0, 1.15],
                                              "wspace": 0.34})

# --- panel a: organism-level composite scores --------------------------
is_sma = (sc.condition == "SMA").values
for m, c, lab in [(~is_sma, NONSMA, "non-SMA"), (is_sma, SMA, "SMA")]:
    ax_a.scatter(sc.host_severity_score[m], sc.parasite_severity_score[m],
                 s=16, c=c, edgecolors="0.25", linewidths=0.35, zorder=3, label=lab)
z = np.polyfit(sc.host_severity_score, sc.parasite_severity_score, 1)
xs = np.linspace(sc.host_severity_score.min(), sc.host_severity_score.max(), 50)
ax_a.plot(xs, np.polyval(z, xs), color="0.35", lw=0.9, zorder=2)
r_raw = spearmanr(sc.host_severity_score, sc.parasite_severity_score)
ax_a.set_xlabel("Host SMA-signed composite score")
ax_a.set_ylabel("Parasite SMA-signed composite score")
ax_a.set_title("Cross-organism composite scores", pad=13, fontsize=8.5)
ax_a.text(0.5, 1.015, f"raw $\\rho$ = {r_raw.statistic:.3f}, $P$ < 0.001; "
          "residualised $\\rho$ = 0.321, $P$ = 0.017",
          transform=ax_a.transAxes, ha="center", fontsize=6.3, color="0.35")
ax_a.legend(loc="upper left", handletextpad=0.2, borderpad=0.15, labelspacing=0.25)
panel(ax_a, "a", x=-0.24, y=1.09)

# --- panel b: strongest residual gene-pair correlations ----------------
y = np.arange(len(sig))
cols = [UP if r > 0 else DOWN for r in sig.rho]
ax_b.barh(y, sig.rho.values, color=cols, height=0.68, lw=0)
ax_b.axvline(0, color="0.5", lw=0.6)
ax_b.set_yticks(y)
ax_b.set_yticklabels(sig.label, fontsize=6.3, fontstyle="italic")
ax_b.set_xlabel("Residual Spearman $\\rho$")
ax_b.set_title(f"{len(sig)} of {len(cor)} pairs at FDR < 0.05", pad=5, fontsize=8.5)
ax_b.set_xlim(-0.66, 0.60)
ax_b.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=DOWN, label="Negative"),
                     plt.Rectangle((0, 0), 1, 1, fc=UP, label="Positive")],
            loc="lower right", handlelength=1.0, borderpad=0.15, labelspacing=0.25)
panel(ax_b, "b", x=-0.42, y=1.09)

print(f"raw rho {r_raw.statistic:.3f} P={r_raw.pvalue:.2e}; n sig {len(sig)}")
print(save(fig, "Fig10_cross_organism"))
