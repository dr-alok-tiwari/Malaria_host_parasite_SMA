"""Supplementary Figure S1 - GO BP over-representation, sensitivity background
(all expressed genes, n = 16,510)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN

setup()

g = pd.read_csv(data("host_go_enrichment.csv"))
sig = g[g.padj < 0.05]

def wrap(s, n=38):
    out, line = [], ""
    for w in s.split():
        if len(line) + len(w) + 1 > n:
            out.append(line); line = w
        else:
            line = (line + " " + w).strip()
    out.append(line)
    return "\n".join(out)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6),
                         gridspec_kw={"wspace": 1.05})

for ax, (direction, col, letter) in zip(
        axes, [("Higher in SMA", UP, "a"), ("Lower in SMA", DOWN, "b")]):
    sub = sig[sig.direction == direction].nsmallest(10, "padj").iloc[::-1]
    y = np.arange(len(sub))
    x = -np.log10(sub.padj.values)
    size = 12 + 160 * (sub.overlap.values / sub.overlap.max())
    ax.hlines(y, 0, x, color=col, lw=0.6, alpha=0.5, zorder=1)
    sc = ax.scatter(x, y, s=size, c=col, edgecolors="white", linewidths=0.5, zorder=3)
    for yi, xi, ov, ts, sz in zip(y, x, sub.overlap.values, sub.term_size.values, size):
        ax.annotate(f"{ov}/{ts}", (xi, yi), textcoords="offset points",
                    xytext=(np.sqrt(sz) / 2 + 3, 0), va="center",
                    fontsize=5.8, color="0.35")
    ax.set_yticks(y)
    ax.set_yticklabels([wrap(t) for t in sub.term], fontsize=6)
    ax.set_xlabel("$-$log$_{10}$ FDR")
    n_tot = int((sig.direction == direction).sum())
    ax.set_title(f"{direction}  ({n_tot} terms at FDR < 0.05)", pad=5, fontsize=8.5)
    ax.set_xlim(0, x.max() * 1.30)
    ax.set_ylim(-0.7, len(sub) - 0.3)
    panel(ax, letter, x=-0.72, y=1.03)

# size legend
for n, lab in zip([10, 20, 35], ["10", "20", "35"]):
    axes[1].scatter([], [], s=12 + 160 * (n / sig.overlap.max()), c="0.45",
                    edgecolors="white", linewidths=0.5, label=lab)
axes[1].legend(title="DE genes\nin term", loc="lower right", labelspacing=0.9,
               borderpad=0.5, handletextpad=0.7, title_fontsize=6.5, fontsize=6.5,
               frameon=False)

fig.text(0.5, -0.04, "Background: all expressed genes (n = 16,510), including genes "
         "without a Biological Process annotation.\nNumbers beside each point are "
         "differentially expressed genes in the term / genes in the term.",
         ha="center", fontsize=6.3, color="0.35")

print(save(fig, "FigS1_GO_sensitivity_background"))
