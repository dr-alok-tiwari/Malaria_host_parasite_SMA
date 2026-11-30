"""Figure 5 - GO BP over-representation, primary background
(expressed genes carrying at least one BP annotation).

"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests
from paths import data, FIGDIR
from figstyle import setup, save, panel, UP, DOWN

setup()

r = pd.read_csv(data("go_annotated_background.csv"))
r["padj"] = multipletests(r.pvalue, method="fdr_bh")[1]
N = int(r.universe.iloc[0])

def wrap(s, n=40):
    out, line = [], ""
    for w in s.split():
        if len(line) + len(w) + 1 > n:
            out.append(line); line = w
        else:
            line = (line + " " + w).strip()
    out.append(line)
    return "\n".join(out)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.3),
                         gridspec_kw={"wspace": 1.08})

for ax, (direction, col, letter) in zip(
        axes, [("Higher in SMA", UP, "a"), ("Lower in SMA", DOWN, "b")]):
    d = r[r.direction == direction]
    sub = d.nsmallest(10, "padj").iloc[::-1]
    y = np.arange(len(sub))
    x = -np.log10(sub.padj.values)
    size = 12 + 130 * (sub.overlap.values / d.nsmallest(10, "padj").overlap.max())
    sig = sub.padj.values < 0.05
    ax.hlines(y, 0, x, color=col, lw=0.6, alpha=0.5, zorder=1)
    ax.scatter(x[sig], y[sig], s=size[sig], c=col, edgecolors="white",
               linewidths=0.5, zorder=3)
    ax.scatter(x[~sig], y[~sig], s=size[~sig], facecolors="white", edgecolors=col,
               linewidths=0.9, zorder=3)
    for yi, xi, ov, ts, sz in zip(y, x, sub.overlap.values, sub.term_size.values, size):
        # a tight white backing keeps the FDR = 0.05 rule from running
        # through the digits, which it otherwise does in the left panel
        ax.annotate(f"{ov}/{ts}", (xi, yi), textcoords="offset points",
                    xytext=(np.sqrt(sz) / 2 + 3.5, 0), va="center",
                    fontsize=5.8, color="0.3", zorder=4,
                    bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"))
    ax.axvline(-np.log10(0.05), ls=(0, (3, 3)), lw=0.6, c="0.45", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([wrap(t) for t in sub.term], fontsize=6)
    ax.set_xlabel("$-$log$_{10}$ FDR")
    ax.set_title(f"{direction}  ({int((d.padj < 0.05).sum())} terms at FDR < 0.05)",
                 pad=5, fontsize=8.5)
    ax.set_xlim(0, max(x.max() * 1.50, 1.9))
    ax.set_ylim(-0.7, len(sub) - 0.3)
    panel(ax, letter, x=-0.76, y=1.03)

h = [plt.scatter([], [], s=12 + 130 * (n / 40), c="0.45", edgecolors="white",
                 linewidths=0.5, label=str(n)) for n in (10, 25, 40)]
h.append(plt.scatter([], [], s=55, facecolors="white", edgecolors="0.45",
                     linewidths=0.9, label="FDR $\\geq$ 0.05"))
# Outside the axes: inside panel b it collided with the count labels.
fig.legend(handles=h, title="Differentially expressed genes in term",
           loc="lower center", bbox_to_anchor=(0.5, -0.045), ncol=4,
           columnspacing=1.6, handletextpad=0.6, borderpad=0.3,
           title_fontsize=6.5, fontsize=6.5, frameon=False)

fig.text(0.5, -0.145, f"Background: expressed genes carrying at least one Biological "
         f"Process annotation (n = {N:,}).\nDashed line, FDR = 0.05. Numbers beside "
         "each point are differentially expressed genes in the term / genes in the term.",
         ha="center", fontsize=6.3, color="0.35")

print(f"higher sig {int((r[r.direction=='Higher in SMA'].padj<0.05).sum())}, "
      f"lower sig {int((r[r.direction=='Lower in SMA'].padj<0.05).sum())}, universe {N}")
print(save(fig, "Fig5_GO_primary_background"))
