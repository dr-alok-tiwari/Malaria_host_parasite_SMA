"""Composition-adjustment sensitivity: leukocyte model with and without the
low-coherence monocyte marker score.

"""
import numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

cnt = pd.read_csv(data("/host_counts_filtered_primary55_csv.gz"), index_col=0)
meta = pd.read_csv(data("/sample_sheet_primary55.csv"))
cells = pd.read_csv(data("/cell_scores_primary55.csv"))

meta = meta.set_index("sid").loc[cnt.columns]
cells = cells.set_index("sid").loc[cnt.columns]
print(f"{cnt.shape[0]:,} genes x {cnt.shape[1]} samples; SMA = {int(meta.SMA.sum())}")

z = lambda v: (v - v.mean()) / v.std(ddof=1)
design = pd.DataFrame({
    "SMA": meta.SMA.astype(int).astype(str),
    "sex": meta.sex.astype(str),
    "HbAS": meta.HbAS.astype(int).astype(str),
    "Neutrophil": z(cells.Neutrophil),
    "T_cell": z(cells.T_cell),
    "Monocyte": z(cells.Monocyte),
}, index=cnt.columns)

def run(factors, label):
    dds = DeseqDataSet(counts=cnt.T, metadata=design, design="~" + " + ".join(factors),
                       refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["SMA", "1", "0"], quiet=True)
    st.summary()
    r = st.results_df.copy()
    n = int((r.padj < 0.05).sum())
    print(f"{label:34s} FDR<0.05: {n:5d}")
    r.to_csv(f"host_de_{label}.csv")
    return r

base = run(["sex", "HbAS", "SMA"], "baseline")
m1   = run(["sex", "HbAS", "Neutrophil", "T_cell", "Monocyte", "SMA"], "M1_leukocyte")
m1b  = run(["sex", "HbAS", "Neutrophil", "T_cell", "SMA"], "M1_no_monocyte")

from scipy import stats as sst
j = base.join(m1, rsuffix="_m1").join(m1b, rsuffix="_m1b").dropna(
    subset=["log2FoldChange", "log2FoldChange_m1", "log2FoldChange_m1b"])
print(f"\neffect correlation, M1 vs M1-without-monocyte: "
      f"rho = {sst.spearmanr(j.log2FoldChange_m1, j.log2FoldChange_m1b).statistic:.4f}")
s1 = set(m1.index[m1.padj < 0.05]); s2 = set(m1b.index[m1b.padj < 0.05])
print(f"significant in both: {len(s1 & s2):,}   only with monocyte: {len(s1 - s2):,}   "
      f"only without: {len(s2 - s1):,}")
sig_base = base.index[base.padj < 0.05]
sub = j.loc[j.index.intersection(sig_base)]
print(f"baseline-significant genes retaining direction in M1-without-monocyte: "
      f"{int((np.sign(sub.log2FoldChange) == np.sign(sub.log2FoldChange_m1b)).sum()):,}"
      f" of {len(sub):,}")
pd.DataFrame({
    "model": ["Baseline", "Leukocyte (neutrophil, T cell, monocyte)",
              "Leukocyte without monocyte"],
    "n_FDR_lt_0.05": [int((base.padj < 0.05).sum()), len(s1), len(s2)],
}).to_csv("monocyte_sensitivity_summary.csv", index=False)
