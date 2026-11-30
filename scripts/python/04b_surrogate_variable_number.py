"""Sensitivity to the number of surrogate variables.
"""
import numpy as np, pandas as pd
from scipy import stats as sst
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

cnt = pd.read_csv(data("/host_counts_filtered_primary55_csv.gz"), index_col=0)
meta = pd.read_csv(data("/sample_sheet_primary55.csv")).set_index("sid").loc[cnt.columns]
svs = pd.read_csv(data("host_svs.csv")).set_index("sid").loc[cnt.columns]

design = pd.DataFrame({"SMA": meta.SMA.astype(int).astype(str),
                       "sex": meta.sex.astype(str),
                       "HbAS": meta.HbAS.astype(int).astype(str)}, index=cnt.columns)
for c in ("SV1", "SV2", "SV3"):
    design[c] = svs[c].astype(float)

res = {}
for k in (0, 1, 2, 3):
    fac = ["sex", "HbAS"] + [f"SV{i}" for i in range(1, k + 1)] + ["SMA"]
    dds = DeseqDataSet(counts=cnt.T, metadata=design, design="~" + " + ".join(fac),
                       refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["SMA", "1", "0"], quiet=True)
    st.summary()
    res[k] = st.results_df.copy()
    print(f"SVs retained: {k}   FDR<0.05: {int((res[k].padj < 0.05).sum()):5d}")

base = res[0]
sig0 = set(base.index[base.padj < 0.05])
rows = []
for k in (1, 2, 3):
    r = res[k]
    j = base.join(r, rsuffix="_k").dropna(subset=["log2FoldChange", "log2FoldChange_k"])
    sk = set(r.index[r.padj < 0.05])
    sub = j.loc[j.index.intersection(sig0)]
    rows.append({
        "n_surrogate_variables": k,
        "n_FDR_lt_0.05": len(sk),
        "spearman_rho_vs_baseline": round(sst.spearmanr(j.log2FoldChange,
                                                        j.log2FoldChange_k).statistic, 4),
        "baseline_significant_retaining_direction": int(
            (np.sign(sub.log2FoldChange) == np.sign(sub.log2FoldChange_k)).sum()),
        "baseline_significant_evaluable": len(sub),
        "significant_in_both": len(sig0 & sk),
    })
out = pd.DataFrame(rows)
out.insert(0, "baseline_n_FDR_lt_0.05", len(sig0))
print()
print(out.to_string(index=False))
out.to_csv("sv_number_sensitivity.csv", index=False)
