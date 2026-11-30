"""Parasite-side analysis pipeline for GSE316842 

Run: python3 pipeline.py   (writes CSVs consumed by fig8.py / fig9.py)
"""
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import statsmodels.api as sm
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 1. cohort and gene filter -------------------------------------------------
cnt_raw = pd.read_excel(data("/GSE316842_Pf_RNA_read_counts.xlsx"))
meta = pd.read_csv(data("/sample_sheet_matched60.csv"))
cnt = cnt_raw.set_index("pfKE01_geneID")[[c for c in cnt_raw.columns if c in set(meta.sid)]]
m = meta.set_index("sid").loc[cnt.columns]
prim = m[m["genetic variants"] != "HbSS"]              # 55 participants, 16 SMA
X = cnt[prim.index]
cpm = X / X.sum(axis=0) * 1e6
X = X[(cpm >= 1).sum(axis=1) >= 16]                    # 3,197 transcripts
X.to_csv("pf_counts_primary.csv"); prim.to_csv("pf_meta_primary.csv")

md = pd.DataFrame({"SMA": np.where(prim.SMA == 1, "SMA", "nonSMA"),
                   "sex": prim.Sex.str.lower(),
                   "HbAS": np.where(prim["genetic variants"] == "HbAS", "yes", "no")},
                  index=prim.index)

def de(design, extra=None):
    meta_ = md if extra is None else md.join(extra)
    dds = DeseqDataSet(counts=X.T, metadata=meta_, design=design)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["SMA", "SMA", "nonSMA"]); st.summary()
    return st.results_df

base = de("~sex + HbAS + SMA"); base.to_csv("pf_de_baseline.csv")

# 2. developmental maturity -------------------------------------------------
desc = cnt_raw.set_index("pfKE01_geneID")["Description"].astype(str)
sym = cnt_raw.set_index("pfKE01_geneID")["Gene symbol in plasmodb"].astype(str)
o = pd.read_csv(data("/PfKE01_to_Pf3D7_orthologs.txt"), sep="\t")
o = o[~o["Input Ortholog(s)"].str.contains(",")]
o = o[~o["Gene ID"].duplicated(keep=False) & ~o["Input Ortholog(s)"].duplicated(keep=False)]
mp = dict(zip(o["Input Ortholog(s)"], o["Gene ID"]))
drop = re.compile(r"PfEMP1|rifin|stevor|PHIST|FIKK|SURFIN", re.I)
genes = [g for g in X.index if g in mp and not drop.search(desc.get(g, "") + " " + sym.get(g, ""))]

ref = pd.read_csv(data("/Pf_stage_reference_MCA_20bins_CPM.csv"), index_col=0)
binmeta = pd.read_csv(data("/Pf_stage_reference_MCA_20bins_meta.csv"), index_col=0)
pf = [mp[g] for g in genes]
keep = [i for i, p in enumerate(pf) if p in ref.index]
genes = [genes[i] for i in keep]; pf = [pf[i] for i in keep]
R = np.log2(ref.loc[pf] + 1)
top = R.var(axis=1).sort_values(ascending=False).index[:1000]
S = X.loc[genes]; S.index = pf
lc = np.log2(S / S.sum(axis=0) * 1e6 + 1)
C = pd.DataFrame({b: {s: spearmanr(lc.loc[top, s], R.loc[top, b]).statistic
                      for s in lc.columns} for b in R.columns})
C.to_csv("maturity_corr.csv"); binmeta.to_csv("binmeta.csv")

ring = [b for b in C.columns if binmeta.major_stage[b] == "ring"]
et = [b for b in C.columns if binmeta.major_stage[b] == "early_troph"]
idx = C[et].mean(axis=1) - C[ring].mean(axis=1)
idx.to_csv("maturity_index.csv")

D = sm.add_constant(pd.DataFrame({"SMA": (prim.SMA == 1).astype(int),
                                  "sex": (prim.Sex == "MALE").astype(int),
                                  "HbAS": (prim["genetic variants"] == "HbAS").astype(int)},
                                 index=prim.index).values)
print("maturity adjusted P =", sm.OLS(idx.loc[prim.index].values, D).fit().pvalues[1])

# 3. maturity-adjusted differential expression ------------------------------
z = (idx - idx.mean()) / idx.std()
mat = de("~sex + HbAS + mat + SMA", extra=z.rename("mat"))
mat.to_csv("pf_de_maturity.csv")
