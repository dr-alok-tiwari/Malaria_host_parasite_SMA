"""GSE1124 external comparison, rerun with outcome-independent probe-to-gene
aggregation (within-gene Simes) followed by gene-level Benjamini-Hochberg.


"""
import gzip, re
import numpy as np, pandas as pd
from scipy import stats

# ---------------------------------------------------------------- expression
lines = gzip.open(data("/GSE1124-GPL96_series_matrix_txt.gz"), "rt",
                  errors="replace").read().splitlines()
b = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
e = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
tab = pd.read_csv(pd.io.common.StringIO("\n".join(lines[b + 1:e])), sep="\t")
tab.columns = [c.strip('"') for c in tab.columns]
tab = tab.set_index(tab.columns[0])
tab.index = [str(i).strip('"') for i in tab.index]
expr = tab.apply(pd.to_numeric, errors="coerce").dropna(how="all")

titles = [t.strip('"') for t in
          next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
accs = [t.strip('"') for t in
        next(l for l in lines if l.startswith("!Sample_geo_accession")).split("\t")[1:]]
ttl = dict(zip(accs, titles))

severe = [a for a in accs if ttl[a].lower().startswith("severe malaria")]
uncomp = [a for a in accs if ttl[a].lower().startswith("uncomplicated malaria")]
print(f"severe-anaemia pools: {len(severe)}   uncomplicated-malaria pools: {len(uncomp)}")
assert len(severe) == 5 and len(uncomp) == 5, (severe, uncomp)

X = np.log2(np.maximum(expr[severe + uncomp].to_numpy(dtype=float), 1.0))
ns = len(severe)
A, B = X[:, :ns], X[:, ns:]
diff = A.mean(1) - B.mean(1)
pv = np.array([stats.ttest_ind(A[i], B[i], equal_var=False).pvalue
               for i in range(X.shape[0])])

probe = pd.DataFrame({"probe_id": expr.index, "diff": diff, "p": pv}).dropna(subset=["p"])
print(f"probes with a usable P value: {len(probe):,}")

# ------------------------------------------------------------- annotation
ann_lines = gzip.open(data("/GPL96_annot.gz"), "rt", errors="replace").read().splitlines()
b = next(i for i, l in enumerate(ann_lines) if l.startswith("!platform_table_begin"))
e = next(i for i, l in enumerate(ann_lines) if l.startswith("!platform_table_end"))
ann = pd.read_csv(pd.io.common.StringIO("\n".join(ann_lines[b + 1:e])), sep="\t",
                  low_memory=False)
sym = ann.set_index("ID")["Gene symbol"].astype(str)
sym = sym[(sym != "nan") & (sym != "") & (~sym.str.contains("///"))]   # drop ambiguous
probe["symbol"] = probe.probe_id.map(sym)
probe = probe.dropna(subset=["symbol"])
print(f"probes mapped to a single symbol: {len(probe):,}  "
      f"covering {probe.symbol.nunique():,} symbols")

# --------------------------------- within-gene Simes + aggregate direction
def simes(p):
    p = np.sort(np.asarray(p, dtype=float))
    k = len(p)
    return float(np.min(k * p / np.arange(1, k + 1)))

rows = []
for s, g in probe.groupby("symbol", sort=False):
    d = g["diff"].to_numpy()
    rows.append((s, len(g), simes(g["p"].to_numpy()), float(d.mean()),
                 float(np.mean(np.sign(d) == np.sign(d.mean())))))
gene = pd.DataFrame(rows, columns=["symbol", "n_probes", "p_simes",
                                   "diff_mean", "probe_sign_agreement"])
gene["p_simes"] = gene.p_simes.clip(upper=1.0)
gene["fdr"] = stats.false_discovery_control(gene.p_simes.to_numpy(), method="bh")
print(f"gene-level tests: {len(gene):,}  "
      f"(median probes/gene {gene.n_probes.median():.0f}, max {gene.n_probes.max()})")
gene.to_csv("gse1124_gene_level_simes.csv", index=False)

# ------------------------------------------- compare with the Kenyan effects
host = pd.read_csv(data("/host_differential_expression.csv"))
host = host.dropna(subset=["gene_name", "padj"])
m = host.merge(gene, left_on="gene_name", right_on="symbol")
print(f"\nshared gene symbols: {len(m):,}")

rho, prho = stats.spearmanr(m.log2FoldChange, m.diff_mean)
print(f"genome-wide effect correlation: rho = {rho:.3f}  P = {prho:.3g}")

big = m[(m.padj < 0.05) & (m.log2FoldChange.abs() >= 1)].copy()
big["concordant"] = np.sign(big.log2FoldChange) == np.sign(big.diff_mean)
k, n = int(big.concordant.sum()), len(big)
bt = stats.binomtest(k, n, 0.5)
print(f"large-effect genes evaluated: {n}   concordant: {k} ({100*k/n:.1f}%)")
print(f"two-sided exact binomial P = {bt.pvalue:.3g}")
print(f"concordant with external gene-level FDR < 0.10: "
      f"{int((big.concordant & (big.fdr < 0.10)).sum())}")
print(f"smallest external FDR among the {n}: {big.fdr.min():.3f}")
print(f"smallest external FDR across all shared symbols: {m.fdr.min():.3f}")
print(f"mean within-gene probe sign agreement (large-effect set): "
      f"{big.probe_sign_agreement.mean():.3f}")
big.to_csv("external_large_effect_genes_simes.csv", index=False)
m.to_csv("external_shared_genes_simes.csv", index=False)

# ------------------------------------------------- reproduce the OLD method
print("\n--- previous procedure (minimum-P probe, then BH) ---")
old = probe.sort_values("p").drop_duplicates("symbol").copy()
old["fdr"] = stats.false_discovery_control(old.p.to_numpy(), method="bh")
mo = host.merge(old, left_on="gene_name", right_on="symbol")
print(f"shared symbols: {len(mo):,} (unique: {mo.gene_name.nunique():,})")
r2, _ = stats.spearmanr(mo.log2FoldChange, mo["diff"])
print(f"genome-wide rho = {r2:.3f}")
bo = mo[(mo.padj < 0.05) & (mo.log2FoldChange.abs() >= 1)].copy()
bo["concordant"] = np.sign(bo.log2FoldChange) == np.sign(bo["diff"])
print(f"{int(bo.concordant.sum())}/{len(bo)} concordant "
      f"({100*bo.concordant.mean():.1f}%), P = "
      f"{stats.binomtest(int(bo.concordant.sum()), len(bo), 0.5).pvalue:.3g}")
print(f"smallest external FDR among them: {bo.fdr.min():.3f}")
print(f"\nnew-method unique shared symbols: {m.gene_name.nunique():,}")
