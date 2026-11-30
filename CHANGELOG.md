# v12 → v13: the twelve remaining review comments

Eleven are resolved and their comment anchors are removed from the file. One
remains open: the repository URL and Zenodo DOI, which only you can fill.

---

## Three numbers reconciled against the result tables

### Supplementary Fig. S2a (comment 6)
The figure and the text were computed over different gene sets. The figure
drops genes that have no adjusted *P* in one of the two models; the text used
the full baseline count. Both are now stated on the figure's own basis:

| | Was (text) | Now |
|---|---|---|
| Spearman ρ | 0.88 | **0.89**, across the 15,567 genes with an adjusted *P* in both models |
| Significant in both | 1,231 | **1,229** |
| Significant only after adjustment | 635 | **644** |
| Significant at baseline only | not stated | **356** |

39 of the 1,624 baseline-significant genes have no adjusted *P* after
surrogate-variable adjustment because independent filtering removes them, so
1,585 are evaluable. The text now says this explicitly, and Table 6 is updated
from 1,231 to 1,229.

### Supplementary Fig. S5b (comment 7)
The figure read `pf_de_baseline.csv`, an independent refit, while Table 3 and
the text use the deposited parasite table. The figure now reads the deposited
table, which is the source everywhere else:

| | Was | Now |
|---|---|---|
| Figure | 0.947 | **0.948** |
| Text and Table 7 | 0.945 | **0.948** |

### Supplementary Fig. S1 (comment 13)
The figure footer was right and the legend was wrong. The sensitivity
background is **16,510** genes — those among the 16,532 tested that map to a
symbol the annotation can use. The legend now says so.

---

## Three confirmations

### fgsea version (comment 3)
The reviewer is right that Bioconductor 3.18 ships fgsea 1.28.x. The deposited
`sessionInfo()` nevertheless records **fgsea_1.29.1** loaded alongside Bioc 3.18
release packages (DESeq2 1.42.1, limma 3.58.1, GSVA 1.50.5, sva 3.50.0,
Biobase 2.62.0). The version is not a typing error, so rather than change it the
Methods now state that it is a development-line build installed alongside the
release packages, as recorded in the deposited session information.

### 60-participant filter (comment 2)
Recomputed from the raw matrices:

| Threshold | Host genes | Parasite transcripts |
|---|---|---|
| CPM ≥1 in ≥16 samples | **16,625** | **3,200** |
| CPM ≥1 in ≥20 samples | 16,066 | 3,196 |

The sensitivity cohort used the **same ≥16-sample threshold** as the primary
analysis, not one re-derived from its own smaller group of 20. That is what
produces the 16,625 shown in Fig. 2. The Methods now say this and give the
reason: the two cohorts are filtered comparably.

### 1,623 vs 1,624 (comment 5)
Independent refits differ from the deposited primary run by one to two genes
because Cook's-distance outlier refitting is not identical between PyDESeq2 and
DESeq2. The Methods now carry that clause, and state that the counts reported
throughout are those of the deposited run.

---

## Five figures regenerated

| Figure | Problem | Fix |
|---|---|---|
| **Fig. 4** | NOTCH3/TMCC2 labels overlapped; the "1,624 of 16,532" annotation sat on the point cloud | labels placed automatically with `adjustText`; the annotation moved below the axis; panel widened |
| **Fig. 7** | `.title()` produced "Il6 Jak Stat3", "Tgf Beta", "Uv Response Dn", "Pi3K Akt Mtor"; size legend clipped | explicit name map (IL6–JAK–STAT3, TGF-β, UV response (down), PI3K–AKT–mTOR …); figure widened and the legend title wrapped |
| **Fig. 9a** | log pseudotime axis, tick labels collided | replotted against bin index 1–20; legend and Methods updated to match |
| **Fig. 11** | panel (a) colorbar ran into panel (c)'s y labels | column spacing increased, colorbar narrowed; pathway names and CORE_SCORE prettified; panel (b) shows ρ=−0.47 |
| **Supplementary Fig. S4a** | PRTN3/TMCC2 and KCNH2/CA1 overlapped | labels placed automatically with `adjustText` |

**Supplementary Fig. S3b (comment 14)** needed no change to the data. MYC, SPI1
and ATF4 have genuine near-zero activity after surrogate-variable adjustment
(scores 0.038, 0.073 and −0.025; FDR ≈ 0.99) and there are no missing values
anywhere in the table. The legend now says these are observed values, not
missing data, so no reader mistakes them for dropped points.

`adjustText` 1.4.0 is new and has been added to `environment/python_requirements.txt`.

---

## Still open

**Repository URL and Zenodo DOI** in Data, Metadata, and Code Availability. The
comment anchor is left in the file so you cannot miss it.

---

## Counts after these edits

- Main text **4,789 words** (limit 5,000); title-page line corrected from
  "approximately 4,700"
- Abstract **220 words** (limit 250); Importance **148** (limit 150)
- References **1–33**, numbered sequentially, cited set = listed set
- Figures **1–11**, supplementary figures **S1–S5**, tables **1–7**: every one
  captioned, every one cited, all three series cited in ascending order, no
  dangling references
- Supplementary tables S1–S4 all cited

## One addition to the Discussion

Your shortened Discussion keeps everything that matters — the three findings,
the novelty framing, the parasite strain caveat, the selection-in-same-cohort
limitation, the composition attenuation, and the exclusion of causal and
clinical claims. The only thing it had lost was a pointer to Table 6, which is
the paper's main selling point and was no longer named anywhere in the
Discussion. One clause was added: "every principal finding is graded against the
analyses applied to it in Table 6."
