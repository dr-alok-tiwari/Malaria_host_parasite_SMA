# Supplementary Methods and Supplementary Results

Text relocated from the main manuscript when it was condensed to the mSystems
Research Article length. Nothing here has been changed except where a value was
corrected; each block is reproduced as it stood, under the section it came from.


## Methods, data integrity and preprocessing

Source files were obtained from GEO or the Gene Ontology Annotation resource (GO release
2026-07-26; UniProt GAF 2.2, generated 2026-07-28). The acquisition script records
source URLs, access dates and SHA-256 checksums of the downloaded files. Count tables
were read without rounding transformed values; only non-negative integer count columns
were used. Sample-level mapping and quality-control tables were joined by parsed
participant identifier. No participant was removed using outcome-aware expression
inspection. For each primary differential-expression analysis, genes were retained when
counts per million were at least one in at least 16 samples, the smaller phenotype
group. This yielded 16,532 host genes and 3,197 parasite genes. Variance-stabilising
transformation was used for unsupervised visualisation and exploratory integration, not
for count-model inference. Host mapping differed between groups (median 77.3% in SMA
versus 60.1% in non-SMA; Mann–Whitney P=0.017; Fig. 3c). Parasite mapping was lower in
SMA (median 9.0% versus 18.8%; P=0.050; Fig. 3d). Host and parasite mapping rates were
almost perfectly inversely correlated (ρ=−0.948, P=4×10⁻²⁸), and this held within each
phenotype group (ρ=−0.941 in non-SMA and ρ=−0.950 in SMA), while host and parasite read
totals were proportional across all participants. The two rates therefore index a single
quantity, the parasite share of blood RNA. Because quantitative parasitaemia was
unavailable, the parasite mapping rate was used as a proxy for relative parasite biomass
and added as a covariate in sensitivity analyses of the host signature and of the
pathway-level coupling. It indexes the parasite fraction of sequenced RNA and is not a
parasite density. The association between sequencing depth and unsupervised structure
was assessed for the first two principal components in each organism. For the host
transcriptome, |ρ|=0.33 (P=0.015) for PC1 (Fig. 3a) and |ρ|=0.56 (P<0.001) for PC2; for
the parasite transcriptome, |ρ|=0.74 (P<0.001) for PC1 (Fig. 3b) and |ρ|=0.29 (P=0.029)
for PC2. Depth-related structure was therefore present in both organisms and was
stronger on parasite PC1 and host PC2. Principal components were used descriptively only
(Fig. 3); depth was not used to exclude participants, and count-model inference was
performed on raw counts with library size handled internally by the negative-binomial
model.

## Methods, re-implementation and data-integrity checks

Differential expression was run in PyDESeq2 and re-run with DESeq2 in R (version 4.3.2)
[12] from the released count tables; all downstream analyses were performed in R, and
every intermediate output was written to a versioned log. Three data-handling issues
were identified and corrected. First, participant identifiers embedded in the count-
table column names are ordered differently from the sample records in the GEO SOFT
files; sex and haemoglobin genotype were therefore joined by phenotype code rather than
by column position, and the join was verified by an assertion that both organisms return
identical codes for all 60 matched participants. Second, 27 host gene symbols in the
released expression file had been converted to calendar dates by spreadsheet software, a
well-recognised corruption of MARCHF and SEPTIN family symbols; all analyses were keyed
on Ensembl gene identifiers, and symbols were restored from the identifier before
reporting. Third, the parasite quality-control and mapping tables disagree on the total
read count for one participant (SMA15; 60.0 versus 56.7 million); this affects neither
the count matrices nor any inference and is reported for completeness. Gene filtering,
cohort definition and covariate coding were unchanged, and the R implementation
reproduced the primary differential-expression results (16,532 host and 3,197 parasite
genes tested; 1,624 and 21 differentially expressed).

## Methods, parasite developmental maturity

Parasite transcript identifiers (PfKE01) were mapped to the P. falciparum 3D7 reference
using syntenic orthologs retrieved from PlasmoDB release 71 [28]; only one-to-one pairs
were retained, and hypervariable exported families (var, rifin, stevor, PHIST, FIKK,
SURFIN) were excluded from maturity estimation because their expression reflects
antigenic variation rather than developmental stage. A reference was constructed from
the Malaria Cell Atlas 10X intra-erythrocytic dataset [29] by dividing 6,737 single
parasites into 20 equal-sized pseudotime bins and forming pseudobulk profiles. Each
participant sample was correlated (Spearman, log counts per million) with every bin
across the 1,000 most stage-variable genes, giving a developmental profile rather than a
single stage call. A continuous trophozoite-shift index was defined as the mean
correlation with early-trophozoite bins minus the mean correlation with ring bins, and
was used as a maturity covariate in parasite differential expression. Mapping validity
was tested by comparing the cohort mean profile with the reference and against a
negative control in which the ortholog mapping was randomly permuted. An initial non-
negative least-squares deconvolution into four discrete stages was attempted but is not
reported, because it assigned essentially all samples to a single stage and could not
resolve between-participant variation; the correlation-profile approach was adopted for
that reason. A gametocyte score was computed separately from canonical sexual-stage
markers.

## Results, reproducibility and data-integrity audit

Independent re-implementation in R reproduced the primary analysis exactly: 16,532 host
and 3,197 parasite genes passed filtering, and 1,624 host genes (924 higher and 700
lower in SMA) and 21 parasite transcripts (nine higher and 12 lower) met FDR <0.05.
Because PyDESeq2 implements the same negative-binomial framework as DESeq2, this
agreement supports the numerical stability of the estimates rather than providing
independent methodological validation. The audit also identified 27 host gene symbols
corrupted to dates by spreadsheet software in the released expression file and a
discordant sample-order convention between the count tables and the GEO sample records;
both were corrected as described in Methods and neither affects the reported results,
because all analyses are keyed on Ensembl identifiers.

## Results, whole-blood composition

The composition estimates also explain the latent structure identified above: host
surrogate variable 2 correlated with the neutrophil score (ρ = −0.81) and surrogate
variable 3 with the reticulocyte score (ρ = 0.91) (Fig. 6a). The variance previously
described only as technical is therefore interpretable as cell-composition variation.
Adjusting for leucocyte composition reduced the host signature from 1,624 to 655 genes
at FDR <0.05, and adjusting additionally for reticulocytes gave 839 genes; all 1,624
primary-significant genes retained their direction under leucocyte adjustment and 1,622
of 1,624 did so after additionally adjusting for reticulocytes, and FAM83A, SLC6A19,
CA2, NOTCH3, SLC2A1, CITED2, TMCC2, and GBP1 remained significant (Fig. 6b). CA1 became
borderline after reticulocyte adjustment (FDR = 0.057), as expected for an erythroid
transcript. These adjusted analyses are conservative: if SMA itself changes leucocyte
and reticulocyte proportions, then adjustment removes disease-related biology as well as
confounding. We therefore describe 1,624 genes as the total SMA-associated signal and
655 as the marker-score-adjusted core; because marker scores are expression proxies
rather than measured cell counts, this is not evidence of independence from cellular
composition. Excluding the low-coherence monocyte panel from the leukocyte model left
slightly more genes rather than fewer (749 versus 657 in a matched refit), with effect
estimates correlating ρ=0.99 between the two adjusted models and every baseline-
significant gene retaining direction, so the adjustment is not driven by that panel
(Supplementary Table S2). Adjusting instead for the parasite RNA-fraction proxy gave 909
genes at FDR <0.05, with effect estimates correlating ρ = 0.953 with the baseline model;
all 1,585 evaluable primary-significant genes retained direction, 854 remained
significant in both, and every lead gene above was retained with little change in effect
size (for example, FAM83A 3.80 to 3.61 and CA1 2.67 to 2.51). Adjustment for the
parasite RNA-fraction proxy therefore attenuated the number of FDR-significant host
genes but left the principal effect directions and lead-gene estimates highly concordant
with the baseline model; the proxy shares variance with the host signature without
accounting for it.

## Results, pathway robustness

Threshold-free enrichment and correlation-adjusted testing were then used to grade each
theme (Fig. 7). Nine Hallmark pathways were significant in all six analyses performed,
comprising fgsea under the baseline and surrogate-variable designs and CAMERA under the
baseline, surrogate-variable, leucocyte-adjusted, and leucocyte-plus-reticulocyte-
adjusted designs. Five of these correspond to the principal host themes considered here:
interferon-α response and interferon-γ response were lower in SMA, and heme metabolism,
hypoxia, and Notch signalling were higher. The magnitudes are substantial, with CAMERA
FDR values of 6.2×10−10, 3.6×10−8, 1.3×10−7, 0.026, and 0.010, respectively, and all
five remained significant after adjustment for leucocyte and reticulocyte composition.
The remaining four pathways significant in all six analyses; adipogenesis, myogenesis,
apical junction, and xenobiotic metabolism-are shown in Fig. 7 but are not interpreted.
Their leading-edge genes overlap those of the heme-metabolism and hypoxia sets by only 2
to 19%, so they are not restatements of the erythroid signal; rather, 1,624 of 16,532
tested genes (9.8%) were differentially expressed, and at that breadth large gene sets
are expected to reach significance without indicating a specific programme. We therefore
treat the five themes above as interpretable and the remaining four as a consequence of
the breadth of the host signature. Coordinated suppression of interferon programmes in
SMA is the most robust single observation in the host data. By contrast, IL6-JAK-STAT3
signalling was significant only in unadjusted analyses and was lost after composition
adjustment (FDR=0.64), indicating that it reflected leucocyte proportions.

## Results, parasite maturity adjustment

Adjusting parasite differential expression for maturity left all 21 transcripts with
unchanged direction, seven remained significant at FDR <0.05 after maturity adjustment,
and the same seven were significant in both the surrogate-variable and maturity-adjusted
models (Fig. 9d; Table 4). This robust core comprises the PHISTb pseudogene transcript
PfKE01_090007150, signal peptidase SPB, histone H3, PfKE01_120034200 and
PfKE01_130065300 (higher in SMA), and PLP5 and the putative p1/s1 nuclease
PfKE01_140017300 (lower in SMA). One caveat applies to the strongest member of this
core. PfKE01_090007150 belongs to the PHIST family of exported proteins, which was
excluded from maturity estimation here precisely because expression in these
hypervariable families tracks antigenic variation rather than developmental stage. Its
large between-group difference may therefore index differences in the infecting parasite
genotypes rather than disease-associated transcription, and the same reservation applies
to the SURFIN1.2 and VAR2CSA transcripts among the wider 21. Multiplicity of infection
and strain composition could not be measured in these data, so this core is best read as
six transcripts of conventional annotation together with one strain-sensitive candidate.
The remaining 14 transcripts, including VAR2CSA, RhopH3, RAMA, SMC6, and PRP46, retained
direction but fell below the threshold in at least one adjusted model (PfKE01_140010000,
for example, retained significance under surrogate-variable but not maturity adjustment)
and should be regarded as adjustment-sensitive. The maturity index was itself associated
with parasite sequencing depth (ρ = −0.53), so it partly indexes technical capture;
excluding the six samples with fewer than one-fifth of the median parasite reads left
five of the seven core transcripts significant, with the remaining two borderline (FDR =
0.065 and 0.11) at the reduced sample size.

## Results, stepwise adjustment of the coupling

Stepwise adjustment localised the source of this coupling (Fig. 11c). Adding the host
neutrophil score reduced the interferon-γ–SPB association from ρ=−0.48 to ρ=−0.21 (Fig.
11c), whereas reticulocyte, parasite-maturity, and parasite-depth adjustments had modest
effects on this pair; for the hypoxia–SPB association, by contrast, neutrophil,
parasite-maturity, and parasite-depth adjustments each attenuated the correlation
substantially (to ρ=−0.25, −0.31 and −0.29, respectively; Fig. 11c); the host interferon
score was itself correlated with the neutrophil score (ρ=0.61). Adjustment for the
parasite RNA-fraction proxy reduced the interferon-γ–SPB association (not shown in Fig.
11c) to ρ=−0.39 and the hypoxia–SPB association from ρ=−0.54 to ρ=−0.43, both still
nominally significant; so relative parasite abundance contributes to the coupling
without accounting for it. Parasite SPB expression was itself strongly inversely related
to the parasite RNA fraction (ρ=−0.75), so the parasite side of this coupling is
abundance-dependent and should not be read as burden-independent regulation. After
simultaneous adjustment for host composition, parasite maturity, and parasite depth, no
pathway pair met FDR <0.05 (Fig. 11c). Two interpretations remain compatible with these
data and cannot be distinguished here: leucocyte composition may confound the
association, or an interferon-high, neutrophil-associated host state may genuinely
covary with parasite transcription. We therefore report pathway-level coordination as
statistically robust to multiplicity but compositionally linked, and as a prioritised
hypothesis for cohorts with measured cell counts and parasite densities.

## Results, GO over-representation (duplicated statement removed)

Higher-in-SMA genes were enriched for autophagy, negative regulation of autophagy, actin
cytoskeleton organisation, negative regulation of cell population proliferation,
glycolysis, cellular response to starvation, response to hypoxia, erythrocyte
differentiation, protein localisation to phagophore assembly site, and autophagosome
assembly when tested against the background of all expressed genes (FDR 0.0041 to
0.0123). As described in Methods, this background includes genes carrying no Gene
Ontology annotation; against the primary background of annotated expressed genes, four
terms remained significant among higher-in-SMA genes (autophagy, negative regulation of
autophagy, glycolytic process, and erythrocyte differentiation; FDR 0.032 to 0.045) and
15 among lower-in-SMA genes, dominated by innate immune and antiviral responses (Fig. 5;
Supplementary Fig. S1). These statistically overlapping categories support a coordinated
stress–metabolic–erythroid interpretation alongside reduced immune-response
transcription and should not be counted as independent mechanisms.

## Results, gene-level cross-organism pairs

Twelve of the 840 selected host–parasite correlations met FDR < 0.05 and 30 met FDR
<0.10 after residualisation (Fig. 10b). The strongest was an inverse association between
host GBP1 and parasite SPB (ρ = −0.564; FDR = 0.0061). The other 11 FDR-significant
pairs comprised seven positive associations (MITD1–PRP46, NCEH1–SPB,
CITED2–PfKE01140071800, AMFR–SPB, GBP1–PfKE01140017300 [putative p1/s1 nuclease],
ACP5–SPB and CCDC194–SMC6) and four further inverse associations (MITD1–PfKE01090007150
[PHISTb pseudogene transcript], NCEH1–PRP46, NCEH1–PfKE01140017300 and LINC01232–SPB)
(Fig. 10b). The raw organism-level score correlation was ρ = 0.618 (P = 9.2 × 10⁻⁷);
after residualisation for phenotype, sex and HbAS it attenuated to ρ = 0.321 (P =
0.017), indicating that case–control separation explained a substantial portion of the
apparent coordination (Fig. 10a). These FDR values quantify multiplicity among the
prespecified selected host–parasite pairs but do not account for the uncertainty
introduced by selecting both feature sets in the same participants. We therefore regard
individual gene-pair associations as a selected-feature exploratory analysis and place
greater inferential weight on the lower-dimensional pathway analysis and its
permutation-based sensitivity tests, reported below.

## Results, method-sensitive pathway themes

The autophagy, glycolysis, starvation-response, and erythroid themes identified by over-
representation analysis behaved differently. All were significant by threshold-free
enrichment (FDR 3.5×10−5 to 0.031), but under correlation-adjusted testing they did not
reach FDR <0.05 in the baseline design (FDR 0.14 to 0.20), although most did after
surrogate-variable adjustment (autophagy FDR=0.033; glycolytic process FDR=0.0017;
autophagosome assembly FDR=0.021) and closely related terms such as mitophagy and
glucose metabolic process were significant throughout. Directions were consistent across
every method. These themes are therefore supported, but less strongly than the
interferon, heme, and hypoxia signals, and we report them accordingly. Per-sample
Hallmark scores showed no significant case-control difference before adjustment,
indicating that these pathway shifts are group-level tendencies with substantial within-
group heterogeneity rather than uniform per-participant changes.

## Results, inferred upstream regulators

Regulator activity inference provided an upstream view consistent with the pathway
results (Supplementary Fig. S3). Of 239 regulons tested (Supplementary Fig. S3a), 78
differed at FDR < 0.05 and 63 retained direction and significance under surrogate-
variable and leucocyte adjustment. Interferon-driven regulators were less active in SMA,
including STAT1 (t = −6.3, FDR = 7.0 × 10⁻⁹; t = −4.0 after leucocyte adjustment) and
STAT2 (t = −7.3; t = −3.1 after adjustment), whereas IRF1 and IRF9 were attenuated to
non-significance after adjustment. Erythroid regulators were more active, including KLF1
(t = 5.1; t = 6.2 after adjustment) and NFE2 (t = 3.0; t = 4.9). HIF1A was borderline in
the baseline model (t = 2.4, FDR = 0.052) and clearly active after composition
adjustment (t = 5.3, FDR = 1.4 × 10⁻⁶), indicating hypoxia-responsive transcription that
is partly masked by leucocyte variation. These inferences derive from generic regulons
and are supporting rather than primary evidence.

## Discussion, parasite analysis

The matched parasite analysis extends a host-only account by identifying transcriptional
differences in the infecting organism. Several annotated genes relate to exported
proteins, invasion-associated complexes, chromatin or RNA processing, but bulk count
data can only approximate developmental-stage composition (here by reference
correlation; see below) and cannot establish a molecular mechanism. Absolute parasite
density and multiplicity of infection were unavailable, although the parasite RNA
fraction provided a proxy for relative burden (Methods). Apparent transcript differences
may therefore reflect stage mixture, capture efficiency, disease-associated biology, or
combinations of these factors. The reservation is sharpest for the PHISTb pseudogene
transcript that leads the robust core: three of the 21 differentially expressed
transcripts belong to hypervariable exported families whose expression reflects
antigenic variation, so strain composition is a competing explanation for those three
that this design cannot exclude. Strain typing and multiplicity-of-infection estimates
would separate the two in a future cohort. Functional claims about individual parasite
genes require independent molecular and experimental work.

## Discussion, robustness synthesis

Three further analyses refine how these results should be read. First, the latent
technical structure observed in the unadjusted analyses is largely interpretable: host
surrogate variables correspond to neutrophil and reticulocyte abundance, and the
parasite surrogate variable corresponds to developmental maturity. Second, grading each
finding across multiple enrichment methods and adjustment models separates signals that
persist everywhere, most clearly the interferon, heme, and hypoxia programmes, from
those that depend on method or on cell composition. Suppressed interferon signalling in
SMA is consistent with the altered immune responses reported in the source cohort [4, 5]
and with the inverse relation between interferon-related transcription and
erythropoiesis described above [31], and the concurrent reduction in STAT1 and STAT2
activity places this at the level of upstream regulators; it nonetheless remains an
association in bulk blood, not evidence of a causal or protective role. Third, parasite
developmental maturity, the most obvious alternative explanation for a parasite
transcriptional difference, was measured and did not differ between groups, which
strengthens the seven-transcript core while leaving the 14 adjustment-sensitive
transcripts explicitly provisional.

## Discussion, pathway integration

The pathway-level integration illustrates both the value and the limits of cross-
organism analysis in this design. Coupling between host interferon and hypoxia
programmes and parasite SPB and the composite core score survived a stringent
permutation criterion and did not depend on the single gene pair that motivated it. Yet
most of the association was removed by adjustment for a neutrophil marker score. In
whole blood without measured differential counts, confounding by cell composition and
genuine composition-mediated biology are not separable, and we do not claim to have
separated them. The appropriate reading is that an interferon-low, neutrophil-associated
host state covaries with parasite transcription in this cohort, and that testing this
requires cohorts with cell counts, parasite density, and stage measured directly.
