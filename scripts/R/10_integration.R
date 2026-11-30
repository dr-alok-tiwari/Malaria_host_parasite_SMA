## ---------------------------------------------------------------------------
## 10_integration.R — cross-organism coordination
##
##
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step6_integration")

host      <- read_proc("host_primary55")
pf        <- read_proc("pf_primary55")
host_res  <- read_proc("host_res_primary55")
pf_res    <- read_proc("pf_res_primary55")
pf_annot  <- read_proc("pf_annotation")
host_symbol <- read_proc("host_symbol_map")
cohort    <- read_proc("analytic_cohort")
scores    <- read_proc("cell_scores")
gsva      <- read_proc("gsva_scores")
core_tab  <- read_proc("parasite_core_table")
age       <- read.csv(file.path(DIR_RES, "parasite_age_estimates_primary55.csv"),
                      row.names = 1, stringsAsFactors = FALSE)
meta      <- host$meta

## --- shared covariates ----------------------------------------------------
base_covars <- data.frame(
  phenotype = factor(meta$SMA),
  sex       = factor(meta$sex),
  HbAS      = factor(meta$HbAS),
  row.names = meta$sid
)

## Parasite RNA fraction: the parasite share of sequenced RNA.
pf_fraction <- cohort[meta$sid, "parasite_Total mapping rate"]
host_rate   <- cohort[meta$sid, "host_Total mapping rate"]
ct <- cor.test(host_rate, pf_fraction, method = "spearman")
log_msg("host vs parasite mapping rate: rho = %.3f (P = %.2g)",
        unname(ct$estimate), ct$p.value)
for (g in c(0, 1)) {
  i <- meta$SMA == g
  log_msg("  within %s: rho = %.3f", ifelse(g == 1, "SMA", "non-SMA"),
          cor(host_rate[i], pf_fraction[i], method = "spearman"))
}

## --- variance-stabilised expression --------------------------------------
vst_host <- vst_samples_by_genes(host$counts, meta)
vst_pf   <- vst_samples_by_genes(pf$counts,   meta)

## =========================================================================
## (a) bounded gene-level pairwise correlation
## =========================================================================
host_top <- head(host_res$gene_id[order(host_res$padj)], N_TOP_HOST)
pf_sig   <- pf_res$gene_id[!is.na(pf_res$padj) & pf_res$padj < FDR_SIG]
log_msg("pairwise grid: %d host x %d parasite = %d pairs",
        length(host_top), length(pf_sig), length(host_top) * length(pf_sig))

pairs <- expand.grid(host_gene_id = host_top, parasite_gene_id = pf_sig,
                     stringsAsFactors = FALSE)
pairs$rho <- NA_real_; pairs$pvalue <- NA_real_
for (i in seq_len(nrow(pairs))) {
  rc <- residual_cor(vst_host[meta$sid, pairs$host_gene_id[i]],
                     vst_pf[meta$sid, pairs$parasite_gene_id[i]],
                     base_covars)
  pairs$rho[i] <- rc$rho; pairs$pvalue[i] <- rc$p
}
pairs$padj <- p.adjust(pairs$pvalue, method = "BH")
pairs$host_symbol <- unname(host_symbol[pairs$host_gene_id])
pairs$parasite_symbol <- pf_annot$symbol[match(pairs$parasite_gene_id,
                                               pf_annot$gene_id)]
pairs$parasite_description <- pf_annot$description[match(pairs$parasite_gene_id,
                                                         pf_annot$gene_id)]
pairs <- pairs[order(pairs$padj), ]

log_msg("Tested top gene pairs: %d", nrow(pairs))
log_msg("Residual correlations at FDR < 0.05: %d", sum(pairs$padj < FDR_SIG))
log_msg("Residual correlations at FDR < 0.10: %d", sum(pairs$padj < FDR_EXTERNAL))
log_msg("strongest pair: %s-%s rho = %.3f (FDR %.4f)",
        pairs$host_symbol[1], pairs$parasite_symbol[1],
        pairs$rho[1], pairs$padj[1])
save_res(pairs, "cross_organism_correlations")

## --- organism-level composite scores --------------------------------------
## Standardised expression multiplied by the sign of the SMA effect, averaged.
## Not a prespecified biomarker and not used for clinical inference.
signed_score <- function(vst, res, n) {
  ids <- head(res$gene_id[order(res$padj)], n)
  ids <- intersect(ids, colnames(vst))
  sgn <- sign(res$log2FoldChange[match(ids, res$gene_id)])
  z <- scale(vst[, ids, drop = FALSE])
  as.numeric(z %*% sgn) / length(ids)
}
host_score <- signed_score(vst_host[meta$sid, ], host_res, 200)
pf_score   <- signed_score(vst_pf[meta$sid, ],   pf_res,   length(pf_sig))

raw <- cor.test(host_score, pf_score, method = "spearman")
rsd <- residual_cor(host_score, pf_score, base_covars)
log_msg("Severity scores, raw: rho = %.3f, P = %.3g",
        unname(raw$estimate), raw$p.value)
log_msg("Severity scores, residualised for phenotype/sex/HbAS: rho = %.3f, P = %.4g",
        rsd$rho, rsd$p)

save_res(data.frame(sid = meta$sid, host_severity_score = host_score,
                    parasite_severity_score = pf_score,
                    condition = ifelse(meta$SMA == 1, "SMA", "nonSMA"),
                    sex = meta$sex, genetic_variants = meta$genotype),
         "cross_organism_scores")

## =========================================================================
## (b) pathway-level integration
## =========================================================================
core_ids <- core_tab$gene_id[core_tab$status == "Robust core"]
pf_feat <- vst_pf[meta$sid, core_ids, drop = FALSE]
colnames(pf_feat) <- ifelse(
  is.na(core_tab$symbol[match(core_ids, core_tab$gene_id)]) |
    core_tab$symbol[match(core_ids, core_tab$gene_id)] %in% c("none", ""),
  sub("^PfKE01_", "", core_ids),
  sprintf("%s (%s)", core_tab$symbol[match(core_ids, core_tab$gene_id)],
          sub("^PfKE01_", "", core_ids)))

## Signed composite of the core, oriented by the SMA effect.
core_sign <- sign(core_tab$log2FC[match(core_ids, core_tab$gene_id)])
CORE_SCORE <- as.numeric(scale(pf_feat) %*% core_sign) / length(core_ids)
pf_feat <- cbind(pf_feat, CORE_SCORE = CORE_SCORE)

host_feat <- gsva[meta$sid, intersect(HALLMARK_ROBUST, colnames(gsva)),
                  drop = FALSE]
colnames(host_feat) <- sub("^HALLMARK_", "", colnames(host_feat))

features <- data.frame(sid = meta$sid, host_feat, pf_feat,
                       MATURITY = age[meta$sid, "troph_shift"],
                       check.names = FALSE)
save_res(features, "integration_features_primary55")

## Residualise both sides, then correlate every pair.
resid_mat <- function(M) {
  out <- apply(M, 2, residualise, covars = base_covars)
  matrix(out, nrow = nrow(M), dimnames = dimnames(M))
}
A <- resid_mat(as.matrix(host_feat))
B <- resid_mat(as.matrix(pf_feat))

perm <- permutation_fwer(A, B, group = meta$SMA)
long <- expand.grid(host = colnames(A), parasite = colnames(B),
                    stringsAsFactors = FALSE)
long$rho <- as.vector(perm$rho)
long$p <- as.vector(outer(seq_len(ncol(A)), seq_len(ncol(B)),
  Vectorize(function(i, j) suppressWarnings(
    cor.test(A[, i], B[, j], method = "spearman")$p.value))))
long$FDR <- p.adjust(long$p, method = "BH")
long$p_FWER_perm <- as.vector(perm$p_fwer)
long$level <- "primary"
long <- long[order(long$FDR), ]

log_msg("pathway-level pairs: %d; FDR<%.2f: %d; permutation FWER<%.2f: %d",
        nrow(long), FDR_SIG, sum(long$FDR < FDR_SIG),
        FDR_SIG, sum(long$p_FWER_perm < FDR_SIG))
log_table(head(long[long$p_FWER_perm < FDR_SIG, ], 10))
save_res(long, "pathway_parasite_residual_correlations")

## =========================================================================
## (c) stepwise adjustment
## =========================================================================
## Each measured factor is added one at a time to see which accounts for the
## coupling, then all together.
z <- function(x) zscore(as.numeric(x))
STEPS <- list(
  "Phenotype, sex, HbAS"  = NULL,
  "+ host neutrophils"    = data.frame(neut = z(scores$Neutrophil)),
  "+ host reticulocytes"  = data.frame(ret  = z(scores$Reticulocyte)),
  "+ parasite maturity"   = data.frame(mat  = z(age[meta$sid, "troph_shift"])),
  "+ parasite read depth" = data.frame(dep  = z(age[meta$sid, "pf_libsize"])),
  "+ parasite RNA fraction" = data.frame(frac = z(pf_fraction)),
  "All of the above"      = data.frame(neut = z(scores$Neutrophil),
                                       ret  = z(scores$Reticulocyte),
                                       mat  = z(age[meta$sid, "troph_shift"]),
                                       dep  = z(age[meta$sid, "pf_libsize"]),
                                       frac = z(pf_fraction))
)

FOCUS <- list(
  c("INTERFERON_GAMMA_RESPONSE", "SPB (130026100)"),
  c("HYPOXIA", "SPB (130026100)"),
  c("INTERFERON_GAMMA_RESPONSE", "CORE_SCORE"),
  c("HYPOXIA", "CORE_SCORE")
)

decomp <- list()
for (fp in FOCUS) {
  if (!all(fp[1] %in% colnames(host_feat), fp[2] %in% colnames(pf_feat))) next
  for (nm in names(STEPS)) {
    cv <- base_covars
    if (!is.null(STEPS[[nm]])) {
      ex <- STEPS[[nm]]; rownames(ex) <- meta$sid
      cv <- cbind(cv, ex)
    }
    rc <- residual_cor(host_feat[, fp[1]], pf_feat[, fp[2]], cv)
    decomp[[length(decomp) + 1L]] <- data.frame(
      pair = sprintf("%s ~ %s", fp[1], fp[2]),
      adjustment = nm, rho = rc$rho, p = rc$p)
  }
}
decomp <- do.call(rbind, decomp)
log_msg("Stepwise adjustment of the pathway-level coupling:")
log_table(decomp)
save_res(decomp, "coordination_decomposition")

## How abundance-dependent is the parasite side?
log_msg("parasite SPB vs parasite RNA fraction: rho = %.2f",
        cor(pf_feat[, "SPB (130026100)"], pf_fraction, method = "spearman"))
log_msg("CORE_SCORE vs parasite RNA fraction:   rho = %.2f",
        cor(pf_feat[, "CORE_SCORE"], pf_fraction, method = "spearman"))

## =========================================================================
## (d) host signature adjusted for parasite RNA fraction
## =========================================================================
frac_cov <- data.frame(pffrac = zscore(pf_fraction), row.names = meta$sid)
host_frac <- run_de(host$counts, meta, "~ sex + HbAS + pffrac + SMA",
                    extra = frac_cov, label = "host + parasite RNA fraction")
summ <- compare_models(host_res, host_frac$res,
                       "baseline vs + parasite RNA fraction")
save_res(host_frac$res, "host_DE_parasite_fraction_adjusted")
save_res(summ, "parasite_fraction_adjustment_summary")

log_msg("done")
