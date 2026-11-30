## ---------------------------------------------------------------------------
## 03_qc_and_pca.R — mapping rates, unsupervised structure, depth confounding
##
## 
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step3_qc_pca")

cohort <- read_proc("analytic_cohort")
host <- read_proc("host_primary55")
pf   <- read_proc("pf_primary55")

MODALITIES <- list(
  host     = list(obj = host, rate = "host_Total mapping rate",
                  label = "Host transcriptome"),
  parasite = list(obj = pf,   rate = "parasite_Total mapping rate",
                  label = "Parasite transcriptome")
)

## --- variance-stabilising transformation ---------------------------------
## vst_samples_by_genes() is in R/_functions.R. VST is used for visualisation
## and exploratory integration only; all count-model inference in
## 04_differential_expression.R runs on raw counts.

pca_inputs <- list(metadata = cohort, samples = host$meta$sid)
for (nm in names(MODALITIES)) {
  o <- MODALITIES[[nm]]$obj
  pca_inputs[[nm]] <- vst_samples_by_genes(o$counts, o$meta)
}
save_proc(pca_inputs, "pca_inputs")

## --- PCA ------------------------------------------------------------------
## Top N_TOP_PCA most variable genes, centred and scaled. The sign convention
## keeps the orientation stable across reruns; because it can flip the sign of
## the depth correlation, the absolute value is what gets reported.
compute_pca <- function(mat, rate_col) {
  v <- apply(mat, 2, var)
  top <- mat[, order(v, decreasing = TRUE)[seq_len(min(N_TOP_PCA, length(v)))],
             drop = FALSE]
  p <- prcomp(top, center = TRUE, scale. = TRUE)

  sgn <- sign(p$x[1, 1:2]); sgn[sgn == 0] <- 1
  coords <- sweep(p$x[, 1:2, drop = FALSE], 2, sgn, `*`)
  ev <- 100 * p$sdev^2 / sum(p$sdev^2)

  depth <- 100 * cohort[rownames(coords), rate_col]
  ct <- lapply(1:2, function(k)
    suppressWarnings(cor.test(coords[, k], depth, method = "spearman")))

  list(coords = coords, ev = ev[1:2],
       rho  = vapply(ct, function(x) unname(x$estimate), numeric(1)),
       pval = vapply(ct, function(x) x$p.value, numeric(1)),
       depth = depth)
}

fmt_p <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)

pca <- list()
for (nm in names(MODALITIES)) {
  spec <- MODALITIES[[nm]]
  pca[[nm]] <- compute_pca(pca_inputs[[nm]], spec$rate)
  r <- pca[[nm]]
  log_msg("%s: PC1 %.1f%%, PC2 %.1f%%", nm, r$ev[1], r$ev[2])
  log_msg("  PC1 vs depth |rho| = %.2f (%s); PC2 vs depth |rho| = %.2f (%s)",
          abs(r$rho[1]), fmt_p(r$pval[1]), abs(r$rho[2]), fmt_p(r$pval[2]))

  grp <- host$meta[rownames(r$coords), "SMA"]
  w <- wilcox.test(r$depth[grp == 0], r$depth[grp == 1])
  log_msg("  mapping rate non-SMA median %.1f%%, SMA %.1f%%, Wilcoxon %s",
          median(r$depth[grp == 0]), median(r$depth[grp == 1]), fmt_p(w$p.value))

  out <- data.frame(sid = rownames(r$coords), PC1 = r$coords[, 1],
                    PC2 = r$coords[, 2], mapping_rate = r$depth,
                    condition = ifelse(grp == 1, "SMA", "nonSMA"),
                    var_PC1 = r$ev[1], var_PC2 = r$ev[2])
  save_res(out, sprintf("pca_%s_primary55", nm))
}

save_proc(pca, "pca_results")
log_msg("done")
