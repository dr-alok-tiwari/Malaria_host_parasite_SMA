## ---------------------------------------------------------------------------
## _functions.R — routines shared by more than one step
##
##
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
})

## Fit one DESeq2 model and return the SMA versus non-SMA contrast.
##
##   counts     integer matrix, genes x samples
##   meta       data frame with sid, SMA, sex, HbAS, genotype
##   design_rhs model formula as a string
##   extra      optional data frame of additional covariates, rows in the same
##              order as meta$sid
run_de <- function(counts, meta, design_rhs = "~ sex + HbAS + SMA",
                   extra = NULL, label = "") {
  cd <- data.frame(
    SMA  = factor(ifelse(meta$SMA == 1, "SMA", "nonSMA"),
                  levels = c("nonSMA", "SMA")),
    sex  = factor(tolower(meta$sex)),
    HbAS = factor(ifelse(meta$HbAS == 1, "yes", "no"), levels = c("no", "yes")),
    genotype = factor(meta$genotype),
    row.names = meta$sid
  )
  if (!is.null(extra)) {
    extra <- as.data.frame(extra)
    stopifnot(identical(rownames(extra), rownames(cd)))
    cd <- cbind(cd, extra)
  }
  dds <- DESeqDataSetFromMatrix(countData = counts[, rownames(cd), drop = FALSE],
                                colData = cd,
                                design = as.formula(design_rhs))
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("SMA", "SMA", "nonSMA")))
  res$gene_id <- rownames(res)
  if (nzchar(label)) {
    n  <- sum(res$padj < FDR_SIG, na.rm = TRUE)
    up <- sum(res$padj < FDR_SIG & res$log2FoldChange > 0, na.rm = TRUE)
    log_msg("%s: %d tested, %d at FDR<%.2f (%d higher, %d lower in SMA)",
            label, nrow(res), n, FDR_SIG, up, n - up)
  }
  list(dds = dds, res = res)
}

## Compare an adjusted model with the baseline on the quantities the
## manuscript reports: effect-size correlation, direction retention, overlap.
compare_models <- function(base, adj, label) {
  j <- merge(base[, c("gene_id", "log2FoldChange", "padj")],
             adj[,  c("gene_id", "log2FoldChange", "padj")],
             by = "gene_id", suffixes = c("_base", "_adj"))
  j <- j[!is.na(j$padj_base) & !is.na(j$padj_adj), ]
  sig <- j[j$padj_base < FDR_SIG, ]
  out <- data.frame(
    analysis            = label,
    rho                 = cor(j$log2FoldChange_base, j$log2FoldChange_adj,
                              method = "spearman"),
    n_adjusted_sig      = sum(j$padj_adj < FDR_SIG),
    n_primary_sig       = nrow(sig),
    direction_retained  = sum(sign(sig$log2FoldChange_base) ==
                              sign(sig$log2FoldChange_adj)),
    significant_in_both = sum(sig$padj_adj < FDR_SIG),
    newly_significant   = sum(j$padj_base >= FDR_SIG & j$padj_adj < FDR_SIG)
  )
  log_msg("%s: rho=%.3f; %d significant; %d/%d retain direction; %d in both; %d new",
          label, out$rho, out$n_adjusted_sig, out$direction_retained,
          out$n_primary_sig, out$significant_in_both, out$newly_significant)
  out
}

## Variance-stabilised expression, samples x genes. Used for visualisation and
## exploratory integration only, never for count-model inference.
vst_samples_by_genes <- function(counts, meta) {
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData   = data.frame(
      condition = factor(ifelse(meta$SMA == 1, "SMA", "nonSMA"),
                         levels = c("nonSMA", "SMA")),
      row.names = meta$sid),
    design    = ~ condition)
  dds <- estimateSizeFactors(dds)
  t(assay(vst(dds, blind = TRUE)))
}

## Marker score: mean log2 CPM across the markers of a panel that are present
## in the matrix. Absent markers are dropped and reported.
marker_scores <- function(counts, symbol_map, panels, verbose = TRUE) {
  cpm_log <- log2(t(t(counts) / colSums(counts)) * 1e6 + 1)
  sym <- unname(symbol_map[rownames(counts)])
  out <- matrix(NA_real_, nrow = ncol(counts), ncol = length(panels),
                dimnames = list(colnames(counts), names(panels)))
  coherence <- setNames(rep(NA_real_, length(panels)), names(panels))
  for (p in names(panels)) {
    idx <- which(sym %in% panels[[p]])
    if (!length(idx)) next
    m <- cpm_log[idx, , drop = FALSE]
    out[, p] <- colMeans(m)
    if (nrow(m) > 1) {
      cc <- cor(t(m))
      coherence[p] <- mean(cc[upper.tri(cc)])
    }
    if (verbose) {
      log_msg("%-12s markers found: %d/%d (%s)", p, length(idx),
              length(panels[[p]]),
              paste(sort(unique(sym[idx])), collapse = ","))
    }
  }
  if (verbose) {
    log_msg("Marker coherence (mean within-set r): %s",
            paste(sprintf("%s=%.2f", names(coherence), coherence), collapse = "; "))
  }
  list(scores = as.data.frame(out), coherence = coherence)
}

## Spearman correlation after residualising both vectors on the same
## covariates. Returns rho, the nominal P and the residual vectors.
residual_cor <- function(x, y, covars) {
  rx <- residualise(x, covars)
  ry <- residualise(y, covars)
  ct <- suppressWarnings(cor.test(rx, ry, method = "spearman"))
  list(rho = unname(ct$estimate), p = ct$p.value, rx = rx, ry = ry)
}

## Family-wise error control by permutation: shuffle participants within
## phenotype group and record the maximum absolute correlation over all pairs.
## Returns a P value per pair against that null maximum.
permutation_fwer <- function(A, B, group, n_perm = N_PERM_FWER, seed = SEED) {
  stopifnot(nrow(A) == nrow(B), nrow(A) == length(group))
  obs <- abs(cor(A, B, method = "spearman"))
  set.seed(seed)
  maxnull <- numeric(n_perm)
  idx_by_group <- split(seq_along(group), group)
  for (i in seq_len(n_perm)) {
    perm <- seq_along(group)
    for (g in idx_by_group) perm[g] <- sample(g)
    maxnull[i] <- max(abs(cor(A, B[perm, , drop = FALSE], method = "spearman")))
  }
  pv <- outer(seq_len(nrow(obs)), seq_len(ncol(obs)),
              Vectorize(function(i, j) (1 + sum(maxnull >= obs[i, j])) / (1 + n_perm)))
  dimnames(pv) <- dimnames(obs)
  list(rho = cor(A, B, method = "spearman"), p_fwer = pv, max_null = maxnull)
}
