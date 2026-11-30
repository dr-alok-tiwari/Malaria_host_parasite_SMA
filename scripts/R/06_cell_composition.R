## ---------------------------------------------------------------------------
## 06_cell_composition.R — whole-blood cell-composition proxies
##
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step4")

host        <- read_proc("host_primary55")
host_res    <- read_proc("host_res_primary55")
host_symbol <- read_proc("host_symbol_map")
sv_host     <- read_proc("sv_host")

meta <- host$meta

## --- marker scores --------------------------------------------------------
ms <- marker_scores(host$counts, host_symbol, CELL_PANELS)
scores <- ms$scores
stopifnot(identical(rownames(scores), meta$sid))

out_scores <- data.frame(sid = meta$sid, code = meta$code,
                         SMA = ifelse(meta$SMA == 1, "SMA", "nonSMA"),
                         scores, check.names = FALSE)
save_res(out_scores, "cell_scores_primary55")
save_proc(scores, "cell_scores")

## --- score difference by phenotype, adjusted for sex and HbAS ------------
covars <- data.frame(sex = factor(meta$sex), HbAS = factor(meta$HbAS))

test_score <- function(cell) {
  y <- scores[[cell]]
  fit <- lm(y ~ SMA + sex + HbAS,
            data = cbind(data.frame(y = y, SMA = meta$SMA), covars))
  cf <- summary(fit)$coefficients
  w  <- suppressWarnings(wilcox.test(y[meta$SMA == 1], y[meta$SMA == 0]))
  data.frame(cell = cell,
             diff_SMA = unname(cf["SMA", "Estimate"]),
             p = unname(cf["SMA", "Pr(>|t|)"]),
             wilcox_p = w$p.value)
}

sc_tab <- do.call(rbind, lapply(names(CELL_PANELS), test_score))
sc_tab$FDR <- p.adjust(sc_tab$p, method = "BH")   # across the eight cell types

log_msg("Cell-score difference SMA vs non-SMA (log2-CPM units, adj. sex+HbAS):")
log_table(sc_tab)
save_res(sc_tab, "cell_scores_vs_SMA")

## --- surrogate variables versus cell scores ------------------------------
## This is the step that reinterprets "technical" variance as composition.
sv_cell <- cor(sv_host[meta$sid, , drop = FALSE], as.matrix(scores),
               method = "spearman")
log_msg("Spearman rho, host SVs vs cell scores:")
log_table(round(sv_cell, 2))
save_res(sv_cell, "SV_vs_cell_scores_spearman")

## --- composition-adjusted differential expression ------------------------
z_scores <- as.data.frame(lapply(scores, zscore))
rownames(z_scores) <- meta$sid

m1_design <- paste("~ sex + HbAS +", paste(M1_SCORES, collapse = " + "), "+ SMA")
m2_design <- paste("~ sex + HbAS +", paste(M2_SCORES, collapse = " + "), "+ SMA")

m1 <- run_de(host$counts, meta, m1_design,
             extra = z_scores[, M1_SCORES, drop = FALSE], label = "M1_leukocyte")
m2 <- run_de(host$counts, meta, m2_design,
             extra = z_scores[, M2_SCORES, drop = FALSE], label = "M2_plus_retic")

comp_summary <- rbind(
  compare_models(host_res, m1$res, "baseline vs M1 leucocyte"),
  compare_models(host_res, m2$res, "baseline vs M2 leucocyte + reticulocyte")
)
save_res(comp_summary, "composition_adjustment_summary")

## --- combined per-gene table ---------------------------------------------
comb <- merge(host_res[, c("gene_id", "gene_name", "log2FoldChange", "padj")],
              m1$res[, c("gene_id", "log2FoldChange", "padj")],
              by = "gene_id", suffixes = c("_base", "_M1_leukocyte"))
comb <- merge(comb, m2$res[, c("gene_id", "log2FoldChange", "padj")],
              by = "gene_id")
names(comb) <- c("gene_id", "symbol", "lfc_base", "padj_base",
                 "lfc_M1_leukocyte", "padj_M1_leukocyte",
                 "lfc_M2_plus_retic", "padj_M2_plus_retic")
comb <- comb[order(comb$padj_base), ]
save_res(comb, "host_DE_composition_adjusted")

LEAD <- c("FAM83A", "SLC6A19", "CA2", "NOTCH3", "TMCC2", "DEPP1",
          "SLC2A1", "CITED2", "CA1", "GBP1")
log_msg("Key genes across models:")
log_table(comb[match(LEAD, comb$symbol), ], digits = 3)

save_proc(m1$res, "host_res_M1")
save_proc(m2$res, "host_res_M2")
log_msg("done")
