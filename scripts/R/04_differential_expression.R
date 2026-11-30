## ---------------------------------------------------------------------------
## 04_differential_expression.R — organism-specific differential expression
##
## Primary design:     ~ sex + HbAS + SMA      (55 participants, HbSS excluded)
## Sensitivity design: ~ sex + genotype + SMA  (all 60 matched participants)
##
## Multiplicity is controlled separately within each organism, so a host and a
## parasite FDR are never pooled.
##
## Expected (Results, "Host/Parasite transcriptional associations"):
##   host     16,532 tested, 1,624 at FDR<0.05 (924 higher, 700 lower)
##   parasite  3,197 tested,    21 at FDR<0.05 (  9 higher,  12 lower)
##   sensitivity: host rho 0.984, parasite rho 0.947 against the primary
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step2_differential_expression")

host_symbol <- read_proc("host_symbol_map")
pf_annot    <- read_proc("pf_annotation")

## run_de() and compare_models() live in R/_functions.R so that every
## adjusted model downstream is fitted by identical code.

annotate_host <- function(res) {
  res$gene_name <- unname(host_symbol[res$gene_id])
  res$fdr_significant <- !is.na(res$padj) & res$padj < FDR_SIG
  res$direction <- ifelse(res$log2FoldChange > 0, "Higher in SMA", "Lower in SMA")
  res[order(res$padj), ]
}

annotate_pf <- function(res) {
  m <- match(res$gene_id, pf_annot$gene_id)
  res$symbol <- pf_annot$symbol[m]
  res$description <- pf_annot$description[m]
  res$fdr_significant <- !is.na(res$padj) & res$padj < FDR_SIG
  res$direction <- ifelse(res$log2FoldChange > 0, "Higher in SMA", "Lower in SMA")
  res[order(res$padj), ]
}

## --- primary cohort -------------------------------------------------------
host <- read_proc("host_primary55")
pf   <- read_proc("pf_primary55")

host_de <- run_de(host$counts, host$meta, label = "host primary55")
pf_de   <- run_de(pf$counts,   pf$meta,   label = "pf primary55")

host_res <- annotate_host(host_de$res)
pf_res   <- annotate_pf(pf_de$res)

save_res(host_res, "host_differential_expression")
save_res(pf_res,   "parasite_differential_expression")
save_proc(host_de$dds, "host_dds_primary55")
save_proc(pf_de$dds,   "pf_dds_primary55")
save_proc(host_res, "host_res_primary55")
save_proc(pf_res,   "pf_res_primary55")

## --- sensitivity cohort: HbSS included -----------------------------------
host_s <- read_proc("host_sens60")
pf_s   <- read_proc("pf_sens60")

host_sens <- run_de(host_s$counts, host_s$meta, "~ sex + genotype + SMA",
                    label = "host sens60")
pf_sens   <- run_de(pf_s$counts,   pf_s$meta,   "~ sex + genotype + SMA",
                    label = "pf sens60")

## --- primary versus sensitivity ------------------------------------------
sens_summary <- rbind(
  compare_models(host_res, host_sens$res, "host primary vs HbSS-inclusive"),
  compare_models(pf_res,   pf_sens$res,   "parasite primary vs HbSS-inclusive")
)

save_res(host_sens$res, "host_DE_sens60")
save_res(pf_sens$res,   "parasite_DE_sens60")
save_res(sens_summary,  "hbss_sensitivity_summary")

## --- manuscript tables 2 and 3 -------------------------------------------
tab2 <- head(host_res[, c("gene_name", "log2FoldChange", "padj")], 12)
names(tab2) <- c("Gene", "log2 fold change", "FDR")
save_res(tab2, "table2_top_host_transcripts")

tab3 <- head(pf_res[, c("gene_id", "symbol", "log2FoldChange", "padj")], 12)
names(tab3) <- c("Feature", "Symbol", "log2 fold change", "FDR")
save_res(tab3, "table3_top_parasite_transcripts")

log_msg("done")
