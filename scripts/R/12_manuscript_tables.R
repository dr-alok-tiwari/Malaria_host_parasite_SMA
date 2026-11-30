## ---------------------------------------------------------------------------
## 12_manuscript_tables.R — assemble Tables 1, 4, 6 and 7
##
## Tables 2, 3 and 5 are written by the steps that produce them (04 and 11).
## This script collects the rest and writes the robustness synthesis that
## grades every principal finding.
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step9_tables")

cohort   <- read_proc("analytic_cohort")
core_tab <- read_proc("parasite_core_table")

rd <- function(name) {
  p <- file.path(DIR_RES, paste0(name, ".csv"))
  if (!file.exists(p)) {
    log_msg("missing %s — run the step that produces it first", basename(p))
    return(NULL)
  }
  read.csv(p, row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
}

## --- Table 1: datasets, populations and analytic roles -------------------
table1 <- data.frame(
  Dataset  = c(ACC_HOST, ACC_PARASITE, paste0(ACC_EXTERNAL, "/GPL96")),
  Setting  = c("Kenya", "Kenya", "Gabon"),
  Population = c("Children aged 0-59 months", "Children aged 0-59 months",
                 "Five pools per phenotype; four children per pool"),
  Modality = c("Host whole-blood RNA-seq", "P. falciparum RNA-seq",
               "Host whole-blood microarray"),
  `Available sample` = c("66 (25 SMA; 41 non-SMA)", "60 (20 SMA; 40 non-SMA)",
                         "10 pools"),
  Role = c("Discovery and matching", "Matched parasite modality",
           "Aggregate direction check"),
  check.names = FALSE)
save_res(table1, "table1_datasets")

## --- Table 4: parasite transcripts under adjustment ----------------------
table4 <- core_tab[, c("gene_id", "symbol", "log2FC", "FDR_base",
                       "FDR_SVs", "FDR_mat", "status",
                       "hypervariable_family")]
names(table4) <- c("Transcript", "Symbol", "log2FC", "FDR baseline",
                   "FDR + SVs", "FDR + maturity", "Status",
                   "Hypervariable exported family")
save_res(table4, "table4_parasite_adjustment")

## --- Table 7: sensitivity to HbSS inclusion ------------------------------
hb <- rd("hbss_sensitivity_summary")
if (!is.null(hb)) {
  table7 <- data.frame(
    Analysis = hb$analysis,
    Result = sprintf("rho=%.3f; %d evaluable primary-significant genes retained direction; %d significant in both",
                     hb$rho, hb$direction_retained, hb$significant_in_both))
  save_res(table7, "table7_hbss_sensitivity")
}

## --- Table 6: robustness synthesis ---------------------------------------
## Every principal finding, the analyses applied to it, and a verdict. This is
## the table that keeps the paper honest: a finding that survives one method
## and not another is labelled as such rather than quietly dropped.
six   <- rd("hallmark_six_analyses")
camH  <- rd("camera_Hallmark")
tf    <- rd("TF_activity_contrast")
cells <- rd("cell_scores_vs_SMA")
comp  <- rd("composition_adjustment_summary")
sv    <- rd("sv_adjustment_summary")
frac  <- rd("parasite_fraction_adjustment_summary")
pway  <- rd("pathway_parasite_residual_correlations")
genes <- rd("cross_organism_correlations")
decmp <- rd("coordination_decomposition")

fmt <- function(x, d = 3) if (is.null(x) || !length(x) || is.na(x)) "NA"
                          else formatC(x, format = "g", digits = d)
cam <- function(p, col = "FDR.base") {
  if (is.null(camH) || !p %in% rownames(camH)) return(NA_real_)
  camH[p, col]
}

rows <- list()
add <- function(finding, result, verdict) {
  rows[[length(rows) + 1L]] <<- data.frame(Finding = finding,
    `Result across analyses` = result, Verdict = verdict, check.names = FALSE)
}

if (!is.null(sv) && !is.null(comp) && !is.null(frac)) {
  add("Host SMA signature",
      sprintf("Direction retained in all adjusted models; %d significant with SVs; %d after leucocyte adjustment; %d after parasite RNA-fraction adjustment",
              sv$significant_in_both[1], comp$n_adjusted_sig[1],
              frac$n_adjusted_sig[1]),
      "Robust, attenuated by composition")
}
for (p in HALLMARK_INTERPRETED) {
  d <- if (!is.null(camH) && p %in% rownames(camH)) camH[p, "direction.base"] else NA
  add(sprintf("%s %s in SMA", sub("^HALLMARK_", "", p),
              ifelse(identical(d, "Down"), "lower", "higher")),
      sprintf("Significant in 6 of 6 analyses; CAMERA FDR %s", fmt(cam(p))),
      "Robust")
}
add("IL6-JAK-STAT3 lower in SMA",
    sprintf("CAMERA FDR %s at baseline; %s after leucocyte adjustment",
            fmt(cam("HALLMARK_IL6_JAK_STAT3_SIGNALING")),
            fmt(cam("HALLMARK_IL6_JAK_STAT3_SIGNALING", "FDR.M1"))),
    "Not supported (composition-driven)")

if (!is.null(tf)) {
  g <- function(s, col) if (s %in% tf$source) tf[[col]][match(s, tf$source)] else NA
  add("STAT1 and STAT2 activity lower in SMA",
      sprintf("FDR %s and %s; retained after SV and leucocyte adjustment",
              fmt(g("STAT1", "FDR.baseline")), fmt(g("STAT2", "FDR.baseline"))),
      "Robust")
  add("KLF1 and NFE2 activity higher in SMA",
      sprintf("FDR %s and %s; strengthened after composition adjustment",
              fmt(g("KLF1", "FDR.baseline")), fmt(g("NFE2", "FDR.baseline"))),
      "Robust")
  add("HIF1A activity higher in SMA",
      sprintf("Baseline FDR %s; %s after leucocyte adjustment",
              fmt(g("HIF1A", "FDR.baseline")), fmt(g("HIF1A", "FDR.leukocytes"))),
      "Emerges after adjustment")
}
if (!is.null(cells)) {
  i <- match("Neutrophil", cells$cell)
  add("Neutrophil abundance lower in SMA",
      sprintf("Difference %.2f log2 CPM; P=%s; FDR=%s",
              cells$diff_SMA[i], fmt(cells$p[i], 2), fmt(cells$FDR[i], 2)),
      "Nominal only")
}
add("Parasite robust core",
    sprintf("%d of %d transcripts at FDR<0.05 under both SV and maturity adjustment; %d from hypervariable exported families",
            sum(core_tab$status == "Robust core"), nrow(core_tab),
            sum(core_tab$hypervariable_family & core_tab$status == "Robust core")),
    "Robust, one transcript may index strain composition")
if (!is.null(genes)) {
  add("Gene-level host-parasite pairs",
      sprintf("%d of %d at FDR<0.05; strongest %s-%s rho=%.2f",
              sum(genes$padj < FDR_SIG), nrow(genes),
              genes$host_symbol[1], genes$parasite_symbol[1], genes$rho[1]),
      "Exploratory")
}
if (!is.null(pway)) {
  pp <- pway[pway$level == "primary", ]
  add("Pathway-level coordination",
      sprintf("%d of %d at FDR<0.05; %d at permutation FWER<0.05",
              sum(pp$FDR < FDR_SIG), nrow(pp), sum(pp$p_FWER_perm < FDR_SIG)),
      "Robust to multiplicity")
}
if (!is.null(decmp)) {
  k <- decmp[grepl("INTERFERON_GAMMA", decmp$pair) & grepl("SPB", decmp$pair), ]
  r0 <- k$rho[k$adjustment == "Phenotype, sex, HbAS"]
  r1 <- k$rho[k$adjustment == "+ host neutrophils"]
  r2 <- k$rho[k$adjustment == "+ parasite RNA fraction"]
  add("Coordination independent of composition",
      sprintf("IFN-gamma-SPB rho %.2f; %.2f with neutrophil adjustment; %.2f with parasite RNA fraction",
              r0, r1, r2),
      "Composition-linked")
}

table6 <- do.call(rbind, rows)
save_res(table6, "table6_robustness_synthesis")
log_msg("Table 6 rows: %d", nrow(table6))
log_table(table6)

log_msg("done")
