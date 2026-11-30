## ---------------------------------------------------------------------------
## 08_tf_activity.R — inferred transcription-factor activity
##
##
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")
suppressPackageStartupMessages({
  library(decoupleR)
  library(limma)
})

log_open("step7")

host        <- read_proc("host_primary55")
host_symbol <- read_proc("host_symbol_map")
meta        <- host$meta

res_base <- read_proc("host_res_primary55")
res_sva  <- read_proc("host_res_sva")
res_M1   <- read_proc("host_res_M1")
res_M2   <- read_proc("host_res_M2")

## --- regulons -------------------------------------------------------------
## DoRothEA, confidence levels A to C (Garcia-Alonso et al.). CollecTRI is
## the newer default in decoupleR but is a different resource; the manuscript
## reports DoRothEA, so that is what is used here.
net <- decoupleR::get_dorothea(organism = "human", levels = c("A", "B", "C"))
log_msg("DoRothEA A-C: %d TFs, %d TF-target edges",
        length(unique(net$source)), nrow(net))

## --- contrast-level activity ---------------------------------------------
## One column of Wald statistics per design; decoupleR's univariate linear
## model turns each into a regulator activity score.
stat_matrix <- function(res_list) {
  symbol_of <- function(r) unname(host_symbol[r$gene_id])
  common <- Reduce(intersect, lapply(res_list, function(r) {
    s <- symbol_of(r); s[!is.na(s) & !is.na(r$stat)]
  }))
  common <- unique(common)
  m <- sapply(res_list, function(r) {
    s <- symbol_of(r)
    v <- r$stat[match(common, s)]
    v
  })
  rownames(m) <- common
  m[complete.cases(m), , drop = FALSE]
}

designs <- list(baseline = res_base, SVs = res_sva,
                leukocytes = res_M1, leuko_retic = res_M2)
mat <- stat_matrix(designs)
log_msg("genes entering activity inference: %d", nrow(mat))

acts <- decoupleR::run_ulm(mat = mat, network = net,
                           .source = "source", .target = "target",
                           .mor = "mor", minsize = 5)

wide <- reshape(as.data.frame(acts[, c("source", "condition", "score", "p_value")]),
                idvar = "source", timevar = "condition", direction = "wide")
names(wide) <- sub("^score\\.", "score.", names(wide))

## FDR within each design
for (d in names(designs)) {
  pc <- paste0("p_value.", d)
  if (pc %in% names(wide)) wide[[paste0("FDR.", d)]] <- p.adjust(wide[[pc]], "BH")
}

## A regulator is "robust" when it keeps direction and significance under the
## baseline, surrogate-variable and leucocyte-adjusted models.
sig <- function(d) !is.na(wide[[paste0("FDR.", d)]]) &
  wide[[paste0("FDR.", d)]] < FDR_SIG
same_sign <- sign(wide$score.baseline) == sign(wide$score.SVs) &
  sign(wide$score.baseline) == sign(wide$score.leukocytes)
wide$robust <- sig("baseline") & sig("SVs") & sig("leukocytes") & same_sign

## Interpretation is limited to regulators expressed in whole blood.
expressed_syms <- unique(na.omit(unname(host_symbol[rownames(host$counts)])))
wide$tf_expressed <- wide$source %in% expressed_syms

log_msg("TFs whose own gene is expressed in blood: %d of %d",
        sum(wide$tf_expressed), nrow(wide))
log_msg("TFs tested: %d; FDR<%.2f baseline: %d; robust: %d",
        nrow(wide), FDR_SIG, sum(sig("baseline")), sum(wide$robust))

PRESPEC <- c("STAT1", "STAT2", "IRF1", "IRF9", "KLF1", "NFE2", "HIF1A",
             "MYC", "GATA1", "TAL1", "SPI1", "FOXO3", "CEBPB", "ATF4")
log_msg("Pre-specified TFs:")
log_table(wide[match(PRESPEC, wide$source),
               c("source", "score.baseline", "FDR.baseline",
                 "score.leukocytes", "FDR.leukocytes")])

save_res(wide, "TF_activity_contrast")

## --- per-sample activity --------------------------------------------------
## Estimated from gene-centred variance-stabilised expression, then tested
## with limma under the baseline and composition-adjusted designs.
vst_mat <- t(vst_samples_by_genes(host$counts, meta))       # genes x samples
rownames(vst_mat) <- unname(host_symbol[rownames(host$counts)])
vst_mat <- vst_mat[!is.na(rownames(vst_mat)) & !duplicated(rownames(vst_mat)), ]
vst_centred <- vst_mat - rowMeans(vst_mat)

acts_s <- decoupleR::run_ulm(mat = vst_centred, network = net,
                             .source = "source", .target = "target",
                             .mor = "mor", minsize = 5)
save_res(acts_s[, c("condition", "source", "score")],
         "TF_activity_per_sample_scores")

act_mat <- reshape(as.data.frame(acts_s[, c("source", "condition", "score")]),
                   idvar = "source", timevar = "condition", direction = "wide")
rownames(act_mat) <- act_mat$source
act_mat <- as.matrix(act_mat[, -1, drop = FALSE])
colnames(act_mat) <- sub("^score\\.", "", colnames(act_mat))
act_mat <- act_mat[, meta$sid, drop = FALSE]

scores <- read_proc("cell_scores")
z_scores <- as.data.frame(lapply(scores, zscore)); rownames(z_scores) <- meta$sid

d_base <- model.matrix(~ sex + HbAS + SMA,
                       data = data.frame(sex = factor(meta$sex),
                                         HbAS = factor(meta$HbAS), SMA = meta$SMA))
d_comp <- model.matrix(~ sex + HbAS + Neutrophil + Reticulocyte + SMA,
                       data = cbind(data.frame(sex = factor(meta$sex),
                                               HbAS = factor(meta$HbAS),
                                               SMA = meta$SMA),
                                    z_scores[, c("Neutrophil", "Reticulocyte")]))

tt <- function(design) {
  f <- limma::eBayes(limma::lmFit(act_mat, design))
  limma::topTable(f, coef = ncol(design), number = Inf)
}
t_base <- tt(d_base); t_comp <- tt(d_comp)

per_sample <- merge(
  data.frame(TF = rownames(t_base), diff_base = t_base$logFC,
             FDR_base = t_base$adj.P.Val),
  data.frame(TF = rownames(t_comp), diff_comp = t_comp$logFC,
             FDR_comp = t_comp$adj.P.Val), by = "TF")

log_msg("Per-sample TF activity (limma, SMA): %d FDR<%.2f; %d after neutrophil + reticulocyte adjustment",
        sum(per_sample$FDR_base < FDR_SIG), FDR_SIG,
        sum(per_sample$FDR_comp < FDR_SIG))

save_res(per_sample, "TF_activity_per_sample_limma")
log_msg("done")
