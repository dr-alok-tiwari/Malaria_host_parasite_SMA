## ---------------------------------------------------------------------------
## 09_parasite_maturity.R — parasite developmental stage
##
##
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step5_parasite_maturity")

pf       <- read_proc("pf_primary55")
pf_res   <- read_proc("pf_res_primary55")
pf_sva   <- read_proc("pf_res_sva")
pf_annot <- read_proc("pf_annotation")
sv_pf    <- read_proc("sv_pf")
cohort   <- read_proc("analytic_cohort")
meta     <- pf$meta

## --- one-to-one syntenic orthologs ---------------------------------------
orth <- read.delim(file.path(DIR_RAW, "PfKE01_to_Pf3D7_orthologs.txt"),
                   stringsAsFactors = FALSE, check.names = FALSE)
names(orth)[names(orth) == "Gene ID"] <- "pf3d7_id"
names(orth)[names(orth) == "Input Ortholog(s)"] <- "pfke01_id"
orth <- orth[!grepl(",", orth$pfke01_id), ]                 # drop one-to-many
orth <- orth[!duplicated(orth$pf3d7_id) & !duplicated(orth$pfke01_id), ]
orth <- orth[!(duplicated(orth$pf3d7_id, fromLast = TRUE) |
               duplicated(orth$pfke01_id, fromLast = TRUE)), ]
map <- setNames(orth$pf3d7_id, orth$pfke01_id)
log_msg("one-to-one syntenic orthologs retained: %d", length(map))
save_res(data.frame(pfke01_id = names(map), pf3d7_id = unname(map)),
         "PfKE01_Pf3D7_one2one_used")

## --- drop hypervariable exported families --------------------------------
ann <- pf_annot[match(rownames(pf$counts), pf_annot$gene_id), ]
is_hyper <- grepl(paste(HYPERVARIABLE, collapse = "|"),
                  paste(ann$description, ann$symbol), ignore.case = TRUE)
usable <- rownames(pf$counts)[!is_hyper & rownames(pf$counts) %in% names(map)]
log_msg("transcripts usable for maturity estimation: %d (%d hypervariable excluded)",
        length(usable), sum(is_hyper))

## --- Malaria Cell Atlas reference ----------------------------------------
## build_Pf_stage_reference.R writes the 20-bin pseudobulk reference from the
## MCA 10X matrix. It is a separate script because it is slow and its output
## does not change between runs.
ref_path  <- file.path(DIR_RAW, "Pf_stage_reference_MCA_20bins_CPM.csv")
meta_path <- file.path(DIR_RAW, "Pf_stage_reference_MCA_20bins_meta.csv")
if (!file.exists(ref_path)) {
  stop("Run build_Pf_stage_reference.R first; ", basename(ref_path), " is missing.")
}
ref <- as.matrix(read.csv(ref_path, row.names = 1, check.names = FALSE))
binmeta <- read.csv(meta_path, row.names = 1, stringsAsFactors = FALSE)

pf3d7 <- unname(map[usable])
keep <- pf3d7 %in% rownames(ref)
usable <- usable[keep]; pf3d7 <- pf3d7[keep]

R <- log2(ref[pf3d7, , drop = FALSE] + 1)
top <- order(apply(R, 1, var), decreasing = TRUE)[seq_len(min(1000, nrow(R)))]

S <- pf$counts[usable, , drop = FALSE]
lcpm <- log2(t(t(S) / colSums(S)) * 1e6 + 1)

## --- correlation profile per sample --------------------------------------
profiles <- t(apply(lcpm[top, , drop = FALSE], 2, function(x)
  apply(R[top, , drop = FALSE], 2, function(b)
    cor(x, b, method = "spearman"))))
colnames(profiles) <- colnames(ref)
save_res(round(profiles, 4), "parasite_correlation_profiles")

## --- mapping validity ----------------------------------------------------
## The cohort mean profile should track the reference; a permuted ortholog
## mapping should not.
mean_prof <- rowMeans(lcpm[top, , drop = FALSE])
obs <- apply(R[top, , drop = FALSE], 2, function(b)
  cor(mean_prof, b, method = "spearman"))
log_msg("cohort mean profile: max r = %.3f at %s", max(obs), names(which.max(obs)))

set.seed(SEED)
perm_max <- replicate(20, {
  Rp <- R[top, , drop = FALSE]
  rownames(Rp) <- sample(rownames(Rp))
  max(apply(Rp[rownames(R)[top], , drop = FALSE], 2, function(b)
    cor(mean_prof, b, method = "spearman")))
})
log_msg("permuted ortholog mapping: r = %.3f +/- %.3f",
        mean(perm_max), sd(perm_max))

## --- stage calls and the maturity index ----------------------------------
best_bin <- colnames(profiles)[apply(profiles, 1, which.max)]
best_stage <- binmeta[best_bin, "major_stage"]
max_r <- apply(profiles, 1, max)
log_msg("%d of %d samples ring-dominant (median max r = %.2f)",
        sum(best_stage == "ring"), nrow(profiles), median(max_r))

ring_bins  <- rownames(binmeta)[binmeta$major_stage == "ring"]
troph_bins <- rownames(binmeta)[binmeta$major_stage == "early_troph"]
troph_shift <- rowMeans(profiles[, troph_bins, drop = FALSE]) -
               rowMeans(profiles[, ring_bins, drop = FALSE])

## Gametocyte score from canonical sexual-stage markers, computed separately.
GAMETOCYTE <- c("PF3D7_1477700", "PF3D7_0935400", "PF3D7_1031000",
                "PF3D7_1302100", "PF3D7_0905300")
gam_idx <- which(pf3d7 %in% GAMETOCYTE)
gam_score <- if (length(gam_idx)) colMeans(lcpm[gam_idx, , drop = FALSE])
             else rep(NA_real_, ncol(lcpm))

libsize <- colSums(pf$counts)
low_depth <- libsize < 0.2 * median(libsize)
log_msg("samples with < one-fifth of the median parasite reads: %d", sum(low_depth))

age <- data.frame(sid = meta$sid, code = meta$code, sex = meta$sex,
                  HbAS = meta$HbAS, SMA = meta$SMA,
                  best_bin = best_bin, best_stage = best_stage,
                  max_r = max_r, troph_shift = troph_shift[meta$sid],
                  pf_libsize = libsize[meta$sid],
                  gametocyte = gam_score[meta$sid],
                  pf_map_rate = cohort[meta$sid, "parasite_Total mapping rate"],
                  low_depth = low_depth[meta$sid],
                  group = ifelse(meta$SMA == 1, "SMA", "nonSMA"))
save_res(age, "parasite_age_estimates_primary55")

## --- does maturity differ by phenotype? ----------------------------------
test_adj <- function(y, label) {
  fit <- lm(y ~ SMA + sex + HbAS,
            data = data.frame(y = y, SMA = meta$SMA,
                              sex = factor(meta$sex), HbAS = factor(meta$HbAS)))
  p <- summary(fit)$coefficients["SMA", "Pr(>|t|)"]
  log_msg("%s: adjusted P = %.3f", label, p)
  p
}
p_mat <- test_adj(age$troph_shift, "trophozoite-shift index")
p_gam <- test_adj(age$gametocyte,  "gametocyte score")

save_res(data.frame(variable = c("maturity", "gametocyte"),
                    p_adj = c(p_mat, p_gam)), "stage_vs_SMA")

## --- what the maturity index tracks --------------------------------------
log_msg("maturity vs parasite SV1: rho = %.2f",
        cor(age$troph_shift, sv_pf[meta$sid, "SV1"], method = "spearman"))
log_msg("maturity vs parasite library size: rho = %.2f",
        cor(age$troph_shift, age$pf_libsize, method = "spearman"))
save_res(cor(sv_pf[meta$sid, , drop = FALSE],
             as.matrix(age[, c("troph_shift", "gametocyte", "pf_libsize")]),
             method = "spearman"), "pf_SV_vs_stage_spearman")

## --- maturity-adjusted differential expression ---------------------------
mat_cov <- data.frame(maturity = zscore(age$troph_shift), row.names = meta$sid)
pf_mat <- run_de(pf$counts, meta, "~ sex + HbAS + maturity + SMA",
                 extra = mat_cov, label = "pf + maturity")
save_res(pf_mat$res, "parasite_DE_stage_adjusted")
save_proc(pf_mat$res, "pf_res_maturity")

## --- the robust core ------------------------------------------------------
sig_ids <- pf_res$gene_id[!is.na(pf_res$padj) & pf_res$padj < FDR_SIG]
core_tab <- data.frame(
  gene_id   = sig_ids,
  symbol    = pf_annot$symbol[match(sig_ids, pf_annot$gene_id)],
  log2FC    = pf_res$log2FoldChange[match(sig_ids, pf_res$gene_id)],
  FDR_base  = pf_res$padj[match(sig_ids, pf_res$gene_id)],
  FDR_SVs   = pf_sva$padj[match(sig_ids, pf_sva$gene_id)],
  FDR_mat   = pf_mat$res$padj[match(sig_ids, pf_mat$res$gene_id)]
)
core_tab$status <- ifelse(core_tab$FDR_SVs < FDR_SIG & core_tab$FDR_mat < FDR_SIG,
                          "Robust core", "Adjustment-sensitive")
core_tab <- core_tab[order(core_tab$FDR_base), ]
log_msg("robust core (significant under both SV and maturity adjustment): %d of %d",
        sum(core_tab$status == "Robust core"), nrow(core_tab))

## One member of the core belongs to the PHIST family, which is excluded from
## maturity estimation above because expression there tracks antigenic
## variation. Flag it so the caveat in Results is traceable to the data.
core_tab$hypervariable_family <- grepl(
  paste(HYPERVARIABLE, collapse = "|"),
  paste(pf_annot$description[match(core_tab$gene_id, pf_annot$gene_id)],
        core_tab$symbol), ignore.case = TRUE)
log_msg("transcripts from hypervariable exported families: %d of %d (core: %d)",
        sum(core_tab$hypervariable_family), nrow(core_tab),
        sum(core_tab$hypervariable_family & core_tab$status == "Robust core"))

save_res(core_tab, "parasite_21_genes_stage_adjusted")
save_proc(core_tab, "parasite_core_table")

## --- excluding low-depth samples -----------------------------------------
keep_s <- meta$sid[!age$low_depth]
pf_hi <- run_de(pf$counts[, keep_s, drop = FALSE],
                meta[match(keep_s, meta$sid), ],
                "~ sex + HbAS + maturity + SMA",
                extra = mat_cov[keep_s, , drop = FALSE],
                label = "pf + maturity, low-depth samples excluded")
core_ids <- core_tab$gene_id[core_tab$status == "Robust core"]
still <- sum(pf_hi$res$padj[match(core_ids, pf_hi$res$gene_id)] < FDR_SIG,
             na.rm = TRUE)
log_msg("core transcripts still significant after excluding low-depth samples: %d of %d",
        still, length(core_ids))

log_msg("done")
