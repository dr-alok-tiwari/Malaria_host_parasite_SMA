## ---------------------------------------------------------------------------
## 07_pathway_analysis.R — enrichment, graded across methods and designs
##

## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(fgsea)
  library(GSVA)
  library(msigdbr)
})

log_open("step4_pathways")

host        <- read_proc("host_primary55")
host_res    <- read_proc("host_res_primary55")
host_symbol <- read_proc("host_symbol_map")
sv_host     <- read_proc("sv_host")
scores      <- read_proc("cell_scores")
meta        <- host$meta

## =========================================================================
## (a) GO Biological Process over-representation
## =========================================================================

## --- ontology: BP terms, names, obsolete flags ---------------------------
parse_obo <- function(path) {
  ln <- readLines(path, warn = FALSE)
  id <- name <- ns <- NULL
  obs <- character(0)
  cur <- list()
  recs <- list()
  flush <- function(cur) {
    if (length(cur) && !is.null(cur$id)) recs[[length(recs) + 1L]] <<- cur
  }
  for (l in ln) {
    if (l == "[Term]") { flush(cur); cur <- list() ; next }
    if (startsWith(l, "[") && l != "[Term]") { flush(cur); cur <- list(); next }
    if (!length(l)) next
    if (startsWith(l, "id: GO:"))        cur$id <- sub("^id: ", "", l)
    else if (startsWith(l, "name: "))   cur$name <- sub("^name: ", "", l)
    else if (startsWith(l, "namespace: ")) cur$ns <- sub("^namespace: ", "", l)
    else if (startsWith(l, "is_obsolete: true")) cur$obsolete <- TRUE
  }
  flush(cur)
  keep <- vapply(recs, function(r)
    identical(r$ns, "biological_process") && is.null(r$obsolete), logical(1))
  recs <- recs[keep]
  setNames(vapply(recs, function(r) r$name, character(1)),
           vapply(recs, function(r) r$id, character(1)))
}

go_names <- parse_obo(file.path(DIR_RAW, "go-basic.obo"))
log_msg("GO BP terms (non-obsolete): %d", length(go_names))

## --- annotations: direct GAF assignments, Process aspect only ------------
## Annotations are NOT propagated up the ontology: term sizes in the
## manuscript correspond to direct assignments.
read_gaf <- function(path, bp_ids) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  gaf <- read.delim(con, header = FALSE, comment.char = "!",
                    quote = "", stringsAsFactors = FALSE)
  gaf <- gaf[gaf$V9 == "P" & !grepl("^NOT", gaf$V4) & gaf$V5 %in% bp_ids, ]
  split(gaf$V5, gaf$V3)
}
gene2go <- read_gaf(file.path(DIR_RAW, "goa_human.gaf.gz"), names(go_names))
log_msg("genes with >=1 BP annotation: %d", length(gene2go))

## --- over-representation --------------------------------------------------
run_ora <- function(res, universe_symbols, label) {
  universe <- intersect(universe_symbols, names(gene2go))
  N <- length(universe)
  go2gene <- split(rep(names(gene2go[universe]),
                       lengths(gene2go[universe])),
                   unlist(gene2go[universe], use.names = FALSE))
  go2gene <- go2gene[lengths(go2gene) >= GO_MIN_SIZE &
                     lengths(go2gene) <= GO_MAX_SIZE]
  log_msg("%s: universe %d genes, %d terms tested", label, N, length(go2gene))

  sig <- res[!is.na(res$padj) & res$padj < FDR_SIG, ]
  out <- list()
  for (dir in c("Higher in SMA", "Lower in SMA")) {
    sel <- intersect(sig$gene_name[sig$direction == dir], universe)
    K <- length(sel)
    for (go in names(go2gene)) {
      gs <- go2gene[[go]]
      k <- length(intersect(gs, sel))
      if (k < 1) next
      out[[length(out) + 1L]] <- data.frame(
        direction = dir, go_id = go, term = unname(go_names[go]),
        overlap = k, selected_genes = K, term_size = length(gs), universe = N,
        gene_ratio = k / length(gs),
        pvalue = phyper(k - 1, length(gs), N - length(gs), K, lower.tail = FALSE),
        stringsAsFactors = FALSE)
    }
  }
  tab <- do.call(rbind, out)
  ## BH across the terms tested in both directions
  tab$padj <- p.adjust(tab$pvalue, method = "BH")
  tab <- tab[order(tab$padj, tab$pvalue), ]
  for (dir in unique(tab$direction)) {
    log_msg("  %s: %d terms at FDR<%.2f", dir,
            sum(tab$direction == dir & tab$padj < FDR_SIG), FDR_SIG)
  }
  tab
}

expressed <- unique(na.omit(unname(host_symbol[rownames(host$counts)])))

ora_primary <- run_ora(host_res, intersect(expressed, names(gene2go)),
                       "primary background (annotated expressed genes)")
ora_sens    <- run_ora(host_res, expressed,
                       "sensitivity background (all expressed genes)")

save_res(ora_primary, "host_go_enrichment_primary_background")
save_res(ora_sens,    "host_go_enrichment_all_expressed_background")

## =========================================================================
## (b) and (c) threshold-free and correlation-adjusted testing
## =========================================================================

## --- gene sets ------------------------------------------------------------
hs_h <- msigdbr(species = "Homo sapiens", collection = "H")
hs_c2 <- msigdbr(species = "Homo sapiens", collection = "C2",
                 subcollection = "CP:REACTOME")
sets_hallmark <- split(hs_h$gene_symbol, hs_h$gs_name)
sets_reactome <- split(hs_c2$gene_symbol, hs_c2$gs_name)
sets_gobp <- local({
  universe <- intersect(expressed, names(gene2go))
  g2g <- split(rep(names(gene2go[universe]), lengths(gene2go[universe])),
               unlist(gene2go[universe], use.names = FALSE))
  g2g <- g2g[lengths(g2g) >= GO_MIN_SIZE & lengths(g2g) <= GO_MAX_SIZE]
  setNames(g2g, sprintf("GOBP_%s [%s]", go_names[names(g2g)], names(g2g)))
})
save_proc(list(hallmark = sets_hallmark, reactome = sets_reactome,
               gobp = sets_gobp), "gene_sets_used")

## --- fgsea on the Wald statistic -----------------------------------------
rank_from <- function(res) {
  r <- res[!is.na(res$stat) & !is.na(res$gene_name), ]
  r <- r[!duplicated(r$gene_name), ]
  setNames(r$stat, r$gene_name)
}

run_fgsea <- function(stats, sets, collection) {
  set.seed(SEED)
  fg <- fgsea::fgsea(pathways = sets, stats = stats,
                     minSize = GO_MIN_SIZE, maxSize = GO_MAX_SIZE)
  data.frame(pathway = fg$pathway, size = fg$size, NES = fg$NES,
             padj = fg$padj, collection = collection,
             leadingEdge = vapply(fg$leadingEdge, paste, character(1),
                                  collapse = ";"),
             stringsAsFactors = FALSE)
}

host_sva_res <- read_proc("host_res_sva")
host_sva_res$gene_name <- unname(host_symbol[host_sva_res$gene_id])

fg_base <- rbind(run_fgsea(rank_from(host_res), sets_hallmark, "Hallmark"),
                 run_fgsea(rank_from(host_res), sets_reactome, "Reactome"),
                 run_fgsea(rank_from(host_res), sets_gobp, "GOBP"))
fg_sva  <- rbind(run_fgsea(rank_from(host_sva_res), sets_hallmark, "Hallmark"),
                 run_fgsea(rank_from(host_sva_res), sets_reactome, "Reactome"),
                 run_fgsea(rank_from(host_sva_res), sets_gobp, "GOBP"))

fgsea_all <- merge(fg_base, fg_sva[, c("pathway", "NES", "padj")],
                   by = "pathway", suffixes = c("_base", "_sva"))
for (coll in unique(fgsea_all$collection)) {
  save_res(fgsea_all[fgsea_all$collection == coll, ],
           sprintf("fgsea_%s", coll))
}

## --- CAMERA under four designs -------------------------------------------
## CAMERA estimates and adjusts for inter-gene correlation, which the
## gene-permutation approach in fgsea ignores.
dge <- edgeR::DGEList(counts = host$counts)
dge <- edgeR::calcNormFactors(dge)

z_scores <- as.data.frame(lapply(scores, zscore))
rownames(z_scores) <- meta$sid

designs <- list(
  base  = model.matrix(~ sex + HbAS + SMA,
                       data = data.frame(sex = factor(meta$sex),
                                         HbAS = factor(meta$HbAS),
                                         SMA = meta$SMA)),
  sva   = model.matrix(~ sex + HbAS + SV1 + SV2 + SV3 + SMA,
                       data = cbind(data.frame(sex = factor(meta$sex),
                                               HbAS = factor(meta$HbAS),
                                               SMA = meta$SMA),
                                    as.data.frame(sv_host[meta$sid, ]))),
  M1    = model.matrix(as.formula(paste("~ sex + HbAS +",
                                        paste(M1_SCORES, collapse = " + "), "+ SMA")),
                       data = cbind(data.frame(sex = factor(meta$sex),
                                               HbAS = factor(meta$HbAS),
                                               SMA = meta$SMA),
                                    z_scores[, M1_SCORES, drop = FALSE])),
  M2    = model.matrix(as.formula(paste("~ sex + HbAS +",
                                        paste(M2_SCORES, collapse = " + "), "+ SMA")),
                       data = cbind(data.frame(sex = factor(meta$sex),
                                               HbAS = factor(meta$HbAS),
                                               SMA = meta$SMA),
                                    z_scores[, M2_SCORES, drop = FALSE]))
)

sym <- unname(host_symbol[rownames(host$counts)])

run_camera <- function(design, sets, label) {
  v <- limma::voom(dge, design, plot = FALSE)
  idx <- limma::ids2indices(sets, sym, remove.empty = TRUE)
  cm <- limma::camera(v, idx, design, contrast = ncol(design))
  data.frame(pathway = rownames(cm), n_genes = cm$NGenes,
             direction = cm$Direction, FDR = cm$FDR,
             design = label, stringsAsFactors = FALSE)
}

camera_out <- list()
for (coll in c("Hallmark", "Reactome", "GOBP")) {
  sets <- switch(coll, Hallmark = sets_hallmark,
                 Reactome = sets_reactome, GOBP = sets_gobp)
  parts <- lapply(names(designs), function(d) run_camera(designs[[d]], sets, d))
  long <- do.call(rbind, parts)
  wide <- reshape(long, idvar = c("pathway", "n_genes"),
                  timevar = "design", direction = "wide")
  save_res(wide, sprintf("camera_%s", coll))
  camera_out[[coll]] <- wide
}

hm <- camera_out$Hallmark
rownames(hm) <- hm$pathway
log_msg("CAMERA Hallmark FDR for the five interpreted themes:")
log_table(hm[intersect(HALLMARK_INTERPRETED, rownames(hm)),
             grep("^FDR", names(hm))])
log_msg("IL6-JAK-STAT3 baseline FDR %.3g, M1 FDR %.3g",
        hm["HALLMARK_IL6_JAK_STAT3_SIGNALING", "FDR.base"],
        hm["HALLMARK_IL6_JAK_STAT3_SIGNALING", "FDR.M1"])

## --- pathways significant in all six analyses ----------------------------
## fgsea under two designs plus CAMERA under four.
six <- merge(fgsea_all[fgsea_all$collection == "Hallmark",
                       c("pathway", "padj_base", "padj_sva")],
             hm[, c("pathway", "FDR.base", "FDR.sva", "FDR.M1", "FDR.M2")],
             by = "pathway")
six$n_significant <- rowSums(six[, -1] < FDR_SIG, na.rm = TRUE)
robust <- six$pathway[six$n_significant == 6]
log_msg("Hallmark pathways significant in all six analyses: %d", length(robust))
log_msg("  %s", paste(sort(robust), collapse = ", "))
save_res(six[order(-six$n_significant), ], "hallmark_six_analyses")

## =========================================================================
## (d) GSVA per-sample scores
## =========================================================================
v_base <- limma::voom(dge, designs$base, plot = FALSE)
expr <- v_base$E
rownames(expr) <- sym
expr <- expr[!is.na(rownames(expr)) & !duplicated(rownames(expr)), ]

gp <- GSVA::gsvaParam(exprData = as.matrix(expr), geneSets = sets_hallmark,
                      kcdf = "Gaussian")
gsva_mat <- GSVA::gsva(gp, verbose = FALSE)

fit <- limma::eBayes(limma::lmFit(gsva_mat, designs$base))
gs_base <- limma::topTable(fit, coef = ncol(designs$base), number = Inf)
fit2 <- limma::eBayes(limma::lmFit(gsva_mat, designs$sva))
gs_sva <- limma::topTable(fit2, coef = ncol(designs$sva), number = Inf)

gsva_tab <- data.frame(pathway = rownames(gs_base),
                       diff_base = gs_base$logFC, padj_base = gs_base$adj.P.Val)
gsva_tab <- merge(gsva_tab,
                  data.frame(pathway = rownames(gs_sva),
                             diff_sva = gs_sva$logFC,
                             padj_sva = gs_sva$adj.P.Val), by = "pathway")

log_msg("GSVA Hallmark scores with a case-control difference at FDR<%.2f: %d of %d",
        FDR_SIG, sum(gsva_tab$padj_base < FDR_SIG), nrow(gsva_tab))

save_res(t(gsva_mat), "GSVA_hallmark_scores_primary55")
save_res(gsva_tab,    "GSVA_hallmark_SMA_limma")
save_proc(t(gsva_mat), "gsva_scores")
log_msg("done")
