## ---------------------------------------------------------------------------
## 11_external_concordance.R — pooled Gabonese arrays (GSE1124/GPL96)
##
## 
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")

log_open("step8_external")

host_res <- read_proc("host_res_primary55")

## --- series matrix --------------------------------------------------------
path <- file.path(DIR_RAW, "GSE1124-GPL96_series_matrix.txt.gz")
ln <- readLines(gzfile(path), warn = FALSE)
i0 <- grep("^!series_matrix_table_begin", ln)
i1 <- grep("^!series_matrix_table_end", ln)
tab <- read.delim(text = paste(ln[(i0 + 1):(i1 - 1)], collapse = "\n"),
                  check.names = FALSE, stringsAsFactors = FALSE)
rownames(tab) <- gsub('"', "", tab[[1]])
expr <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(expr) <- "numeric"

titles <- gsub('"', "", strsplit(grep("^!Sample_title", ln, value = TRUE)[1],
                                 "\t")[[1]][-1])
accs <- gsub('"', "", strsplit(grep("^!Sample_geo_accession", ln, value = TRUE)[1],
                               "\t")[[1]][-1])
names(titles) <- accs

severe <- accs[grepl("^severe malaria", titles[accs])]
uncomp <- accs[grepl("^uncomplicated malaria", titles[accs])]
log_msg("GSE1124: %d severe-anaemia and %d uncomplicated-malaria pools",
        length(severe), length(uncomp))
stopifnot(length(severe) == 5, length(uncomp) == 5)

## --- probe-level contrast -------------------------------------------------
X <- log2(pmax(expr, 1))
diff <- rowMeans(X[, severe, drop = FALSE]) - rowMeans(X[, uncomp, drop = FALSE])
pv <- apply(X, 1, function(r) {
  tryCatch(t.test(r[severe], r[uncomp], var.equal = FALSE)$p.value,
           error = function(e) NA_real_)
})
probe <- data.frame(probe_id = rownames(X), diff = diff, p = pv,
                    stringsAsFactors = FALSE)
probe <- probe[!is.na(probe$p), ]

## --- map probes to symbols, one representative per symbol ----------------
ap <- readLines(gzfile(file.path(DIR_RAW, "GPL96.annot.gz")), warn = FALSE)
b <- grep("^!platform_table_begin", ap)
e <- grep("^!platform_table_end", ap)
ann <- read.delim(text = paste(ap[(b + 1):(e - 1)], collapse = "\n"),
                  check.names = FALSE, stringsAsFactors = FALSE)
sym <- setNames(ann[["Gene symbol"]], ann$ID)
sym[sym == ""] <- NA
sym[grepl("///", sym)] <- NA            # drop ambiguous multi-gene probes

probe$symbol <- unname(sym[probe$probe_id])
probe <- probe[!is.na(probe$symbol), ]
probe <- probe[order(probe$p), ]
rep_gene <- probe[!duplicated(probe$symbol), ]
rep_gene$fdr <- p.adjust(rep_gene$p, method = "BH")
log_msg("representative gene-level P values: %d", nrow(rep_gene))
save_res(rep_gene, "gse1124_gene_level")

## --- compare with the Kenyan host effects --------------------------------
h <- host_res[!is.na(host_res$gene_name) & !is.na(host_res$padj), ]
m <- merge(h[, c("gene_name", "log2FoldChange", "padj")],
           rep_gene[, c("symbol", "diff", "p", "fdr")],
           by.x = "gene_name", by.y = "symbol")
log_msg("shared gene symbols: %d", nrow(m))

gw <- cor.test(m$log2FoldChange, m$diff, method = "spearman")
log_msg("genome-wide effect correlation: rho = %.3f, P = %.3g",
        unname(gw$estimate), gw$p.value)

big <- m[m$padj < FDR_SIG & abs(m$log2FoldChange) >= LFC_LARGE, ]
big$concordant <- sign(big$log2FoldChange) == sign(big$diff)
bt <- binom.test(sum(big$concordant), nrow(big), p = 0.5)
log_msg("large-effect genes evaluated: %d; concordant: %d (%.1f%%); binomial P = %.3g",
        nrow(big), sum(big$concordant), 100 * mean(big$concordant), bt$p.value)
log_msg("genes with concordant direction and external FDR < %.2f: %d",
        FDR_EXTERNAL, sum(big$concordant & big$fdr < FDR_EXTERNAL))
log_msg("smallest external FDR among the large-effect genes: %.3f", min(big$fdr))
log_msg("smallest external FDR across all shared symbols:    %.3f", min(m$fdr))

save_res(big, "external_large_effect_genes")
save_res(data.frame(
  measure = c("Shared gene symbols", "Genome-wide effect correlation",
              "Large-effect discovery genes evaluated", "Directionally concordant",
              "Two-sided exact binomial P",
              "Genes with concordant direction and external gene-level FDR <0.10",
              "Minimum external gene-level FDR (large-effect genes)"),
  result = c(nrow(m),
             sprintf("Spearman rho=%.3f; P=%.2g", unname(gw$estimate), gw$p.value),
             nrow(big),
             sprintf("%d/%d (%.1f%%)", sum(big$concordant), nrow(big),
                     100 * mean(big$concordant)),
             sprintf("%.2g", bt$p.value),
             sum(big$concordant & big$fdr < FDR_EXTERNAL),
             sprintf("%.2f", min(big$fdr)))),
  "table5_external_concordance")

log_msg("done")
