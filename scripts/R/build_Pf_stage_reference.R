# Rebuild Pf_stage_reference_MCA_pseudobulk_CPM.csv from the Malaria Cell Atlas
# (Howick et al. 2019, Science 365:eaaw2619). Downloads the two source files automatically.
mca_dir <- "C:/Users/mishr/OneDrive/Documents/data/raw/MCA_pf10xIDC"
out     <- "C:/Users/mishr/OneDrive/Documents/data/raw/Pf_stage_reference_MCA_pseudobulk_CPM.csv"
base_url <- "https://raw.githubusercontent.com/vhowick/MalariaCellAtlas/master/Expression_Matrices/10X/pf10xIDC/"

dir.create(mca_dir, showWarnings = FALSE, recursive = TRUE)
options(timeout = 600)
for (f in c("pf10xIDC_counts.csv.zip", "pf10xIDC_pheno.csv")) {
  dest <- file.path(mca_dir, f)
  if (!file.exists(dest)) download.file(paste0(base_url, f), dest, mode = "wb")   # mode="wb" is essential on Windows
}
csv <- file.path(mca_dir, "pf10xIDC_counts.csv")
if (!file.exists(csv)) unzip(file.path(mca_dir, "pf10xIDC_counts.csv.zip"), files = "pf10xIDC_counts.csv", exdir = mca_dir)
cat("MD5 of counts zip:", tools::md5sum(file.path(mca_dir, "pf10xIDC_counts.csv.zip")),
    "(expected 7395183a198845c53d44bd2af2dbb4d6)\n")

cnt <- as.matrix(read.csv(csv, row.names = 1, check.names = FALSE))
ph  <- read.csv(file.path(mca_dir, "pf10xIDC_pheno.csv"), row.names = 1, check.names = FALSE)
stopifnot(setequal(colnames(cnt), rownames(ph)))
ph <- ph[colnames(cnt), ]
stages <- c("ring", "early_troph", "late_troph", "schizont")   # 'bulk' = best-correlated Lopez-Barragan stage
ref <- sapply(stages, function(s) { x <- rowSums(cnt[, ph$bulk == s, drop = FALSE]); x / sum(x) * 1e6 })
print(table(ph$bulk)[stages])
write.csv(data.frame(pf3d7_id = rownames(ref), round(ref, 3)), out, row.names = FALSE)
cat("Reference written:", out, "(", nrow(ref), "genes x", ncol(ref), "stages )\n")
