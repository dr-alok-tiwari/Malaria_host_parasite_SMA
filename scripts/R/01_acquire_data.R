## ---------------------------------------------------------------------------
## 01_acquire_data.R — download source files and record provenance
##
## Downloads every input from its public source, records the URL, access date
## and SHA-256 of each file, and compares the checksum with the archived value
## if one is present. Raw public data are not redistributed; this script
## reconstructs them.
##
## Run time: a few minutes on a normal connection.
## ---------------------------------------------------------------------------

source("R/00_config.R")
suppressPackageStartupMessages({
  library(openssl)
})

log_open("step1_acquire")

## --- manifest -------------------------------------------------------------
## filename, URL, and the SHA-256 observed at first access. A blank archived
## checksum means the file had not yet been pinned; it is recorded on this run.
GEO_SUPP <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=%s&file=%s&format=file"

manifest <- data.frame(
  filename = c(
    "GSE255403_Read_counts.xlsx",
    "GSE255403_Maped_reads.xlsx",
    "GSE255403_QC_summary.xlsx",
    "GSE255403_family.soft.gz",
    "GSE316842_Pf_RNA_read_counts.xlsx",
    "GSE316842_Pf_mapped_reads.xlsx",
    "GSE316842_QC_summary_pf_RNA_reads.xlsx",
    "GSE316842_family.soft.gz",
    "GSE1124-GPL96_series_matrix.txt.gz",
    "GPL96.annot.gz",
    "goa_human.gaf.gz",
    "go-basic.obo"
  ),
  url = c(
    sprintf(GEO_SUPP, ACC_HOST, "GSE255403_Read_counts.xlsx"),
    sprintf(GEO_SUPP, ACC_HOST, "GSE255403_Maped_reads.xlsx"),
    sprintf(GEO_SUPP, ACC_HOST, "GSE255403_QC_summary.xlsx"),
    sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/%s/soft/%s_family.soft.gz",
            ACC_HOST, ACC_HOST),
    sprintf(GEO_SUPP, ACC_PARASITE, "GSE316842_Pf_RNA_read_counts.xlsx"),
    sprintf(GEO_SUPP, ACC_PARASITE, "GSE316842_Pf_mapped_reads.xlsx"),
    sprintf(GEO_SUPP, ACC_PARASITE, "GSE316842_QC_summary_pf_RNA_reads.xlsx"),
    sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE316nnn/%s/soft/%s_family.soft.gz",
            ACC_PARASITE, ACC_PARASITE),
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1124/matrix/GSE1124-GPL96_series_matrix.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz",
    "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz",
    "https://current.geneontology.org/ontology/go-basic.obo"
  ),
  sha256_archived = c(
    "a84ffa8a3d939d057c965d83b1444116998162e252a908989615ac1d4ca6542f",
    "05474e06eddb423d74047bca9ee06df658909e3234b570e6a3d7aa8455da7177",
    "b0b9426f70e7fc52510b24916c1d39f52d6ecab622f2eb73ef36093f90b0badc",
    "ca8d8c1fe45af22cb387df871d9ef4b09b53eba19220dc84253bd9408123f1c4",
    "", "", "", "", "", "", "", ""
  ),
  stringsAsFactors = FALSE
)

## PlasmoDB syntenic orthologs and the Malaria Cell Atlas intra-erythrocytic
## matrix are exported interactively rather than by stable URL. Place them in
## data/raw/ before running 09_parasite_maturity.R:
##   PfKE01_to_Pf3D7_orthologs.txt   (PlasmoDB release 71, one-to-one syntenic)
##   pf10xIDC_counts.csv             (Malaria Cell Atlas 10X IDC counts)
##   pf10xIDC_pheno.csv              (matching cell-level phenotype table)
MANUAL_INPUTS <- c("PfKE01_to_Pf3D7_orthologs.txt",
                   "pf10xIDC_counts.csv", "pf10xIDC_pheno.csv")

## --- download -------------------------------------------------------------
fetch <- function(url, dest, tries = 3) {
  if (file.exists(dest)) return("cached")
  for (i in seq_len(tries)) {
    ok <- tryCatch({
      utils::download.file(url, dest, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 0) return("downloaded")
    Sys.sleep(2 * i)
  }
  "FAILED"
}

manifest$access_date <- NA_character_
manifest$status <- NA_character_
manifest$sha256_observed <- NA_character_
manifest$checksum_match <- NA

for (i in seq_len(nrow(manifest))) {
  dest <- file.path(DIR_RAW, manifest$filename[i])
  manifest$status[i] <- fetch(manifest$url[i], dest)
  manifest$access_date[i] <- format(Sys.Date())
  if (manifest$status[i] == "FAILED") {
    log_msg("FAILED  %s — download it manually from %s",
            manifest$filename[i], manifest$url[i])
    next
  }
  manifest$sha256_observed[i] <- paste(openssl::sha256(file(dest, "rb")))
  arch <- manifest$sha256_archived[i]
  manifest$checksum_match[i] <- if (nzchar(arch)) {
    identical(arch, manifest$sha256_observed[i])
  } else NA
  log_msg("%-12s %-42s %s", manifest$status[i], manifest$filename[i],
          substr(manifest$sha256_observed[i], 1, 16))
}

## --- verify ---------------------------------------------------------------
mismatch <- which(!is.na(manifest$checksum_match) & !manifest$checksum_match)
if (length(mismatch)) {
  log_msg("CHECKSUM MISMATCH in %d file(s): %s",
          length(mismatch), paste(manifest$filename[mismatch], collapse = ", "))
  log_msg("A mismatch means the public file changed since it was pinned.")
  log_msg("Do not proceed without checking what changed.")
} else {
  log_msg("all pinned checksums match")
}

missing_manual <- MANUAL_INPUTS[!file.exists(file.path(DIR_RAW, MANUAL_INPUTS))]
if (length(missing_manual)) {
  log_msg("manual inputs still needed in data/raw/: %s",
          paste(missing_manual, collapse = ", "))
}

save_res(manifest, "raw_data_sources")
log_msg("done")
