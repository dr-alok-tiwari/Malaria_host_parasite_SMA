#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## install_packages.R — install the packages the pipeline needs
##
##   Rscript install_packages.R
##
## The versions listed below are the ones the reported results were produced
## with, taken from the session information recorded at the time. Bioconductor
## 3.18 matches R 4.3.2. Installing a different Bioconductor release will
## generally still run, but DESeq2, limma and GSVA have all changed defaults
## between releases, so results may shift slightly.
## ---------------------------------------------------------------------------

R_VERSION_USED <- "4.3.2"
BIOC_VERSION   <- "3.18"

if (getRversion() < "4.3") {
  warning("results were produced on R ", R_VERSION_USED,
          "; this is R ", getRversion())
}

CRAN <- c(
  BiocManager = "1.30.22",
  readxl      = "1.4.3",
  ggplot2     = "3.5.0",
  dplyr       = "1.1.4",
  patchwork   = "1.2.0",
  ggrepel     = "0.9.5",
  ggbeeswarm  = "0.7.3",
  openssl     = "2.1.1",
  msigdbr     = "26.1.1",
  nnls        = "1.6",
  matrixStats = "1.2.0"
)

BIOC <- c(
  DESeq2     = "1.42.1",
  edgeR      = "4.0.16",
  limma      = "3.58.1",
  sva        = "3.50.0",
  fgsea      = "1.29.1",
  GSVA       = "1.50.5",
  decoupleR  = "2.8.0",
  genefilter = "1.84.0",
  BiocParallel = "1.36.0"
)

install_missing <- function(pkgs, installer) {
  for (p in names(pkgs)) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message("installing ", p, " (reference version ", pkgs[[p]], ")")
      installer(p)
    } else {
      have <- as.character(utils::packageVersion(p))
      if (have != pkgs[[p]]) {
        message(sprintf("%-12s installed %-10s reference %s", p, have, pkgs[[p]]))
      }
    }
  }
}

install_missing(CRAN, function(p) install.packages(p, repos = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
BiocManager::install(version = BIOC_VERSION, ask = FALSE, update = FALSE)
install_missing(BIOC, function(p) BiocManager::install(p, ask = FALSE, update = FALSE))

message("\nversion check complete; differences from the reference versions are ",
        "listed above")
