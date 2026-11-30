## ---------------------------------------------------------------------------
## 00_config.R — paths, options, constants, logging helpers
##
## 
## ---------------------------------------------------------------------------

## --- project layout -------------------------------------------------------
ROOT      <- normalizePath(".", mustWork = TRUE)
DIR_RAW   <- file.path(ROOT, "data", "raw")        # downloaded GEO/GO files
DIR_PROC  <- file.path(ROOT, "data", "processed")  # intermediate RDS/CSV
DIR_RES   <- file.path(ROOT, "results")            # analysis result tables
DIR_FIG   <- file.path(ROOT, "figures")
DIR_LOG   <- file.path(ROOT, "logs")

for (d in c(DIR_RAW, DIR_PROC, DIR_RES, DIR_FIG, DIR_LOG)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

## --- reproducibility ------------------------------------------------------
SEED <- 20260826L
set.seed(SEED)
options(stringsAsFactors = FALSE)

## --- cohort and filtering constants --------------------------------------
## The expression filter is counts per million >= CPM_MIN in at least
## MIN_SAMPLES samples, where MIN_SAMPLES is the size of the smaller
## phenotype group in the primary cohort (16 SMA).
CPM_MIN      <- 1
MIN_SAMPLES  <- 16

## Haemoglobin genotype excluded from the primary cohort. HbSS was imbalanced
## by phenotype (4 SMA, 1 non-SMA; Fisher exact P = 0.038) and could dominate
## the contrast, so it is held out of the primary analysis and returned in the
## prespecified sensitivity cohort.
EXCLUDE_GENOTYPE <- "HbSS"

## --- statistical constants -----------------------------------------------
FDR_SIG      <- 0.05    # significance threshold throughout
FDR_EXTERNAL <- 0.10    # gene-level threshold for external support
LFC_LARGE    <- 1       # |log2FC| defining a "large-effect" host gene
N_SV         <- 3       # surrogate variables per organism (capped a priori)
GO_MIN_SIZE  <- 10      # GO BP term size bounds, within the universe
GO_MAX_SIZE  <- 500
N_TOP_PCA    <- 1000    # most-variable genes entering PCA
N_TOP_HOST   <- 40      # host genes entering the pairwise integration
N_PERM_FWER  <- 10000   # permutations for family-wise error control

## --- GEO accessions -------------------------------------------------------
ACC_HOST     <- "GSE255403"          # Kenyan host whole-blood RNA-seq
ACC_PARASITE <- "GSE316842"          # matched P. falciparum RNA-seq
ACC_EXTERNAL <- "GSE1124"            # pooled Gabonese arrays (GPL96)

## --- marker panels for whole-blood composition ---------------------------
## Canonical, lineage-restricted markers. None was chosen using the
## differential-expression results of this study. Markers absent from the
## filtered expression matrix are dropped automatically, which is why the
## eosinophil and platelet panels contribute one marker fewer than defined.
CELL_PANELS <- list(
  Neutrophil   = c("FCGR3B", "FPR2", "CSF3R", "CXCR2", "CMTM2", "MME"),
  Monocyte     = c("FCN1", "CSF1R", "CD14", "VCAN"),
  T_cell       = c("CD3G", "CD28", "CD3E", "CD3D", "TRAT1"),
  B_cell       = c("CD22", "CD79A", "MS4A1", "CD79B", "BANK1", "CD19"),
  NK_cell      = c("SH2D1B", "NCR1", "KLRF1"),
  Eosinophil   = c("IL5RA", "CCR3", "CLC", "SIGLEC8"),
  Platelet     = c("ITGA2B", "GP9", "PPBP", "PF4", "TUBB1"),
  Reticulocyte = c("RHAG", "SLC4A1", "GYPA", "HBD", "SNCA", "ALAS2")
)

## Panels interpreted in the manuscript. Natural killer cells and monocytes
## showed weak within-panel coherence (mean pairwise r = 0.18 and 0.34) and
## are reported but not interpreted.
PANELS_INTERPRETED <- setdiff(names(CELL_PANELS), c("NK_cell", "Monocyte"))

## Composition-adjusted models (Methods, "Whole-blood cell-composition proxies")
M1_SCORES <- c("Neutrophil", "T_cell", "Monocyte")          # leucocyte model
M2_SCORES <- c(M1_SCORES, "Reticulocyte")                   # + reticulocyte

## --- parasite hypervariable families -------------------------------------
## Excluded from developmental-maturity estimation because expression in these
## families reflects antigenic variation rather than stage.
HYPERVARIABLE <- c("PfEMP1", "rifin", "stevor", "PHIST", "FIKK", "SURFIN")

## --- Hallmark pathways carried into the pathway-level integration --------
## The nine sets significant in all six pathway analyses. Five are interpreted
## as host themes; the remaining four are retained for completeness only.
HALLMARK_ROBUST <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_HEME_METABOLISM", "HALLMARK_HYPOXIA", "HALLMARK_NOTCH_SIGNALING",
  "HALLMARK_ADIPOGENESIS", "HALLMARK_APICAL_JUNCTION",
  "HALLMARK_MYOGENESIS", "HALLMARK_XENOBIOTIC_METABOLISM"
)
HALLMARK_INTERPRETED <- HALLMARK_ROBUST[1:5]

## --- logging --------------------------------------------------------------
## Every script writes a plain-text log so that reported numbers can be traced
## to the run that produced them.
.log_con <- new.env(parent = emptyenv())

log_open <- function(step) {
  path <- file.path(DIR_LOG, sprintf("%s_log.txt", step))
  .log_con$path <- path
  writeLines(sprintf("# %s — %s", step, format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
             path)
  invisible(path)
}

log_msg <- function(fmt, ...) {
  txt <- if (length(list(...))) sprintf(fmt, ...) else fmt
  cat(txt, "\n", sep = "")
  if (!is.null(.log_con$path)) {
    cat(txt, "\n", sep = "", file = .log_con$path, append = TRUE)
  }
  invisible(txt)
}

log_table <- function(df, digits = 4) {
  txt <- capture.output(print(as.data.frame(df), digits = digits, row.names = FALSE))
  for (l in txt) log_msg(l)
  invisible(df)
}

## --- small helpers --------------------------------------------------------
save_res <- function(obj, name) {
  path <- file.path(DIR_RES, paste0(name, ".csv"))
  write.csv(obj, path, row.names = is.matrix(obj) || !is.null(rownames(obj)))
  log_msg("wrote %s", basename(path))
  invisible(path)
}

save_proc <- function(obj, name) {
  path <- file.path(DIR_PROC, paste0(name, ".rds"))
  saveRDS(obj, path)
  invisible(path)
}

read_proc <- function(name) {
  readRDS(file.path(DIR_PROC, paste0(name, ".rds")))
}

## Residualise a numeric vector on a model matrix, returning residuals.
residualise <- function(y, covars) {
  stopifnot(is.data.frame(covars), length(y) == nrow(covars))
  fit <- lm(y ~ ., data = cbind(data.frame(y = as.numeric(y)), covars))
  unname(residuals(fit))
}

## Standardise to mean 0, sd 1, tolerating a zero-variance input.
zscore <- function(x) {
  s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}
