## ---------------------------------------------------------------------------
## 02_cohort_and_filter.R — participant matching, cohort definition, filtering
##
## 
## ---------------------------------------------------------------------------

source("R/00_config.R")
suppressPackageStartupMessages({
  library(readxl)
  library(edgeR)
})

log_open("step1")

## --- host and parasite count tables --------------------------------------
host_raw <- as.data.frame(read_excel(
  file.path(DIR_RAW, "GSE255403_Read_counts.xlsx")))
pf_raw <- as.data.frame(read_excel(
  file.path(DIR_RAW, "GSE316842_Pf_RNA_read_counts.xlsx")))

## Host table: gene_id, gene_name, then one <sid>_readcount column per child.
names(host_raw) <- sub("_readcount$", "", names(host_raw))
host_sids <- setdiff(names(host_raw), c("gene_id", "gene_name"))
host_counts <- as.matrix(host_raw[, host_sids, drop = FALSE])
rownames(host_counts) <- host_raw$gene_id
host_symbol <- setNames(host_raw$gene_name, host_raw$gene_id)

## Parasite table: Description, gene symbol, pfKE01_geneID, then one column
## per child using the same participant identifiers.
pf_sids <- setdiff(names(pf_raw),
                   c("Description", "Gene symbol in plasmodb", "pfKE01_geneID"))
pf_counts <- as.matrix(pf_raw[, pf_sids, drop = FALSE])
rownames(pf_counts) <- pf_raw$pfKE01_geneID
pf_annot <- data.frame(
  gene_id     = pf_raw$pfKE01_geneID,
  symbol      = pf_raw[["Gene symbol in plasmodb"]],
  description = pf_raw$Description,
  stringsAsFactors = FALSE
)

log_msg("host: %d genes x %d samples (raw)", nrow(host_counts), ncol(host_counts))
log_msg("pf: %d genes x %d samples (raw)", nrow(pf_counts), ncol(pf_counts))

## --- sample metadata from the SOFT files ---------------------------------
## Each sample record carries a phenotype code (e.g. "SMA3", "nonSMA1"), sex,
## haemoglobin genotype and the participant identifier used in the count
## tables. Codes, not column order, are the join key.
parse_soft <- function(path) {
  ln <- readLines(gzfile(path), warn = FALSE)
  starts <- grep("^\\^SAMPLE", ln)
  ends <- c(starts[-1] - 1L, length(ln))
  recs <- lapply(seq_along(starts), function(i) {
    blk <- ln[starts[i]:ends[i]]
    chars <- sub("^!Sample_characteristics_ch1\\s*=\\s*", "",
                 grep("^!Sample_characteristics_ch1", blk, value = TRUE))
    get_char <- function(key) {
      hit <- grep(paste0("^", key, ":"), chars, value = TRUE, ignore.case = TRUE)
      if (!length(hit)) return(NA_character_)
      trimws(sub(paste0("^", key, ":\\s*"), "", hit[1], ignore.case = TRUE))
    }
    title <- trimws(gsub('"', "", sub("^!Sample_title\\s*=\\s*", "",
                   grep("^!Sample_title", blk, value = TRUE)[1])))
    data.frame(
      gsm      = sub("^\\^SAMPLE\\s*=\\s*", "", blk[1]),
      title    = title,
      sid      = get_char("subject id"),
      code     = get_char("phenotype code"),
      sex      = toupper(get_char("Sex")),
      genotype = get_char("genetic variants"),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, recs)
}

soft_host <- parse_soft(file.path(DIR_RAW, "GSE255403_family.soft.gz"))
soft_pf   <- parse_soft(file.path(DIR_RAW, "GSE316842_family.soft.gz"))

## If the SOFT characteristics use different field names in a future release,
## the parse above returns NA and the assertions below will catch it rather
## than letting a silent mis-join through.
stopifnot(any(!is.na(soft_host$code)), any(!is.na(soft_pf$code)))

## --- participant matching -------------------------------------------------
## Exact matching on the participant identifier embedded in the count-table
## column names. No probabilistic linkage.
matched_sids <- intersect(host_sids, pf_sids)
log_msg("matched sids: %d; code disagreements between organisms: %d",
        length(matched_sids),
        sum(mapply(function(s) {
          a <- soft_host$code[match(s, soft_host$sid)]
          b <- soft_pf$code[match(s, soft_pf$sid)]
          !is.na(a) && !is.na(b) && a != b
        }, matched_sids)))

meta <- soft_host[match(matched_sids, soft_host$sid),
                  c("sid", "code", "gsm", "sex", "genotype")]
meta$SMA <- as.integer(grepl("^SMA", meta$code))
meta$HbAS <- as.integer(meta$genotype == "HbAS")
rownames(meta) <- meta$sid

log_msg("   genotype")
log_table(table(SMA = meta$SMA, genotype = meta$genotype))

## HbSS imbalance that motivates the exclusion
hbss_tab <- table(meta$SMA, meta$genotype == EXCLUDE_GENOTYPE)
log_msg("HbSS imbalance Fisher exact P = %.3f", fisher.test(hbss_tab)$p.value)

## --- cohorts --------------------------------------------------------------
meta_sens    <- meta                                            # all 60
meta_primary <- meta[meta$genotype != EXCLUDE_GENOTYPE, ]       # 55

log_msg("primary cohort: n=%d (SMA=%d, non-SMA=%d); female=%d, male=%d; HbAS=%d",
        nrow(meta_primary), sum(meta_primary$SMA == 1), sum(meta_primary$SMA == 0),
        sum(meta_primary$sex == "FEMALE"), sum(meta_primary$sex == "MALE"),
        sum(meta_primary$HbAS == 1))

## --- expression filter ----------------------------------------------------
## CPM >= 1 in at least 16 samples, 16 being the smaller phenotype group.
filter_counts <- function(counts, sids, label) {
  m <- counts[, sids, drop = FALSE]
  keep <- rowSums(edgeR::cpm(m) >= CPM_MIN) >= MIN_SAMPLES
  log_msg("%s: %d -> %d genes after CPM>=%g in >=%d",
          label, nrow(m), sum(keep), CPM_MIN, MIN_SAMPLES)
  m[keep, , drop = FALSE]
}

host_primary <- filter_counts(host_counts, meta_primary$sid, "primary55 host")
pf_primary   <- filter_counts(pf_counts,   meta_primary$sid, "primary55 pf")
host_sens    <- filter_counts(host_counts, meta_sens$sid,    "sens60 host")
pf_sens      <- filter_counts(pf_counts,   meta_sens$sid,    "sens60 pf")

## --- mapping and QC tables ------------------------------------------------
## Joined by phenotype code, then relabelled to participant identifier.
read_map <- function(path, prefix) {
  tb <- as.data.frame(read_excel(path))
  names(tb)[1] <- "code"
  names(tb)[-1] <- paste0(prefix, names(tb)[-1])
  tb
}
map_host <- read_map(file.path(DIR_RAW, "GSE255403_Maped_reads.xlsx"), "host_")
map_pf   <- read_map(file.path(DIR_RAW, "GSE316842_Pf_mapped_reads.xlsx"), "parasite_")

cohort <- merge(meta, map_host, by = "code", all.x = TRUE)
cohort <- merge(cohort, map_pf, by = "code", all.x = TRUE)
cohort$condition <- ifelse(cohort$SMA == 1, "SMA", "nonSMA")
cohort$primary_included <- cohort$genotype != EXCLUDE_GENOTYPE
rownames(cohort) <- cohort$sid

## --- save -----------------------------------------------------------------
save_proc(list(counts = host_primary, meta = meta_primary), "host_primary55")
save_proc(list(counts = pf_primary,   meta = meta_primary), "pf_primary55")
save_proc(list(counts = host_sens,    meta = meta_sens),    "host_sens60")
save_proc(list(counts = pf_sens,      meta = meta_sens),    "pf_sens60")
save_proc(host_symbol, "host_symbol_map")
save_proc(pf_annot,    "pf_annotation")
save_proc(cohort,      "analytic_cohort")

save_res(cohort, "analytic_cohort")
save_res(pf_annot, "pf_gene_annotation")
save_res(data.frame(gene_id = names(host_symbol), symbol = unname(host_symbol)),
         "host_gene_annotation")

log_msg("done")
