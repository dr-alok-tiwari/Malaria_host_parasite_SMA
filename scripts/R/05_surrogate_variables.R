## ---------------------------------------------------------------------------
## 05_surrogate_variables.R — latent technical structure
##
## ---------------------------------------------------------------------------

source("R/00_config.R")
source("R/_functions.R")
suppressPackageStartupMessages({
  library(sva)
})

log_open("step3_surrogate_variables")

cohort      <- read_proc("analytic_cohort")
host        <- read_proc("host_primary55")
pf          <- read_proc("pf_primary55")
host_res    <- read_proc("host_res_primary55")
pf_res      <- read_proc("pf_res_primary55")
host_symbol <- read_proc("host_symbol_map")

## --- estimate surrogate variables ----------------------------------------
estimate_svs <- function(counts, meta, n_sv = N_SV) {
  ## svaseq expects a library-size-normalised matrix with no zero-variance rows
  keep <- rowSums(counts) > 0
  norm <- counts[keep, , drop = FALSE]
  norm <- t(t(norm) / colSums(norm)) * 1e6

  mod <- model.matrix(~ SMA + sex + HbAS,
                      data = data.frame(SMA = factor(meta$SMA),
                                        sex = factor(meta$sex),
                                        HbAS = factor(meta$HbAS)))
  mod0 <- model.matrix(~ sex + HbAS,
                       data = data.frame(sex = factor(meta$sex),
                                         HbAS = factor(meta$HbAS)))
  sv <- sva::svaseq(as.matrix(norm), mod, mod0, n.sv = n_sv)$sv
  colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  rownames(sv) <- meta$sid
  sv
}

sv_host <- estimate_svs(host$counts, host$meta)
sv_pf   <- estimate_svs(pf$counts,   pf$meta)

save_res(sv_host, "host_surrogate_variables")
save_res(sv_pf,   "parasite_surrogate_variables")
save_proc(sv_host, "sv_host")
save_proc(sv_pf,   "sv_pf")

## --- what the surrogate variables track ----------------------------------
describe_svs <- function(sv, rate_col, libsize, organism) {
  rate <- cohort[rownames(sv), rate_col]
  out <- data.frame(
    SV = colnames(sv),
    rho_mapping_rate = apply(sv, 2, function(s) cor(s, rate, method = "spearman")),
    rho_library_size = apply(sv, 2, function(s) cor(s, libsize, method = "spearman"))
  )
  log_msg("%s surrogate variables versus technical covariates:", organism)
  log_table(out)
  out
}

sv_tech <- rbind(
  cbind(organism = "host",
        describe_svs(sv_host, "host_Total mapping rate",
                     colSums(host$counts), "host")),
  cbind(organism = "parasite",
        describe_svs(sv_pf, "parasite_Total mapping rate",
                     colSums(pf$counts), "parasite"))
)
save_res(sv_tech, "SV_vs_technical_covariates")

## --- SV-adjusted differential expression ---------------------------------
sv_design <- paste("~ sex + HbAS +", paste(paste0("SV", seq_len(N_SV)),
                                           collapse = " + "), "+ SMA")

host_sva <- run_de(host$counts, host$meta, sv_design,
                   extra = as.data.frame(sv_host), label = "host + SVs")
pf_sva   <- run_de(pf$counts,   pf$meta,   sv_design,
                   extra = as.data.frame(sv_pf),   label = "pf + SVs")

sv_summary <- rbind(
  compare_models(host_res, host_sva$res, "host baseline vs +SVs"),
  compare_models(pf_res,   pf_sva$res,   "parasite baseline vs +SVs")
)

host_sv_res <- host_sva$res
host_sv_res$gene_name <- unname(host_symbol[host_sv_res$gene_id])

save_res(host_sv_res,  "host_DE_sv_adjusted")
save_res(pf_sva$res,   "parasite_DE_sv_adjusted")
save_res(sv_summary,   "sv_adjustment_summary")
save_proc(host_sva$res, "host_res_sva")
save_proc(pf_sva$res,   "pf_res_sva")

log_msg("done")
