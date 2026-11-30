#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## run_all.R — reproduce the analysis end to end
##
##   Rscript run_all.R            # every step, in order
##   Rscript run_all.R 04 05      # only the steps named
##
## Each step is self-contained: it reads what it needs from data/processed/
## and writes result tables to results/ and a log to logs/. Re-running one
## step therefore does not require re-running the ones before it, provided
## they have been run once.
##
## Expect roughly 40 to 60 minutes for a full run on a laptop, dominated by
## the permutation family-wise control in step 10 and the CAMERA fits in
## step 07. Reduce N_PERM_FWER in R/00_config.R for a faster smoke test.
## ---------------------------------------------------------------------------

STEPS <- c(
  "01" = "R/01_acquire_data.R",          # download sources, record checksums
  "02" = "R/02_cohort_and_filter.R",     # matching, cohorts, expression filter
  "03" = "R/03_qc_and_pca.R",            # mapping rates, PCA, depth confounding
  "04" = "R/04_differential_expression.R",
  "05" = "R/05_surrogate_variables.R",   # latent technical structure
  "06" = "R/06_cell_composition.R",      # marker scores, composition models
  "07" = "R/07_pathway_analysis.R",      # ORA, fgsea, CAMERA, GSVA
  "08" = "R/08_tf_activity.R",           # DoRothEA regulon activity
  "09" = "R/09_parasite_maturity.R",     # stage estimation and adjustment
  "10" = "R/10_integration.R",           # cross-organism coordination
  "11" = "R/11_external_concordance.R",  # pooled Gabonese arrays
  "12" = "R/12_manuscript_tables.R"      # Tables 1, 4, 6, 7
)

args <- commandArgs(trailingOnly = TRUE)
sel <- if (length(args)) {
  unknown <- setdiff(args, names(STEPS))
  if (length(unknown)) {
    stop("unknown step(s): ", paste(unknown, collapse = ", "),
         "\nvalid steps: ", paste(names(STEPS), collapse = ", "))
  }
  STEPS[args]
} else STEPS

cat(sprintf("Running %d step(s)\n", length(sel)))
t_all <- Sys.time()

for (i in seq_along(sel)) {
  script <- sel[i]
  cat(sprintf("\n=== [%s] %s %s\n", names(sel)[i], basename(script),
              strrep("=", max(0, 44 - nchar(basename(script))))))
  t0 <- Sys.time()
  ok <- tryCatch({
    ## local = new.env() keeps each step's objects out of the others' way, so
    ## a stale variable cannot silently carry over between steps.
    source(script, local = new.env(parent = globalenv()), echo = FALSE)
    TRUE
  }, error = function(e) {
    cat("FAILED:", conditionMessage(e), "\n")
    FALSE
  })
  cat(sprintf("--- %s in %.1f min\n", if (ok) "completed" else "FAILED",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!ok) quit(status = 1)
}

cat(sprintf("\nAll steps completed in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_all, units = "mins"))))

## --- record the environment the results came from ------------------------
dir.create("logs", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path("logs", sprintf("sessionInfo_%s.txt", Sys.Date())))
cat("session information written to logs/\n")
