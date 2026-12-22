## Reduce the 20,000-trial HPC results of the sample-size variation to the
## columns used in sample_size_variation.qmd, one file per scenario.
## Same format as results/prevalence_hpc/ and results/hr_hpc/. Run once from
## the project root:
##   Rscript plots/prepare_sample_size_hpc.R

library(data.table)

hpc_dir <- "../Master-Thesis/hpc"   # folder with simulation_analysis_*_sample_size_hpc/aggregated/
out_dir <- "results/sample_size_hpc"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

keep_methods <- c("bts_pooled", "bts_filt", "bts_strat",
                  "bts_db_stand_2", "bts_db_stand_3",
                  "bts_db_strata_stand_2", "bts_db_strata_stand_3")
keep_cols <- c("design", "method", "scenario_id", "N", "sim", "hr", "hr2", "hr3",
               "test_result", "test_coeff", "bias",
               "test_result_T2", "test_coeff_T2", "bias_T2",
               "test_result_T3", "test_coeff_T3", "bias_T3")

for (s in c("1a", "1b", "2a", "3a")) {
  file <- file.path(hpc_dir, paste0("simulation_analysis_", s, "_sample_size_hpc"), "aggregated",
                    paste0("ALL_simulation_analysis_", s, "_sample_size_hpc_combined.rds"))
  d <- as.data.table(readRDS(file))[method %in% keep_methods]

  # total sample size of the scenario (N_Treat + N_Control is the full trial size N)
  d[, N := N_Treat + N_Control]

  # trials per N and method (should be 20,000), and one N per scenario
  print(d[, .(n = .N), by = .(N, method)][, .(setting = s, min_n = min(n), max_n = max(n), sizes = paste(sort(unique(N)), collapse = "/"))])
  stopifnot(d[, uniqueN(N), by = scenario_id][, all(V1 == 1)])

  for (v in grep("coeff|bias", keep_cols, value = TRUE)) set(d, j = v, value = round(d[[v]], 5))
  out <- file.path(out_dir, paste0(s, ".csv.gz"))
  fwrite(d[, ..keep_cols], out, na = "NA")
  cat("Wrote", out, "\n")
  rm(d); invisible(gc())
}
