## Reduce the 20,000-trial HPC results of the treatment-effect (HR) sweep to the
## columns used in joint_plots.qmd, one file per scenario and prognostic setting.
## Same format as results/prevalence_hpc/. Run once from the project root:
##   Rscript plots/prepare_hr_hpc.R

library(data.table)

hpc_dir <- "../Master-Thesis/hpc"   # folder with simulation_analysis_*_hr_hpc/aggregated/
out_dir <- "results/hr_hpc"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

keep_methods <- c("bts_pooled", "bts_filt", "bts_strat",
                  "bts_db_stand_2", "bts_db_stand_3",
                  "bts_db_strata_stand_2", "bts_db_strata_stand_3")
keep_cols <- c("design", "method", "trial", "hr", "hr2", "hr3",
               "prevalence_p1", "prevalence_p2", "prevalence_p3",
               "test_result", "test_coeff", "bias",
               "test_result_T2", "test_coeff_T2", "bias_T2",
               "test_result_T3", "test_coeff_T3", "bias_T3")

for (s in c("1a", "2a", "3a")) {
  file <- file.path(hpc_dir, paste0("simulation_analysis_", s, "_hr_hpc"), "aggregated",
                    paste0("ALL_simulation_", s, "_hr_combined.rds"))
  d <- as.data.table(readRDS(file))[method %in% keep_methods]

  # trials per setting and method (should be 20,000)
  print(d[, .N, by = .(prognostics_effect, hr = round(hr, 3), method)][, .(min_n = min(N), max_n = max(N)), by = prognostics_effect])

  for (v in grep("coeff|bias", keep_cols, value = TRUE)) set(d, j = v, value = round(d[[v]], 5))
  for (p in c("no_prog", "t1_worst_progn")) {
    out <- file.path(out_dir, paste0(s, if (p == "no_prog") "" else "_heterog", ".csv.gz"))
    fwrite(d[prognostics_effect == p, ..keep_cols], out, na = "NA")
    cat("Wrote", out, "\n")
  }
  rm(d); invisible(gc())
}
