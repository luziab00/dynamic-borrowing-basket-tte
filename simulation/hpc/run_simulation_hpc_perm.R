#!/usr/bin/env Rscript
# ==============================================================================
# run_simulation_hpc_perm.R
#
# HPC version with permutation tests for dynamic borrowing (basket trial);
# otherwise as run_simulation_hpc.R, an HPC port of run_simulation_hr_new_v2.R.
#
# WHAT CHANGED vs the server version:
#   - The server version vectorised over ALL trials at once with
#     future_map()/future_pmap() (plan(multisession, workers = numCores)),
#     and every worker appended rows to a handful of shared CSV files.
#   - Here, parallelisation is external (SLURM array). Each array task = ONE
#     (scenario, trial) pair: it generates ONE basket-trial dataset and ONE
#     RCT dataset, runs all analyses on just that pair, and writes ONE .rds
#     file. There is no plan()/future_map()/furrr anywhere in this script.
#   - Appending to shared CSVs from many concurrent SLURM tasks is unsafe
#     (race conditions / corrupted rows). Instead every task writes its own
#     .rds; combine_results.R aggregates them afterwards.
#   - furrr's `furrr_options(seed = TRUE)` auto-seeding is replaced by
#     explicit set.seed() calls derived from scenario_id + iter, so each
#     task is independently reproducible regardless of execution order.
#
# PERMUTATION ANALYSIS (added, ported from db_rej_perm_adjusted_weights.R):
#   - Adds 4 variants per trial type (bts / rct), matching the server script:
#       {bts,rct}_db_perm         (strata = FALSE, permutation = 1)
#       {bts,rct}_db_perm2        (strata = FALSE, permutation = 2, cond. perm)
#       {bts,rct}_db_perm_strat   (strata = TRUE,  permutation = 1)
#       {bts,rct}_db_perm2_strat  (strata = TRUE,  permutation = 2, cond. perm)
#   - Uses a single `lambda` (not lambda_2/lambda_3) - must be defined in the
#     input_file, exactly like the server script.
#   - num_permutations is read from inputs$n_permutation if the input_file's
#     make_scenario_inputs() sets it; otherwise falls back to 1000.
#   - alpha_sign_secondary follows the same multiplicity logic as the server
#     script: alpha_sign / 3 if `multiplicity` (top-level, in input_file) is
#     TRUE, else alpha_sign. `multiplicity` defaults to FALSE if undefined.
#   - permutation_db_analysis() already returns its own p-value from the
#     permutation null distribution, so - unlike run_db_variant() - there is
#     no cvlist merge step here.
#
# Array size = nrow(scenario_grid) * nsim
# Get the number before submitting:
#   Rscript -e "source('config/input_simulation_analysis_3a_hr_hpc.R'); cat(nrow(scenario_grid) * nsim, '\n')"
#
# Usage: Rscript run_simulation_hpc.R <input_file> [task_id]
# ==============================================================================

library(tidyverse)

# ---- Load all functions (same as server version) -----------------------------
source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("analysis/dynamic_borrowing_addon.R")   # defines permutation_db_analysis()
source("analysis/pooled_analysis.R")
source("analysis/separate_analysis.R")
source("analysis/interim_analysis.R")
source("utils/helper_functions.R")
source("utils/__init__.R")

# ---- Read config --------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_simulation_hpc.R <input_file> [task_id]")
input_file <- args[1]

source(input_file)
# Defines: scenario_grid, make_scenario_inputs(), nsim, seed, h0, N, threshold,
#          basket_tests, gamma, lambda_2, lambda_3, scaling_tau, alpha_sign, ...

stopifnot(
  "scenario_grid must be defined"        = exists("scenario_grid"),
  "make_scenario_inputs must be defined" = exists("make_scenario_inputs"),
  "nsim must be defined"                 = exists("nsim"),
  "seed must be defined"                 = exists("seed")
)

# --- Decode task ID into (scenario, iteration) --------------------------------
task_id <- if (length(args) >= 2) as.integer(args[2]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
n_scenarios <- nrow(scenario_grid)
total_tasks <- n_scenarios * nsim

if (is.na(task_id) || task_id < 1 || task_id > total_tasks) {
  stop(sprintf("task_id=%d out of range [1, %d]", task_id, total_tasks))
}

scenario_idx <- ceiling(task_id / nsim)
iter         <- task_id - (scenario_idx - 1L) * nsim   # this is the old "trial" number

scenario_row <- scenario_grid[scenario_idx, , drop = FALSE]
inputs       <- make_scenario_inputs(scenario_row)

cat(sprintf("[task %d] scenario %d/%d | trial (iter) %d/%d\n",
            task_id, scenario_idx, n_scenarios, iter, nsim))

# `multiplicity` is optional at top-level in the input_file; default to FALSE.
multiplicity_flag <- if (exists("multiplicity")) multiplicity else FALSE

alpha_sign_secondary <- if (isTRUE(multiplicity_flag)) inputs$alpha_sign / 3 else inputs$alpha_sign

# num_permutations: prefer inputs$n_permutation (set by make_scenario_inputs()),
# fall back to the server script's default of 1000.
n_permutation <- if (!is.null(inputs$n_permutation)) inputs$n_permutation else 1000L

# ---- Output directory ----------------------------------------------------------
config_name <- str_remove(str_remove(basename(input_file), "^input_"), "\\.R$")
output_dir  <- file.path("results", config_name, "permutation",
                          sprintf("scenario_%03d", scenario_row$scenario_id))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Log file setup (one log per scenario; warnings/errors only) ---------------
log_dir  <- file.path("results", config_name, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, sprintf("scenario_%03d.log", scenario_row$scenario_id))

source("simulation/hpc/hpc_helpers.R")   # log_msg(), run_pooled(), run_*_variant()

log_msg("START task %d | scenario %d/%d | trial %d/%d",
        task_id, scenario_idx, n_scenarios, iter, nsim)
log_msg("Host: %s | R version: %s", Sys.info()[["nodename"]], R.version$version.string)

file.copy(input_file, file.path(dirname(output_dir), "input_file.R"), overwrite = TRUE)

# ---- CV lookup tables (read once per task; cheap) -------------------------------
cvlist_bts <- readRDS("results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5.rds")
colnames(cvlist_bts)[5:7] <- c("prevalence_p1", "prevalence_p2", "prevalence_p3")

cvlist_rct <- readRDS("results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5.rds")
colnames(cvlist_rct)[5:7] <- c("prevalence_p1", "prevalence_p2", "prevalence_p3")

# ---- Scenario metadata, attached to every result row ----------------------------
meta <- tibble(
  scenario_id        = scenario_row$scenario_id,
  sim                = iter,
  prevalence_p1      = unname(inputs$prevalence["p1"]),
  prevalence_p2      = unname(inputs$prevalence["p2"]),
  prevalence_p3      = unname(inputs$prevalence["p3"]),
  prev               = inputs$prev,
  prognostics_effect = inputs$prognostics_effect,
  hr                 = inputs$hr,
  hr2                = inputs$hr2,
  hr3                = inputs$hr3
)

# ---- Analysis helpers (basket_test loop replaces the old future_map) ------------

# ---- Deterministic seeding per task (replaces furrr's auto-seeding) -------------
sim_seed_offset <- 10000L * scenario_row$scenario_id + iter

# ---- Run one basket trial + one RCT trial (with error catching) -----------------
result <- withCallingHandlers(
  tryCatch({
    # -- Basket trial ------------------------------------------------------------
    log_msg("Generating basket trial data")
    set.seed(seed + 100000L + sim_seed_offset)
    bts_trial <- simulate_single_trial_basket(
      trial         = iter,
      h0            = inputs$h0,
      N             = inputs$N,
      threshold     = inputs$threshold,
      stopfull      = TRUE,
      probabilities = inputs$prevalence,
      treatments    = c("T1", "T2", "T3"),
      beta_B        = inputs$prognostics,
      delta         = inputs$delta,
      beta_Treat    = inputs$beta_Treat,
      RR            = 5 / inputs$monthfrac,
      recruitment   = "max"
    )

    log_msg("Analysing basket trial")

    log_msg("Analysing basket trial - permutation DB")

    bts_db_perm_lambda2         <- run_perm_variant(bts_trial, inputs$lambda_2, FALSE, 1, "bts_db_perm_lambda2",         "bts")
    bts_db_perm2_lambda2        <- run_perm_variant(bts_trial, inputs$lambda_2, FALSE, 2, "bts_db_perm2_lambda2",        "bts")
    bts_db_perm_strat_lambda2   <- run_perm_variant(bts_trial, inputs$lambda_2, TRUE,  1, "bts_db_perm_strat_lambda2",   "bts")
    bts_db_perm2_strat_lambda2  <- run_perm_variant(bts_trial, inputs$lambda_2, TRUE,  2, "bts_db_perm2_strat_lambda2",  "bts")

    bts_db_perm_lambda3         <- run_perm_variant(bts_trial, inputs$lambda_3, FALSE, 1, "bts_db_perm_lambda3",         "bts")
    bts_db_perm2_lambda3        <- run_perm_variant(bts_trial, inputs$lambda_3, FALSE, 2, "bts_db_perm2_lambda3",        "bts")
    bts_db_perm_strat_lambda3   <- run_perm_variant(bts_trial, inputs$lambda_3, TRUE,  1, "bts_db_perm_strat_lambda3",   "bts")
    bts_db_perm2_strat_lambda3  <- run_perm_variant(bts_trial, inputs$lambda_3, TRUE,  2, "bts_db_perm2_strat_lambda3",  "bts")

    # -- Assemble --------------------------------------------------------------
    res <- dplyr::bind_rows(
      bts_db_perm_lambda2, bts_db_perm2_lambda2, bts_db_perm_strat_lambda2, bts_db_perm2_strat_lambda2,
      bts_db_perm_lambda3, bts_db_perm2_lambda3, bts_db_perm_strat_lambda3, bts_db_perm2_strat_lambda3
    )

    res <- res %>% mutate(across(where(is.list), ~ sapply(., toString)))

    list(results = res, bts_trial = bts_trial)
  }, error = function(e) {
    log_msg("ERROR: %s", conditionMessage(e), level = "ERROR")
    log_msg("Traceback:\n%s", paste(capture.output(traceback()), collapse = "\n"), level = "ERROR")
    log_msg("Task FAILED — no .rds saved for task %d", task_id, level = "ERROR")
    NULL
  }),
  warning = function(w) {
    log_msg("WARNING: %s", conditionMessage(w), level = "WARN")
    invokeRestart("muffleWarning")
  }
)

# ---- Save (only if simulation succeeded) -----------------------------------------
if (!is.null(result)) {
  out_file <- file.path(output_dir, sprintf("iter_%04d.rds", iter))
  saveRDS(result$results, out_file, compress = "xz")
  log_msg("SUCCESS — saved -> %s", out_file)
} else {
  log_msg("SKIPPED saving .rds due to earlier error")
}

log_msg("END task %d", task_id)
