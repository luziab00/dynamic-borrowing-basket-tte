#!/usr/bin/env Rscript
# ==============================================================================
# run_simulation_hpc_rct_perm.R
#
# RCT version of run_simulation_hpc.R (basket). Same structure:
# each SLURM array task = ONE (scenario, trial) pair -> ONE RCT dataset,
# 8 permutation-DB variants, ONE .rds file.
#
# Array size = nrow(scenario_grid) * nsim
# Usage: Rscript simulation/hpc/run_simulation_hpc_rct_perm.R <input_file> [task_id]
# ==============================================================================

library(tidyverse)

# ---- Load all functions -------------------------------------------------------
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
if (length(args) < 1) stop("Usage: Rscript run_simulation_hpc_rct.R <input_file> [task_id]")
input_file <- args[1]

source(input_file)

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
iter         <- task_id - (scenario_idx - 1L) * nsim

scenario_row <- scenario_grid[scenario_idx, , drop = FALSE]
inputs       <- make_scenario_inputs(scenario_row)

cat(sprintf("[task %d] scenario %d/%d | trial (iter) %d/%d\n",
            task_id, scenario_idx, n_scenarios, iter, nsim))

multiplicity_flag    <- if (exists("multiplicity")) multiplicity else FALSE
alpha_sign_secondary <- if (isTRUE(multiplicity_flag)) inputs$alpha_sign / 3 else inputs$alpha_sign
n_permutation        <- if (!is.null(inputs$n_permutation)) inputs$n_permutation else 1000L

# ---- Output directory (separate from basket, so files don't overwrite) ---------
config_name <- paste0(str_remove(str_remove(basename(input_file), "^input_"), "\\.R$"), "_rct")
output_dir  <- file.path("results", config_name, "permutation",
                         sprintf("scenario_%03d", scenario_row$scenario_id))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Log file setup ----------------------------------------------------------
log_dir  <- file.path("results", config_name, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, sprintf("scenario_%03d.log", scenario_row$scenario_id))

source("simulation/hpc/hpc_helpers.R")   # log_msg(), run_pooled(), run_*_variant()

log_msg("START task %d | scenario %d/%d | trial %d/%d",
        task_id, scenario_idx, n_scenarios, iter, nsim)

file.copy(input_file, file.path(dirname(output_dir), "input_file.R"), overwrite = TRUE)

# ---- Scenario metadata ---------------------------------------------------------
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

# ---- Permutation helper (same as basket script) --------------------------------

# ---- Seeding --------------------------------------------------------------------
# Basket uses seed + 100000 + offset. A large RCT base avoids any seed overlap
# with the basket tasks (+200000 would collide once you have >10 scenarios).
sim_seed_offset <- 10000L * scenario_row$scenario_id + iter

# ---- Run one RCT trial ------------------------------------------------------------
result <- withCallingHandlers(
  tryCatch({
    log_msg("Generating RCT data")
    set.seed(seed + 500000000L + sim_seed_offset)
    rct_trial <- simulate_single_trial(
      trial         = iter,
      h0            = inputs$h0,
      beta_Treat    = inputs$beta_Treat,
      N             = inputs$N,
      recruitment   = "linear",
      probabilities = inputs$prevalence,
      treatments    = c("T1", "T2", "T3"),
      beta_B        = inputs$prognostics,
      delta         = inputs$delta,
      RR            = 5 / inputs$monthfrac
    )

    log_msg("Analysing RCT - permutation DB")

    rct_db_perm_lambda2        <- run_perm_variant(rct_trial, inputs$lambda_2, FALSE, 1, "rct_db_perm_lambda2",        "rct")
    rct_db_perm2_lambda2       <- run_perm_variant(rct_trial, inputs$lambda_2, FALSE, 2, "rct_db_perm2_lambda2",       "rct")
    rct_db_perm_strat_lambda2  <- run_perm_variant(rct_trial, inputs$lambda_2, TRUE,  1, "rct_db_perm_strat_lambda2",  "rct")
    rct_db_perm2_strat_lambda2 <- run_perm_variant(rct_trial, inputs$lambda_2, TRUE,  2, "rct_db_perm2_strat_lambda2", "rct")

    rct_db_perm_lambda3        <- run_perm_variant(rct_trial, inputs$lambda_3, FALSE, 1, "rct_db_perm_lambda3",        "rct")
    rct_db_perm2_lambda3       <- run_perm_variant(rct_trial, inputs$lambda_3, FALSE, 2, "rct_db_perm2_lambda3",       "rct")
    rct_db_perm_strat_lambda3  <- run_perm_variant(rct_trial, inputs$lambda_3, TRUE,  1, "rct_db_perm_strat_lambda3",  "rct")
    rct_db_perm2_strat_lambda3 <- run_perm_variant(rct_trial, inputs$lambda_3, TRUE,  2, "rct_db_perm2_strat_lambda3", "rct")

    res <- dplyr::bind_rows(
      rct_db_perm_lambda2, rct_db_perm2_lambda2, rct_db_perm_strat_lambda2, rct_db_perm2_strat_lambda2,
      rct_db_perm_lambda3, rct_db_perm2_lambda3, rct_db_perm_strat_lambda3, rct_db_perm2_strat_lambda3
    )

    res <- res %>% mutate(across(where(is.list), ~ sapply(., toString)))

    list(results = res, rct_trial = rct_trial)
  }, error = function(e) {
    log_msg("ERROR: %s", conditionMessage(e), level = "ERROR")
    log_msg("Task FAILED — no .rds saved for task %d", task_id, level = "ERROR")
    NULL
  }),
  warning = function(w) {
    log_msg("WARNING: %s", conditionMessage(w), level = "WARN")
    invokeRestart("muffleWarning")
  }
)

# ---- Save ---------------------------------------------------------------------------
if (!is.null(result)) {
  out_file <- file.path(output_dir, sprintf("iter_%04d.rds", iter))
  saveRDS(result$results, out_file, compress = "xz")
  log_msg("SUCCESS — saved -> %s", out_file)
} else {
  log_msg("SKIPPED saving .rds due to earlier error")
}

log_msg("END task %d", task_id)
