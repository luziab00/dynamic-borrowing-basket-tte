## =============================================================================
## simulation/hpc/hpc_helpers.R
##
## Helpers shared by the HPC simulation scripts (run_simulation_hpc*.R).
## Sourced inside those scripts; the functions use objects the scripts define
## before calling them: inputs, meta, task_id, iter, log_file and, for
## run_perm_variant(), alpha_sign_secondary, n_permutation, multiplicity_flag.
##
##   log_msg()             Log a message (warnings and errors also to the log file).
##   run_pooled()          Pooled analysis of one trial.
##   run_simple_variant()  Individual or shared-control analysis of all baskets.
##   run_db_variant()      DB analysis of all baskets with simulated critical values.
##   run_perm_variant()    DB analysis of all baskets with a permutation test.
## =============================================================================

log_msg <- function(..., level = "INFO") {
  msg <- paste0(
    "[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "]",
    " [", level, "]",
    " [task ", task_id, " | trial ", iter, "]",
    " ", sprintf(...), "\n"
  )
  cat(msg)
  if (level != "INFO") cat(msg, file = log_file, append = TRUE)
}

run_pooled <- function(trial_obj, method_label, design_label) {
  res <- as_tibble(pooled_analysis(trial_obj, alpha_sign = inputs$alpha_sign)) %>%
    mutate(bias = test_coeff - true_coeff, mse = variance + bias^2)
  res$method <- method_label
  res$design <- design_label
  dplyr::bind_cols(res, meta)
}

run_simple_variant <- function(trial_obj, analysis_fun, method_label, design_label, ...) {
  per_test <- purrr::map(inputs$basket_tests, function(bt) {
    as_tibble(analysis_fun(trial_obj, basket_test = bt, alpha_sign = inputs$alpha_sign, ...)) %>%
      mutate(bias = test_coeff - true_coeff,
             mse  = variance + bias^2,
             null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
  })
  names(per_test) <- inputs$basket_tests
  colnames(per_test[["T2"]]) <- paste0(colnames(per_test[["T2"]]), "_T2")
  colnames(per_test[["T3"]]) <- paste0(colnames(per_test[["T3"]]), "_T3")
  res <- dplyr::bind_cols(per_test[["T1"]], per_test[["T2"]], per_test[["T3"]])
  res$method <- method_label
  res$design <- design_label
  dplyr::bind_cols(res, meta)
}

run_db_variant <- function(trial_obj, l, strata_flag, cvlist, method_label, design_label) {
  per_test <- purrr::map(inputs$basket_tests, function(bt) {
    as_tibble(db_analysis(trial_obj, g = inputs$gamma, l = l, basket_test = bt,
                           strata = strata_flag, stand_lambda = TRUE,
                           scaling = inputs$scaling_tau)) %>%
      mutate(bias = test_coeff - true_coeff,
             mse  = variance + bias^2,
             null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
  })
  names(per_test) <- inputs$basket_tests
  colnames(per_test[["T2"]]) <- paste0(colnames(per_test[["T2"]]), "_T2")
  colnames(per_test[["T3"]]) <- paste0(colnames(per_test[["T3"]]), "_T3")
  res <- dplyr::bind_cols(per_test[["T1"]], per_test[["T2"]], per_test[["T3"]])
  res$method <- method_label
  res$design <- design_label
  res <- dplyr::bind_cols(res, meta)

  cvlist %>%
    dplyr::filter(lambda_db == l, strata == strata_flag) %>%
    merge(res, .) %>%
    dplyr::mutate(
      test_result    = test_coeff    < cv_basket1,
      test_result_T2 = test_coeff_T2 < cv_basket2,
      test_result_T3 = test_coeff_T3 < cv_basket3
    ) %>%
    dplyr::select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)
}

run_perm_variant <- function(trial_obj, l, strata_flag, permutation_flag, method_label, design_label) {
  per_test <- purrr::map(inputs$basket_tests, function(bt) {
    as_tibble(permutation_db_analysis(
      trial_obj,
      g                 = inputs$gamma,
      l                 = l,
      alpha             = alpha_sign_secondary,
      basket_test       = bt,
      num_permutations  = n_permutation,
      strata            = strata_flag,
      multiplicity      = multiplicity_flag,
      permutation       = permutation_flag,
      stand_lambda      = TRUE
    )) %>%
      mutate(bias = test_coeff - true_coeff,
             mse  = variance + bias^2,
             null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
  })
  names(per_test) <- inputs$basket_tests
  colnames(per_test[["T2"]]) <- paste0(colnames(per_test[["T2"]]), "_T2")
  colnames(per_test[["T3"]]) <- paste0(colnames(per_test[["T3"]]), "_T3")
  res <- dplyr::bind_cols(per_test[["T1"]], per_test[["T2"]], per_test[["T3"]])
  res$method <- method_label
  res$design <- design_label
  # No cvlist merge here: permutation_db_analysis() already returns its own
  # p-value (and test_result, if applicable) from the permutation null
  # distribution, unlike run_db_variant()'s CV-lookup-table approach.
  dplyr::bind_cols(res, meta)
}
