## =============================================================================
## simulation/run_simulation.R
##
## Simulation study with varying prevalence (local version, before the HPC runs).
## Simulates basket trials and RCTs for each prevalence setting of the config
## and applies all analysis methods (pooled, shared control, individual,
## dynamic borrowing with critical values or permutation tests, interim analysis).
##
## Usage:  Rscript simulation/run_simulation.R config/input_simulation_analysis_1a.R
## Output: results/simulation_analysis_<scenario>/
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("analysis/pooled_analysis.R")
source("analysis/separate_analysis.R")
source("analysis/interim_analysis.R")
source("analysis/dynamic_borrowing_addon.R")

source("utils/helper_functions.R")
source("utils/__init__.R")

# Source input parameters from the specified file
input_file <- parse_args()
source(input_file)

# Define output directory
output_dir <- paste0("results/", str_remove(str_remove(input_file, "config/input_"), "\\.R"))
suffix <- str_remove(str_remove(input_file, "config/input_simulation_analysis"), ".R")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, "input_file.R"), overwrite = TRUE)  # keep a copy of the settings with the results

cat("Results are saved in:", output_dir, "\n")

# Measure system time and initial memory usage
cat("Initial memory usage and CPU load:\n")
system("ps aux | grep R")
print(gc())

options(warn = -1)

numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)
set.seed(1234)

n_permutation<-250

prev_list <- apply(prevalences, 1, as.list)
trials <- seq(1, NSim)

comb <- expand.grid(num_vec = trials, prevalence = prev_list)

comb_sep <- comb %>% unnest_wider(prevalence, names_sep = "_")

#-------------------------------------------------------------------------------
# Calculate critical values for dynamic borrowing - average prevalence

if (multiplicity==FALSE & alpha_sign==0.05) {
  cvlist_bts <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5.rds")
  colnames(cvlist_bts)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

  cvlist_rct <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5.rds")
  colnames(cvlist_rct)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

  alpha_pooled<-alpha_sign
} else if (multiplicity==TRUE & alpha_sign==0.05) {
  cvlist_bts <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5_multiplicity.rds")
  colnames(cvlist_bts)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

  cvlist_rct <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5_multiplicity.rds")
  colnames(cvlist_rct)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

  alpha_pooled<-alpha_sign
  alpha_sign<-alpha_sign/3
} else {
  # Calculate critical values for dynamic borrowing - average prevalence

  test <- dynamic_borrowing.cv(
    N = N,
    Sim = Sim_cv,
    alpha_sign = alpha_sign,
    lambda_cv = lambda,
    gamma = gamma,
    plot = TRUE,
    save_data = TRUE,
    probabilities = c(1 / 3, 1 / 3, 1 / 3),
    stop_min_full = TRUE,
    threshold = threshold,
    stand_lambda=TRUE
  )
  cv_t1 <- test$cv_list$cv_basket1
  cv_t2 <- test$cv_list$cv_basket2
  cv_t3 <- test$cv_list$cv_basket3
  rm(test)
}

cat("HR PDC: ", exp(beta_Treat), "\n")
cat("HR T1: ", exp(d[1]), "\n")

basket_tests <- c("T1", "T2", "T3")

# Simulation
#-------------------------------------------------------------------------------

cat("Simulation Basket Trial \n")
### Basket Trial -------------------------------------------------------------
### generate trial data
### max sample size with threshold

cat("Generating Basket Trial data \n")
tic()

bts_max <- future_pmap(list(trial = comb$num_vec, prev = comb$prevalence), function(trial, prev) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = N,
    threshold = threshold,
    stopfull = TRUE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta_B = beta_subgroups,
    delta = d,
    beta_Treat = beta_Treat,
    RR = 5 / monthfrac,
    recruitment = "max"
  )
}, .options = furrr_options(seed = TRUE))
toc()

### Analyse trials -----------------------------------------------------------
cat("Analyzing data - Basket \n")
tic()

## primary hypotheses
###############################################################################
### pooled
cat("Basket setting - pooled analysis \n")
bts_pooled.results <- future_map(bts_max, pooled_analysis, alpha_sign=alpha_pooled, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())

bts_pooled.results["bias"] <- bts_pooled.results["test_coeff"] - bts_pooled.results["true_coeff"]
bts_pooled.results["mse"] <- bts_pooled.results["variance"] + bts_pooled.results["bias"] **  2
bts_pooled.results["method"] <- "bts_pooled"
bts_pooled.results["design"] <- "bts"
bts_pooled.results <- cbind(bts_pooled.results, comb_sep)

### pooled
cat("Basket setting - pooled analysis strat \n")
bts_pooled_strat.results <- future_map(bts_max, pooled_analysis_stratified, alpha_sign=alpha_pooled, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())

bts_pooled_strat.results["bias"] <- bts_pooled_strat.results["test_coeff"] - bts_pooled_strat.results["true_coeff"]
bts_pooled_strat.results["mse"] <- bts_pooled_strat.results["variance"] + bts_pooled_strat.results["bias"] **  2
bts_pooled_strat.results["method"] <- "bts_pooled_strat"
bts_pooled_strat.results["design"] <- "bts"
bts_pooled_strat.results <- cbind(bts_pooled_strat.results, comb_sep)

## secondary hypotheses
###############################################################################

cat("Basket setting - dynamic borrowing lambda 2 (with cv) \n")
bts_db_combined_2.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_2.results[[2]]) <- paste0(colnames(bts_db_combined_2.results[[2]]), "_T2")
colnames(bts_db_combined_2.results[[3]]) <- paste0(colnames(bts_db_combined_2.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_2.results <- bind_cols(bts_db_combined_2.results)

bts_db_2.results["method"] <- "bts_db_2"
bts_db_2.results["design"] <- "bts"
bts_db_2.results <- cbind(bts_db_2.results, comb_sep)

## calculate test coefficient using cv
bts_db_2.results <- cvlist_bts%>%filter(lambda_db==lambda_2 &
                                        strata==FALSE)%>%
  merge(bts_db_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

## dynamic borrowing
cat("Basket setting - dynamic borrowing same BL hazard \n")
tic()
bts_db_combined.results <- map(
  basket_tests,
  ~ {
    cat("\nProcessing Treatment:", .x, "\n")  # Print message before each iteration

    future_map(
      bts_max,
      permutation_db_analysis,
      g = gamma,
      l = lambda,
      alpha = alpha_sign,
      basket_test = .x,  # Use each element of basket_tests
      num_permutations = NPerm,
      strata=FALSE,
      multiplicity=multiplicity,
      stand_lambda=TRUE,
      .options = furrr_options(seed = TRUE)
    ) %>% bind_rows()
  }
)
toc()

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined.results[[1]]) <- paste0(colnames(bts_db_combined.results[[1]]), "_T1")
colnames(bts_db_combined.results[[2]]) <- paste0(colnames(bts_db_combined.results[[2]]), "_T2")
colnames(bts_db_combined.results[[3]]) <- paste0(colnames(bts_db_combined.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_perm.results <- bind_cols(bts_db_combined.results)

bts_db_perm.results["method"] <- "bts_db_perm"
bts_db_perm.results["design"] <- "bts"
bts_db_perm.results <- cbind(bts_db_perm.results, comb_sep)

cat("Basket setting - dynamic borrowing lambda 3 (with permuation test) \n")

bts_db_combined_3.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_3,
    basket_test = .x,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_3.results[[2]]) <- paste0(colnames(bts_db_combined_3.results[[2]]), "_T2")
colnames(bts_db_combined_3.results[[3]]) <- paste0(colnames(bts_db_combined_3.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_3.results <- bind_cols(bts_db_combined_3.results)

bts_db_3.results["method"] <- "bts_db_3"
bts_db_3.results["design"] <- "bts"
bts_db_3.results <- cbind(bts_db_3.results, comb_sep)

## calculate test coefficient using cv
bts_db_3.results <- cvlist_bts%>%filter(lambda_db==lambda_3 &
                                          strata==FALSE)%>%
  merge(bts_db_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

cat("Basket setting - dynamic borrowing stratified basesline hazard lamdba 2 \n")

bts_db_combined_strata_2.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    strata=TRUE,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_strata_2.results[[2]]) <- paste0(colnames(bts_db_combined_strata_2.results[[2]]), "_T2")
colnames(bts_db_combined_strata_2.results[[3]]) <- paste0(colnames(bts_db_combined_strata_2.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_strata_2.results <- bind_cols(bts_db_combined_strata_2.results)

bts_db_strata_2.results["method"] <- "bts_db_strata_2"
bts_db_strata_2.results["design"] <- "bts"
bts_db_strata_2.results <- cbind(bts_db_strata_2.results, comb_sep)

## calculate test coefficient using cv
bts_db_strata_2.results <- cvlist_bts%>%filter(lambda_db==lambda_2 &
                                          strata==TRUE)%>%
  merge(bts_db_strata_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

cat("Basket setting - dynamic borrowing stratified basesline hazard lamdba 3 \n")

bts_db_combined_strata_3.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_3,
    basket_test = .x,
    strata=TRUE,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_strata_3.results[[2]]) <- paste0(colnames(bts_db_combined_strata_3.results[[2]]), "_T2")
colnames(bts_db_combined_strata_3.results[[3]]) <- paste0(colnames(bts_db_combined_strata_3.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_strata_3.results <- bind_cols(bts_db_combined_strata_3.results)

bts_db_strata_3.results["method"] <- "bts_db_strata_3"
bts_db_strata_3.results["design"] <- "bts"
bts_db_strata_3.results <- cbind(bts_db_strata_3.results, comb_sep)

## calculate test coefficient using cv
bts_db_strata_3.results <- cvlist_bts%>%filter(lambda_db==lambda_3 &
                                                 strata==TRUE)%>%
  merge(bts_db_strata_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

## T1 vs all control
cat("Basket setting - filtered T1 but shared control \n")

bts_filt_combined_results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    filt_all_cont_analysis,
    alpha_sign=alpha_sign,
    basket_test = .x,  # Vary the basket_test parameter
    multiplicity = multiplicity,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble) %>%
    mutate(bias = test_coeff - true_coeff,
           mse = variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# Rename columns for each result set based on the basket_test suffix
colnames(bts_filt_combined_results[[2]]) <- paste0(colnames(bts_filt_combined_results[[2]]), "_T2")
colnames(bts_filt_combined_results[[3]]) <- paste0(colnames(bts_filt_combined_results[[3]]), "_T3")

# Combine the results side-by-side
bts_filt.results <- bind_cols(bts_filt_combined_results)

# Add "method" and "design" columns to the final data frame
bts_filt.results["method"] <- "bts_filt"
bts_filt.results["design"] <- "bts"
bts_filt.results <- cbind(bts_filt.results, comb_sep)

### strat analysis for T1
cat("Basket setting - stratified analysis \n")

bts_strat_combined_results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    strat_analysis,
    basket_test = .x,
    alpha_sign=alpha_sign,
    multiplicity = multiplicity,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble) %>%
    mutate(bias = test_coeff - true_coeff,
           mse = variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# Rename columns for each result set based on the basket_test suffix
colnames(bts_strat_combined_results[[2]]) <- paste0(colnames(bts_strat_combined_results[[2]]), "_T2")
colnames(bts_strat_combined_results[[3]]) <- paste0(colnames(bts_strat_combined_results[[3]]), "_T3")

# Combine the results side-by-side
bts_strat.results <- bind_cols(bts_strat_combined_results)

# Add "method" and "design" columns to the final data frame
bts_strat.results["method"] <- "bts_strat"
bts_strat.results["design"] <- "bts"
bts_strat.results <- cbind(bts_strat.results, comb_sep)

cat("Basket setting - interim analysis \n")

# #### interim analysis
bts_interim.results <- future_map(bts_max, interim_analysis_overall, .options = furrr_options(seed = TRUE)) %>%
  map_df( ~ .x %>% as_tibble())

bts_interim.results <- cbind(bts_interim.results, comb_sep)

toc()

saveRDS(bts_max, file = paste(output_dir, "bts_max_data.rds", sep = "/"))
rm(bts_max)
gc()

cat("Simulation RCT \n")

### RCT setting --------------------------------------------------------------
### generate trial data

cat("Generating data - RCT \n")
tic()
rcts <- future_pmap(list(trial = comb$num_vec, prev = comb$prevalence), function(trial, prev) {
  simulate_single_trial(
    trial = trial,
    h0 = h0,
    beta_Treat = beta_Treat,
    N = N,
    recruitment = "linear",
    interim = FALSE,
    alpha = 0.05,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta_B = beta_subgroups,
    delta = d,
    RR = 5 / monthfrac
  )
}, .options = furrr_options(seed = TRUE))
toc()

### Analyse trials -----------------------------------------------------------
cat("Analyzing data - RCT \n")
tic()

## primary hypotheses
###############################################################################
### pooled
cat("RCT setting - pooled analysis \n")

rct.results <- future_map(rcts, pooled_analysis, alpha_sign=alpha_pooled, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())

rct.results["bias"] <- rct.results["test_coeff"] - rct.results["true_coeff"]
rct.results["mse"] <- rct.results["variance"] + rct.results["bias"] ** 2
rct.results["method"] <- "rct"
rct.results["design"] <- "rct"
rct.results <- cbind(rct.results, comb_sep)

### pooled stratified

cat("RCT setting - pooled analysis \n")

rct_pooled_strat.results <- future_map(rcts, pooled_analysis_stratified, alpha_sign=alpha_pooled, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())

rct_pooled_strat.results["bias"] <- rct_pooled_strat.results["test_coeff"] - rct_pooled_strat.results["true_coeff"]
rct_pooled_strat.results["mse"] <- rct_pooled_strat.results["variance"] + rct_pooled_strat.results["bias"] ** 2
rct_pooled_strat.results["method"] <- "rct_pooled_strat"
rct_pooled_strat.results["design"] <- "rct"
rct_pooled_strat.results <- cbind(rct_pooled_strat.results, comb_sep)

## secondary hypotheses

#T1 vs control
cat("RCT setting - filtered T1 but shared control \n")

rct_filt_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    filt_all_cont_analysis,
    alpha_sign=alpha_sign,
    basket_test = .x,  # Vary the basket_test parameter
    multiplicity = multiplicity,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble) %>%
    mutate(bias = test_coeff - true_coeff,
           mse = variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# Rename columns for each result set based on the basket_test suffix
colnames(rct_filt_combined_results[[2]]) <- paste0(colnames(rct_filt_combined_results[[2]]), "_T2")
colnames(rct_filt_combined_results[[3]]) <- paste0(colnames(rct_filt_combined_results[[3]]), "_T3")

# Combine the results side-by-side
rct_filt.results <- bind_cols(rct_filt_combined_results)

# Add "method" and "design" columns to the final data frame
rct_filt.results["method"] <- "rct_filt"
rct_filt.results["design"] <- "rct"
rct_filt.results <- cbind(rct_filt.results, comb_sep)

# T1 vs T1 control
cat("RCT setting -  stratified analysis  \n")

rct_strat_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    strat_analysis,
    alpha_sign=alpha_sign,
    basket_test = .x,
    multiplicity = multiplicity,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble) %>%
    mutate(bias = test_coeff - true_coeff,
           mse = variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# Rename columns for each result set based on the basket_test suffix
colnames(rct_strat_combined_results[[2]]) <- paste0(colnames(rct_strat_combined_results[[2]]), "_T2")
colnames(rct_strat_combined_results[[3]]) <- paste0(colnames(rct_strat_combined_results[[3]]), "_T3")

# Combine the results side-by-side
rct_strat.results <- bind_cols(rct_strat_combined_results)

# Add "method" and "design" columns to the final data frame
rct_strat.results["method"] <- "rct_strat"
rct_strat.results["design"] <- "rct"
rct_strat.results <- cbind(rct_strat.results, comb_sep)

cat("RCT setting - dynamic borrowing lambda 2 (without permuation test) \n")

rct_db_2_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_2_combined_results[[2]]) <- paste0(colnames(rct_db_2_combined_results[[2]]), "_T2")
colnames(rct_db_2_combined_results[[3]]) <- paste0(colnames(rct_db_2_combined_results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_2.results <- bind_cols(rct_db_2_combined_results)

rct_db_2.results["method"] <- "rct_db_2"
rct_db_2.results["design"] <- "rct"
rct_db_2.results <- cbind(rct_db_2.results, comb_sep)

## calculate test coefficient using cv
rct_db_2.results <- cvlist_rct%>%filter(lambda_db==lambda_2 &
                                                 strata==FALSE)%>%
  merge(rct_db_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

cat("RCT setting - dynamic borrowing lambda 3 (with permuation test) \n")

rct_db_3_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_3,
    basket_test = .x,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE))
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_3_combined_results[[2]]) <- paste0(colnames(rct_db_3_combined_results[[2]]), "_T2")
colnames(rct_db_3_combined_results[[3]]) <- paste0(colnames(rct_db_3_combined_results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_3.results <- bind_cols(rct_db_3_combined_results)

rct_db_3.results["method"] <- "rct_db_3"
rct_db_3.results["design"] <- "rct"
rct_db_3.results <- cbind(rct_db_3.results, comb_sep)

## calculate test coefficient using cv
rct_db_3.results <- cvlist_rct%>%filter(lambda_db==lambda_3 &
                                          strata==FALSE)%>%
  merge(rct_db_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

cat("RCT setting - dynamic borrowing stratified basesline hazard lambda 2 \n")

rct_db_combined_strata_2_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    strata=TRUE,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_combined_strata_2_results[[2]]) <- paste0(colnames(rct_db_combined_strata_2_results[[2]]), "_T2")
colnames(rct_db_combined_strata_2_results[[3]]) <- paste0(colnames(rct_db_combined_strata_2_results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_strata_2.results <- bind_cols(rct_db_combined_strata_2_results)

rct_db_strata_2.results["method"] <- "rct_db_strata_2"
rct_db_strata_2.results["design"] <- "rct"
rct_db_strata_2.results <- cbind(rct_db_strata_2.results, comb_sep)

## calculate test coefficient using cv
rct_db_strata_2.results <- cvlist_rct%>%filter(lambda_db==lambda_2 &
                                          strata==TRUE)%>%
  merge(rct_db_strata_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

cat("RCT setting - dynamic borrowing stratified basesline hazard lambda 3 \n")

rct_db_combined_strata_3_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_3,
    basket_test = .x,
    strata=TRUE,
    multiplicity = multiplicity,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE)
  ) %>%
    map_df(as_tibble)%>%
    mutate(bias=test_coeff-true_coeff,
           mse=variance + bias ** 2,
           null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_combined_strata_3_results[[2]]) <- paste0(colnames(rct_db_combined_strata_3_results[[2]]), "_T2")
colnames(rct_db_combined_strata_3_results[[3]]) <- paste0(colnames(rct_db_combined_strata_3_results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_strata_3.results <- bind_cols(rct_db_combined_strata_3_results)

rct_db_strata_3.results["method"] <- "rct_db_strata_3"
rct_db_strata_3.results["design"] <- "rct"
rct_db_strata_3.results <- cbind(rct_db_strata_3.results, comb_sep)

## calculate test coefficient using cv
rct_db_strata_3.results <- cvlist_rct%>%filter(lambda_db==lambda_3 &
                                          strata==TRUE)%>%
  merge(rct_db_strata_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

#### interim analysis
rcts_interim.results <- future_map(rcts, interim_analysis_overall, .options = furrr_options(seed = TRUE)) %>%
  map_df( ~ .x %>% as_tibble())

rcts_interim.results <- cbind(rcts_interim.results, comb_sep)

toc()

saveRDS(rcts, file = paste(output_dir, "rcts_data.rds", sep = "/"))
rm(rcts)
gc()

# Save Results ---------------------------------------------------------------

results_all <- bind_rows(
  rct.results,
  rct_pooled_strat.results,
  rct_filt.results,
  rct_strat.results,
  rct_db_2.results,
  bts_pooled.results,
  bts_pooled_strat.results,
  bts_db_2.results,
  bts_filt.results,
  bts_strat.results,
  rct_db_3.results,
  bts_db_3.results,
  rct_db_strata_2.results,
  bts_db_strata_2.results,
  rct_db_strata_3.results,
  bts_db_strata_3.results
)%>%
  unnest_wider(test_coeff_borrowing, names_sep = "_")%>%
  unnest_wider(test_coeff_borrowing_T2, names_sep = "_") %>%
  unnest_wider(test_coeff_borrowing_T3, names_sep = "_")

# Save results
results_all %>% group_by(p1, method) %>% summarize(NA_weights_T1 = sum(is.na(test_result)), NA_weights_T2 = sum(is.na(test_result_T2)), NA_weights_T3 = sum(is.na(test_result_T3)), count=n()) %>%
  write.csv(paste(output_dir, "simulation_na.csv", sep = "/"))

write.csv(results_all,
          paste(output_dir, "simulation_results.csv", sep = "/"))
