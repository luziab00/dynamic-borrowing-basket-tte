## =============================================================================
## simulation/run_simulation_hr_new_v2.R
##
## Simulation study with varying treatment effect (local version, before the
## HPC runs). For each effect size, prevalence and prognostic setting of the
## config, simulates basket trials and RCTs and applies all analysis methods.
## simulation/hpc/run_simulation_hpc.R is the HPC version of this script.
##
## Usage:  Rscript simulation/run_simulation_hr_new_v2.R config/input_simulation_analysis_1a_hr.R
## Output: results/simulation_analysis_<scenario>_hr/
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("analysis/pooled_analysis.R")
source("analysis/separate_analysis.R")
source("analysis/interim_analysis.R")

source("utils/helper_functions.R")
source("utils/__init__.R")

# Source input parameters from the specified file
input_file <- parse_args()

cat(input_file)

source(input_file)

# Define output directory
output_dir <- paste0("results/", str_remove(str_remove(input_file, "config/input_"), "\\.R"))
suffix <- str_remove(str_remove(input_file, "config/input_simulation_analysis"), ".R")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, "input_file.R"), overwrite = TRUE)  # keep a copy of the settings with the results

cat("Results are saved in:", output_dir, "\n")

options(warn = -1)

numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)
set.seed(1234)

delta_list <- apply(d, 1, as.list)

trials <- seq(1, NSim)

prevalences<-list(equal, skewed, skewed_rev)
comb <- expand.grid(trial = trials, delta = delta_list, prevalence=prevalences, prognostics=prognostics)

comb_sep <- comb %>% rowwise()%>%
  mutate(prognostics_effect=ifelse(identical(prognostics, no_prog), "No Prognostic Effect", ifelse(identical(prognostics, t1_worst_progn), "Progn. T1 worst", "Progn. T1 best")))%>%
  unnest_wider(delta, names_sep = "_") %>% unnest_wider(prevalence, names_sep = "_")%>%unnest_wider(prognostics, names_sep = "_")%>%
            mutate(prev=ifelse(prevalence_p1==1/3, "Equal Prevalence",
                               ifelse(prevalence_p1==0.1, "Skewed Prevalence", "Reverse Skewed Prevalence")))%>%
  rowwise()%>%
  mutate(hr=exp(delta_1), hr2=exp(delta_2), hr3=exp(delta_3))

#-------------------------------------------------------------------------------
# Calculate critical values for dynamic borrowing - average prevalence

cvlist_bts <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5.rds")
colnames(cvlist_bts)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

cvlist_rct <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5.rds")
colnames(cvlist_rct)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

scaling_tau<-ifelse(!exists("scaling_tau"), 1, scaling_tau)

if (scaling_tau==0.2){
  cvlist_bts <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5_scale.rds")
  colnames(cvlist_bts)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")

  cvlist_rct <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5_scale.rds")
  colnames(cvlist_rct)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")
}

alpha_pooled<-alpha_sign

cat("HR PDC: ", exp(beta_Treat), "\n")
cat("HR T1: ", exp(d[1]), "\n")

basket_tests <- c("T1", "T2", "T3")
#-------------------------------------------------------------------------------
# Simulation

cat("Simulation Basket Trial \n")
## Basket Trial -------------------------------------------------------------
### generate trial data
### max sample size with threshold

cat("Generating Basket Trial data \n")
tic()

bts_max <- future_pmap(list(trial = comb$trial, d = comb$delta, prev=comb$prevalence, progn=comb$prognostics), function(trial, d, prev, progn) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = 240,
    threshold = 50,
    stopfull = TRUE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = progn,
    delta = unlist(d),
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "max"
  )
}, .options = furrr_options(seed = TRUE))
toc()

# Combine each row of df1 with the corresponding dataframe in l_df
bts_max <- map2(bts_max, split(comb["delta"], 1:nrow(comb)), function(df, row) {
  bind_cols(df, row)  # Combine by columns
})

### Analyse trials -----------------------------------------------------------
cat("Analyzing data - Basket \n")
tic()

### pooled
cat("Basket setting - pooled analysis \n")
tic()
bts_pooled.results <- future_map(bts_max, pooled_analysis, alpha_sign=alpha_sign, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())
toc()

bts_pooled.results["bias"] <- bts_pooled.results["test_coeff"] - bts_pooled.results["true_coeff"]
bts_pooled.results["mse"] <- bts_pooled.results["variance"] + bts_pooled.results["bias"] **  2
bts_pooled.results["method"] <- "bts_pooled"
bts_pooled.results["design"] <- "bts"
bts_pooled.results <- cbind(bts_pooled.results, comb_sep)

save_results(bts_pooled.results, "simulation_results_pooled.csv")

cat("Basket setting - dynamic borrowing lambda 2 \n")

bts_db_combined_2.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_2.results[[2]]) <- paste0(colnames(bts_db_combined_2.results[[2]]), "_T2")
colnames(bts_db_combined_2.results[[3]]) <- paste0(colnames(bts_db_combined_2.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_2.results <- bind_cols(bts_db_combined_2.results)

bts_db_2.results["method"] <- "bts_db_stand_2"
bts_db_2.results["design"] <- "bts"
bts_db_2.results <- cbind(bts_db_2.results, comb_sep[,-1])

## calculate test coefficient using cv
bts_db_2.results <- cvlist_bts%>%filter(lambda_db==lambda_2 &
                                          strata==FALSE)%>%
  merge(bts_db_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(bts_db_2.results, "simulation_results_db.csv")

cat("Basket setting - dynamic borrowing lambda 3 \n")

tic()
bts_db_combined_3.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_3,
    # use each element of cv_values
    basket_test = .x,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_combined_3.results[[2]]) <- paste0(colnames(bts_db_combined_3.results[[2]]), "_T2")
colnames(bts_db_combined_3.results[[3]]) <- paste0(colnames(bts_db_combined_3.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_3.results <- bind_cols(bts_db_combined_3.results)

bts_db_3.results["method"] <- "bts_db_stand_3"
bts_db_3.results["design"] <- "bts"
bts_db_3.results <- cbind(bts_db_3.results, comb_sep[,-1])
toc()

## calculate test coefficient using cv
bts_db_3.results <- cvlist_bts%>%filter(lambda_db==lambda_3 &
                                          strata==FALSE)%>%
  merge(bts_db_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(bts_db_3.results, "simulation_results_db.csv")

cat("Basket setting - strata dynamic borrowing lambda 2 \n")

bts_db_strata_combined_2.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    strata = TRUE,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_strata_combined_2.results[[2]]) <- paste0(colnames(bts_db_strata_combined_2.results[[2]]), "_T2")
colnames(bts_db_strata_combined_2.results[[3]]) <- paste0(colnames(bts_db_strata_combined_2.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_strata_2.results <- bind_cols(bts_db_strata_combined_2.results)

bts_db_strata_2.results["method"] <- "bts_db_strata_stand_2"
bts_db_strata_2.results["design"] <- "bts"
bts_db_strata_2.results <- cbind(bts_db_strata_2.results, comb_sep[,-1])

## calculate test coefficient using cv
bts_db_strata_2.results <- cvlist_bts%>%filter(lambda_db==lambda_2 &
                                                 strata==TRUE)%>%
  merge(bts_db_strata_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(bts_db_strata_2.results, "simulation_results_db.csv")

cat("Basket setting - strat dynamic borrowing lambda 3 \n")

bts_db_strata_combined_3.results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    db_analysis,
    g = gamma,
    l = lambda_3,
    strata = TRUE,
    basket_test = .x,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(bts_db_strata_combined_3.results[[2]]) <- paste0(colnames(bts_db_strata_combined_3.results[[2]]), "_T2")
colnames(bts_db_strata_combined_3.results[[3]]) <- paste0(colnames(bts_db_strata_combined_3.results[[3]]), "_T3")

# Combine the results side-by-side
bts_db_strata_3.results <- bind_cols(bts_db_strata_combined_3.results)

bts_db_strata_3.results["method"] <- "bts_db_strata_stand_3"
bts_db_strata_3.results["design"] <- "bts"
bts_db_strata_3.results <- cbind(bts_db_strata_3.results, comb_sep[,-1])

## calculate test coefficient using cv
bts_db_strata_3.results <- cvlist_bts%>%filter(lambda_db==lambda_3 &
                                                 strata==TRUE)%>%
  merge(bts_db_strata_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(bts_db_strata_3.results, "simulation_results_db.csv")

## T1 vs all control
cat("Basket setting - filtered T1 but shared control \n")

bts_filt_combined_results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    filt_all_cont_analysis,
    basket_test = .x,  # Vary the basket_test parameter
    alpha_sign=alpha_sign,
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

save_results(bts_filt.results, "simulation_results_other.csv")

### strat analysis for T1
cat("Basket setting - stratified analysis \n")

bts_strat_combined_results <- map(
  basket_tests,
  ~ future_map(
    bts_max,
    strat_analysis,
    basket_test = .x,
    alpha_sign=alpha_sign,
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

save_results(bts_strat.results, "simulation_results_other.csv")

toc()

saveRDS(bts_max, file = paste(output_dir, "bts_max_data.rds", sep = "/"))
rm(bts_max)
gc()

cat("Simulation RCT \n")
### RCT setting --------------------------------------------------------------
### generate trial data

cat("Generating RCT data \n")
tic()
rcts <- future_pmap(list(trial = comb$trial, d = comb$delta, prev=comb$prevalence, progn=comb$prognostics), function(trial, d, prev, progn) {
  simulate_single_trial(
    trial = trial,
    h0 = h0,
    beta_Treat = 0,
    N = N,
    recruitment = "linear",
    interim = FALSE,
    alpha = 0.05,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = progn,
    delta = unlist(d),
    RR = 5 / monthfrac
  )
}, .options = furrr_options(seed = TRUE))
toc()

### Analyse trials -----------------------------------------------------------
cat("Analyzing data - RCT \n")
tic()

### RCT setting --------------------------------------------------------------
### pooled
cat("RCT setting - pooled analysis \n")

rct.results <- future_map(rcts, pooled_analysis, alpha_sign=alpha_sign, .options = furrr_options(seed = TRUE)) %>%
  map_df(~ .x %>% as_tibble())

rct.results["bias"] <- rct.results["test_coeff"] - rct.results["true_coeff"]
rct.results["mse"] <- rct.results["variance"] + rct.results["bias"] ** 2
rct.results["method"] <- "rct"
rct.results["design"] <- "rct"
rct.results <- cbind(rct.results, comb_sep)

save_results(rct.results, "simulation_results_pooled.csv")

## secondary hypotheses
# T1 vs all control
cat("RCT setting - filtered T1 but shared control \n")

rct_filt_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    filt_all_cont_analysis,
    basket_test = .x,  # Vary the basket_test parameter
    alpha_sign=alpha_sign,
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

save_results(rct_filt.results, "simulation_results_other.csv")

# T1 vs T1 control
cat("RCT setting -  stratified analysis  \n")

rct_strat_combined_results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    strat_analysis,
    basket_test = .x,
    alpha_sign=alpha_sign,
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

save_results(rct_strat.results, "simulation_results_other.csv")

### dynamic borrowing for T1

cat("RCT setting - dynamic borrowing lambda 2 \n")

rct_db_combined_2.results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_combined_2.results[[2]]) <- paste0(colnames(rct_db_combined_2.results[[2]]), "_T2")
colnames(rct_db_combined_2.results[[3]]) <- paste0(colnames(rct_db_combined_2.results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_2.results <- bind_cols(rct_db_combined_2.results)

rct_db_2.results["method"] <- "rct_db_stand_2"
rct_db_2.results["design"] <- "rct"
rct_db_2.results <- cbind(rct_db_2.results, comb_sep[,-1])

## calculate test coefficient using cv
rct_db_2.results <- cvlist_rct%>%filter(lambda_db==lambda_2 &
                                          strata==FALSE)%>%
  merge(rct_db_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(rct_db_2.results, "simulation_results_db.csv")

cat("RCT setting - dynamic borrowing lambda 3 \n")

tic()
rct_db_combined_3.results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_3,
    # use each element of cv_values
    basket_test = .x,
    # use each element of basket_tests
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_combined_3.results[[2]]) <- paste0(colnames(rct_db_combined_3.results[[2]]), "_T2")
colnames(rct_db_combined_3.results[[3]]) <- paste0(colnames(rct_db_combined_3.results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_3.results <- bind_cols(rct_db_combined_3.results)

rct_db_3.results["method"] <- "rct_db_stand_3"
rct_db_3.results["design"] <- "rct"
rct_db_3.results <- cbind(rct_db_3.results, comb_sep[,-1])
toc()

## calculate test coefficient using cv
rct_db_3.results <- cvlist_rct%>%filter(lambda_db==lambda_3 &
                                          strata==FALSE)%>%
  merge(rct_db_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(rct_db_3.results, "simulation_results_db.csv")

cat("RCT setting - strata dynamic borrowing lambda 2 \n")

rct_db_strata_combined_2.results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_2,
    basket_test = .x,
    strata = TRUE,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_strata_combined_2.results[[2]]) <- paste0(colnames(rct_db_strata_combined_2.results[[2]]), "_T2")
colnames(rct_db_strata_combined_2.results[[3]]) <- paste0(colnames(rct_db_strata_combined_2.results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_strata_2.results <- bind_cols(rct_db_strata_combined_2.results)

rct_db_strata_2.results["method"] <- "rct_db_strata_stand_2"
rct_db_strata_2.results["design"] <- "rct"
rct_db_strata_2.results <- cbind(rct_db_strata_2.results, comb_sep[,-1])

## calculate test coefficient using cv
rct_db_strata_2.results <- cvlist_rct%>%filter(lambda_db==lambda_2 &
                                                 strata==TRUE)%>%
  merge(rct_db_strata_2.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(rct_db_strata_2.results, "simulation_results_db.csv")

cat("RCT setting - strat dynamic borrowing lambda 3 \n")

rct_db_strata_combined_3.results <- map(
  basket_tests,
  ~ future_map(
    rcts,
    db_analysis,
    g = gamma,
    l = lambda_3,
    strata = TRUE,
    basket_test = .x,
    stand_lambda = TRUE,
    .options = furrr_options(seed = TRUE),
    scaling = scaling_tau
  ) %>%
    map_df(as_tibble) %>%
    mutate(
      bias = test_coeff - true_coeff,
      mse = variance + bias ** 2,
      null_hypothesis_rej = ifelse(true_coeff >= 0, FALSE, TRUE)
    )
)

# change column names for basket T2 and T3 (add suffix _T2 and _T3)
colnames(rct_db_strata_combined_3.results[[2]]) <- paste0(colnames(rct_db_strata_combined_3.results[[2]]), "_T2")
colnames(rct_db_strata_combined_3.results[[3]]) <- paste0(colnames(rct_db_strata_combined_3.results[[3]]), "_T3")

# Combine the results side-by-side
rct_db_strata_3.results <- bind_cols(rct_db_strata_combined_3.results)

rct_db_strata_3.results["method"] <- "rct_db_strata_stand_3"
rct_db_strata_3.results["design"] <- "rct"
rct_db_strata_3.results <- cbind(rct_db_strata_3.results, comb_sep[,-1])

## calculate test coefficient using cv
rct_db_strata_3.results <- cvlist_rct%>%filter(lambda_db==lambda_3 &
                                                 strata==TRUE)%>%
  merge(rct_db_strata_3.results, .)%>%
  mutate(test_result=(test_coeff<cv_basket1),
         test_result_T2 =(test_coeff_T2<cv_basket2),
         test_result_T3=(test_coeff_T3<cv_basket3))%>%
  select(-cv_basket1, -cv_basket2, -cv_basket3, -lambda_db, -strata, -gamma)

save_results(rct_db_strata_3.results, "simulation_results_db.csv")

toc()

saveRDS(rcts, file = paste(output_dir, "rcts_data.rds", sep = "/"))
rm(rcts)
gc()

# Save results

results_all <- bind_rows(
  rct.results,
  rct_filt.results,
  rct_strat.results,
  rct_db_2.results,
  bts_pooled.results,
  bts_db_2.results,
  bts_filt.results,
  bts_strat.results,
  rct_db_3.results,
  bts_db_3.results,
  rct_db_3.results,
  bts_db_3.results,
  rct_db_strata_2.results,
  rct_db_strata_3.results,
  bts_db_strata_2.results,
  bts_db_strata_3.results
)

# Save results
results_all %>% group_by(p1, method) %>% summarize(NA_weights = sum(is.na(test_result))) %>%
  write.csv(paste(output_dir, "simulation_na.csv", sep = "/"))

results_all <- results_all %>%
  mutate(across(where(is.list), ~ sapply(., toString)))

save_results(results_all, "simulation_results_all_new.csv")
