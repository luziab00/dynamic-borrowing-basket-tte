## =============================================================================
## simulation/db_cv_prev.R
##
## Critical values for dynamic borrowing, for every prevalence setting, both
## designs (basket trial and RCT), both baseline variants and three values of
## lambda. Each critical value is the alpha-quantile of the DB estimate in
## trials simulated under the global null.
##
## Run first: all simulation scripts read the output.
## Usage:  Rscript simulation/db_cv_prev.R
## Output: results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_{bts,rct}_gamma_1_5.rds
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("analysis/pooled_analysis.R")
source("analysis/separate_analysis.R")

source("utils/helper_functions.R")
source("utils/__init__.R")

## Critical values are written where the simulation scripts read them
output_dir <- "results/db_cv/cv_for_prev_with_adjusted_weights"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# Enable progress reporting
handlers(global = TRUE)  # Default handler for all environments (CLI, RStudio, etc.)
handlers("txtprogressbar")
parallel::detectCores()

numCores <- availableCores()
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers=numCores)

set.seed(1234)

monthfrac <- 365.25 / 12

## Prevalences

p1 <- c(1/3, seq(0.05, 0.95, 0.15), 0.1)
p2 <- (1 - p1) / 2
p3 <- p2
prevalences <- tibble(p1, p2, p3)

prev_list <- apply(prevalences, 1, as.list)

## Sample Size and Simulation
N <- 240
Sim_cv <- 50000
## One-sided level of each basket test. The critical values used in the paper
## use 0.05; set multiplicity <- TRUE for the Bonferroni variant (0.05/3),
## which run_simulation.R reads as *_multiplicity.rds
multiplicity <- FALSE
alpha_sign <- if (multiplicity) 0.05 / 3 else 0.05
block_size <- 4

## Survival time and hazard
MST_XT <- 17 * monthfrac # from given median survival time in days
h_XT <- log(2) / MST_XT # hazard=ln(2)/median survival time

months_median_os<-12

MST_SoC <- months_median_os * monthfrac # in days
h_SoC <- log(2) / MST_SoC

h0 <- h_SoC

beta_Treat <- 0 ### or directly set coefficient
threshold<-50

#------------------------------------------------------------------------------
# Tuning parameters for dynamic borrowing
#------------------------------------------------------------------------------

gamma <-  1.5
lambda_1 <-exp(-7)
lambda_2 <-exp(-6)
lambda_3 <-exp(-4)

scaling_tau <- 1   # 1 = no scaling of the adaptive weights (as in the paper)

## File name suffix, matching the names read by the simulation scripts
file_suffix <- paste0(if (multiplicity) "_multiplicity" else "",
                      if (scaling_tau != 1) "_scale" else "")

design<-"basket"
#-------------------------------------------------------------------------------
# Calculate critical values for dynamic borrowing - average prevalence

message("Number of parallel workers: ", nbrOfWorkers())

cat("Calculate cv for basket trial")
tic()
with_progress({
  p <- progressor(along = prev_list)

  # 1) For each prev, run true/false and return a list(cv_list, coeff_list)
  results_bts <- map(prev_list, ~{
    p()            # update progress bar
    prob <- .x

    out_strata <- dynamic_borrowing.cv(
      N = N,
      Sim = Sim_cv,
      alpha_sign = alpha_sign,
      h0 = h0,
      lambda_cv = c(lambda_1, lambda_2, lambda_3),
      gamma = gamma,
      plot = FALSE,
      save_data = TRUE,
      probabilities = prob,
      stop_min_full = TRUE,
      threshold = threshold,
      strata = TRUE,
      design = "basket",
      stand_lambda = TRUE,
      scaling=scaling_tau
    )
    out_non  <- dynamic_borrowing.cv(
      N = N,
      Sim = Sim_cv,
      alpha_sign = alpha_sign,
      h0 = h0,
      lambda_cv = c(lambda_1, lambda_2, lambda_3),
      gamma = gamma,
      plot = FALSE,
      save_data = TRUE,
      probabilities = prob,
      stop_min_full = TRUE,
      threshold = threshold,
      strata = FALSE,
      design = "basket",
      stand_lambda = TRUE,
      scaling = scaling_tau
    )

    # combine each of the two returned pieces, tagging strata
    cv_tbl    <- bind_rows(
      out_strata$cv_list   %>% mutate(strata = TRUE),
      out_non$cv_list      %>% mutate(strata = FALSE)
    )
    coef_tbl  <- bind_rows(
      out_strata$coeff_list %>% mutate(strata = TRUE),
      out_non$coeff_list    %>% mutate(strata = FALSE)
    )%>%mutate(prev1=prob[1], prev_2=prob[2], prev_3=prob[3])

    list(
      cv_list     = cv_tbl,
      coeff_list  = coef_tbl
    )
  })
})
toc()

# 2) now pull them out and bind into two big tables
combined_cv <- bind_rows( map(results_bts, "cv_list") ) %>%
  mutate(gamma = gamma)

combined_coeff <- bind_rows( map(results_bts, "coeff_list") ) %>%
  mutate(gamma = gamma)

saveRDS(combined_cv, file = file.path(output_dir, paste0("cv_results_bts_gamma_1_5", file_suffix, ".rds")))
saveRDS(combined_coeff, file = file.path(output_dir, paste0("coeff_cv_bts_gamma_1_5", file_suffix, ".rds")))

rm(combined_cv, combined_coeff)

cat("Calculate cv for RCT trial")
tic()
with_progress({
  p <- progressor(along = prev_list)

  # 1) For each prev, run true/false and return a list(cv_list, coeff_list)
  results_rct <- map(prev_list, ~{
    p()            # update progress bar
    prob <- .x

    out_strata <- dynamic_borrowing.cv(
      N = N,
      Sim = Sim_cv,
      alpha_sign = alpha_sign,
      h0 = h0,
      lambda_cv = c(lambda_1, lambda_2, lambda_3),
      gamma = gamma,
      plot = FALSE,
      save_data = TRUE,
      probabilities = prob,
      strata = TRUE,
      stop_min_full = TRUE,
      threshold = 0,
      design = "rct",
      stand_lambda = TRUE,
      scaling = scaling_tau
    )
    out_non  <- dynamic_borrowing.cv(
      N = N,
      Sim = Sim_cv,
      alpha_sign = alpha_sign,
      h0 = h0,
      lambda_cv = c(lambda_1, lambda_2, lambda_3),
      gamma = gamma,
      plot = FALSE,
      save_data = TRUE,
      probabilities = prob,
      stop_min_full = TRUE,
      threshold = 0,
      design = "rct",
      strata = FALSE,
      stand_lambda = TRUE,
      scaling = scaling_tau
    )

    # combine each of the two returned pieces, tagging strata
    cv_tbl    <- bind_rows(
      out_strata$cv_list   %>% mutate(strata = TRUE),
      out_non$cv_list      %>% mutate(strata = FALSE)
    )
    coef_tbl  <- bind_rows(
      out_strata$coeff_list %>% mutate(strata = TRUE),
      out_non$coeff_list    %>% mutate(strata = FALSE)
    )%>%mutate(prev1=prob[1], prev_2=prob[2], prev_3=prob[3])

    list(
      cv_list     = cv_tbl,
      coeff_list  = coef_tbl
    )
  })
})
toc()

# 2) now pull them out and bind into two big tables
combined_cv <- bind_rows( map(results_rct, "cv_list") ) %>%
  mutate(gamma = gamma)

combined_coeff <- bind_rows( map(results_rct, "coeff_list") ) %>%
  mutate(gamma = gamma)

saveRDS(combined_cv, file = file.path(output_dir, paste0("cv_results_rct_gamma_1_5", file_suffix, ".rds")))
saveRDS(combined_coeff, file = file.path(output_dir, paste0("coeff_cv_rct_gamma_1_5", file_suffix, ".rds")))

plan(sequential)
