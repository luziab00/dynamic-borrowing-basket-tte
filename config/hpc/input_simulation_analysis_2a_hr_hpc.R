## =============================================================================
## config/hpc/input_simulation_analysis_2a_hr_hpc.R
##
## HPC run, Partial alternative (2a): treatment effect in B1 and B2 varied
## (9 values), equal prevalence, with and without prognostic differences.
## N = 240. 18 scenarios x 20,000 trials = 360,000 simulation IDs.
##
## Builds scenario_grid and make_scenario_inputs(); one simulation ID
## = one (scenario, trial) pair.
## Used by: simulation/hpc/run_simulation_hpc.R (via simulation/hpc/shell.sh)
## =============================================================================

library(tidyverse)

monthfrac <- 365.25 / 12

## Prevalences ------------------------------------------------------------
equal <- c(1/3, 1/3, 1/3);      names(equal)      <- c("p1", "p2", "p3")

prevalence_list <- list(equal = equal)

## Sample size / simulation -------------------------------------------------
N         <- 240
NSim      <- 20000     # <- this becomes `nsim` below (one array task per trial)
Sim_cv    <- 20000
threshold <- 50
block_size <- 4
n_permutation <- 1   # placeholder, do not use the permutation results of this run

## Survival time and hazard --------------------------------------------------
MST_XT <- 17 * monthfrac
h_XT   <- log(2) / MST_XT

MST_SoC <- 12 * monthfrac
h_SoC   <- log(2) / MST_SoC

h0 <- h_SoC

vary_coeff <- seq(-2, 0, 0.25)
no_effect  <- rep(0, length(vary_coeff))
d <- matrix(c(vary_coeff, vary_coeff, no_effect), ncol = 3, byrow = FALSE)   # columns: B1, B2, B3

HR_label <- "HR for T1"
beta_Treat <- 0
beta_subgroups <- c(0, 0, 0)
multiplicity <- FALSE
alpha_sign <- 0.05

## Prognostic effects ---------------------------------------------------------
no_prog        <- c(0, 0, 0)
t1_worst_progn <- c(0, -0.1, -0.2)

prognostics_list <- list(
  no_prog        = no_prog,
  t1_worst_progn = t1_worst_progn
)

## Tuning parameters for dynamic borrowing ------------------------------------
gamma     <- 1.5
lambda_1  <- exp(-7)
lambda_2  <- exp(-6)
lambda_3  <- exp(-4)
scaling_tau <- 1

hr_of_interest <- 0.7

# ==============================================================================
# HPC additions: scenario_grid, nsim, seed, make_scenario_inputs()
# ==============================================================================

nsim <- NSim     # one array task per (scenario, trial) pair
seed <- 1234      # matches the old set.seed(1234)

basket_tests <- c("T1", "T2", "T3")

# One row per (delta row) x (prevalence) x (prognostics) combination.
# NOTE: no `trial` column here — that's what `nsim`/iter now handles.
scenario_grid <- tidyr::crossing(
  delta_idx       = seq_len(nrow(d)),
  prevalence_idx  = seq_along(prevalence_list),
  prognostics_idx = seq_along(prognostics_list)
) %>%
  dplyr::mutate(scenario_id = dplyr::row_number())

make_scenario_inputs <- function(scenario_row) {
  delta       <- unlist(d[scenario_row$delta_idx, ])
  prevalence  <- prevalence_list[[scenario_row$prevalence_idx]]
  prognostics <- prognostics_list[[scenario_row$prognostics_idx]]

  prognostics_effect <- names(prognostics_list)[scenario_row$prognostics_idx]
  prev_name           <- names(prevalence_list)[scenario_row$prevalence_idx]

  list(
    delta               = delta,
    prevalence          = prevalence,
    prognostics         = prognostics,
    prognostics_effect  = prognostics_effect,
    prev                = prev_name,
    hr                  = exp(delta[1]),
    hr2                 = exp(delta[2]),
    hr3                 = exp(delta[3]),
    N                   = N,
    h0                  = h0,
    threshold           = threshold,
    beta_Treat          = beta_Treat,
    beta_subgroups      = prognostics,
    alpha_sign          = alpha_sign,
    gamma               = gamma,
    lambda_2            = lambda_2,
    lambda_3            = lambda_3,
    scaling_tau         = scaling_tau,
    multiplicity        = multiplicity,
    monthfrac           = monthfrac,
    basket_tests        = basket_tests,
   n_permutation        = n_permutation
  )
}
