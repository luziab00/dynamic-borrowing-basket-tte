## =============================================================================
## config/hpc/input_simulation_analysis_3a_sample_size_hpc.R
##
## HPC run, Single alternative (3a): total sample size varied (N = 120, 240,
## 480, 960), equal prevalence, no prognostic differences.
## Effect in B1 scaled with N (log HR = -0.6, -0.425, -0.3, -0.2125)
## so that the pooled analysis has about 90% power under the global alternative.
## 4 scenarios x 20,000 trials = 80,000 simulation IDs.
##
## Builds scenario_grid and make_scenario_inputs(); one simulation ID
## = one (scenario, trial) pair.
## Used by: simulation/hpc/run_simulation_hpc.R (via simulation/hpc/shell.sh)
## =============================================================================

library(tidyverse)

monthfrac <- 365.25 / 12

## Prevalences (FIXED, equal across baskets) ---------------------------------
prevalence <- c(p1 = 1/3, p2 = 1/3, p3 = 1/3)

## Sample size / simulation -------------------------------------------------
N          <- c(120, 240, 480, 960)
NSim       <- 20000    # <- this becomes `nsim` below (one array task per trial)
Sim_cv     <- 2000
threshold  <- c(25, 50, 50, 50)
block_size <- 4
n_permutation <- 2   # placeholder, permutation results of this run are not used

## Survival time and hazard --------------------------------------------------
MST_XT <- 17 * monthfrac
h_XT   <- log(2) / MST_XT

MST_SoC <- 12 * monthfrac
h_SoC   <- log(2) / MST_SoC

h0 <- h_SoC

## Treatment effect (FIXED — single scenario, taken from the old prevalence
## config: vary_hr <- -0.35, applied to T1 and T2, T3 left at null) ----------
vary_hr <- c(-0.6, -0.425, -0.300, -0.2125)
d <- matrix(c(vary_hr, rep(0, length(vary_hr)), rep(0, length(vary_hr))), ncol = 3, byrow = FALSE)

HR_label <- "HR for T1"
prevalence_label <- "Prevalence for Treatment Recommendation T1"
plot_caption <- paste0(
  "Fixed Parameters: N=", N, ", ", NSim,
  " simulations, HR for T1 and T2 = ", round(exp(vary_hr), 4), " and for T3 = 1"
)

beta_Treat     <- 0
beta_subgroups <- c(0, 0, 0)
multiplicity   <- FALSE
alpha_sign     <- 0.05

## Prognostic effects (FIXED: no prognostic effect) ---------------------------
prognostics <- c(0, 0, 0)

## Tuning parameters for dynamic borrowing ------------------------------------
gamma       <- 1.5
lambda_1    <- 0.001
lambda_2    <- exp(-6)
lambda_3    <- exp(-4)
scaling_tau <- 1

hr_of_interest <- 0.7

# ==============================================================================
# HPC additions: scenario_grid, nsim, seed, make_scenario_inputs()
# ==============================================================================

nsim <- NSim     # one array task per (scenario, trial) pair
seed <- 1234      # matches the old set.seed(1234)

basket_tests <- c("T1", "T2", "T3")

scenario_grid <- tibble::tibble(
  N         = N,
  delta_idx = seq_len(nrow(d)),
  threshold = threshold
) %>%
  dplyr::mutate(scenario_id = dplyr::row_number())

make_scenario_inputs <- function(scenario_row) {
  delta <- unlist(d[scenario_row$delta_idx, ])

  list(
    delta               = delta,
    prevalence          = prevalence,
    prognostics         = prognostics,
    prognostics_effect  = "no_prog",
    prev                = "equal",
    hr                  = exp(delta[1]),
    hr2                 = exp(delta[2]),
    hr3                 = exp(delta[3]),
    N                   = scenario_row$N,
    h0                  = h0,
    threshold           = scenario_row$threshold,
    beta_Treat          = beta_Treat,
    alpha_sign          = alpha_sign,
    gamma               = gamma,
    lambda_2            = lambda_2,
    lambda_3            = lambda_3,
    scaling_tau         = scaling_tau,
    multiplicity        = multiplicity,
    monthfrac           = monthfrac,
    basket_tests        = basket_tests,
    n_permutation       = n_permutation
  )
}
