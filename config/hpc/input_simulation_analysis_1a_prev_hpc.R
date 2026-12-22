## =============================================================================
## config/hpc/input_simulation_analysis_1a_prev_hpc.R
##
## HPC run, Global alternative (1a): prevalence of B1 varied
## (p1 = 0.05, 0.20, ..., 0.95; p2 = p3), with and without prognostic
## differences; HR = 0.70 in B1, B2 and B3. N = 240.
## 14 scenarios x 20,000 trials = 280,000 simulation IDs.
##
## Builds scenario_grid and make_scenario_inputs(); one simulation ID
## = one (scenario, trial) pair.
## Used by: simulation/hpc/run_simulation_hpc.R (via simulation/hpc/shell.sh)
## =============================================================================

library(tidyverse)

monthfrac <- 365.25 / 12

## Prevalences (VARIED) ------------------------------------------------------
## p1 sweeps 0.05 -> 0.95 in steps of 0.15; p2 = p3 = (1 - p1) / 2, matching
## the old server script exactly.
p1_seq <- seq(0.05, 0.95, 0.15)

prevalence_list <- purrr::map(p1_seq, function(p1) {
  p2 <- (1 - p1) / 2
  p3 <- p2
  v <- c(p1, p2, p3)
  names(v) <- c("p1", "p2", "p3")
  v
})
names(prevalence_list) <- sprintf("p1_%.2f", p1_seq)

## Sample size / simulation -------------------------------------------------
N          <- 240
NSim       <- 20000    # <- this becomes `nsim` below (one array task per trial)
Sim_cv     <- 2000
threshold  <- 50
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
vary_hr <- -0.35
d <- matrix(c(vary_hr, vary_hr, vary_hr), ncol = 3, byrow = FALSE)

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

## Prognostic effects ---------------------------------------------------------
## The old prevalence-sweep script never touched prognostics, but both
## settings from the treatment-effect HPC config are kept here so each
## prevalence scenario is run under both "no effect" and "T1 worst" prognostic
## conditions.
no_prog        <- c(0, 0, 0)
t1_worst_progn <- c(0, -0.1, -0.2)

prognostics_list <- list(
  no_prog        = no_prog,
  t1_worst_progn = t1_worst_progn
)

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

# One row per (prevalence) x (delta row) x (prognostics) combination.
# NOTE: no `trial` column here — that's what `nsim`/iter now handles.
# delta has length 1 here (fixed HR), so scenario_grid sweeps prevalence
# crossed with both prognostic-effect settings — 7 prevalences x 2
# prognostics = 14 scenarios total.
scenario_grid <- tidyr::crossing(
  prevalence_idx  = seq_along(prevalence_list),
  delta_idx       = seq_len(nrow(d)),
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
