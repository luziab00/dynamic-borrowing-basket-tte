## =============================================================================
## config/input_simulation_analysis_1.R
##
## Recruitment study: prevalence of B1 varied (p1 = 0.05, 0.10, ..., 0.95 and 1/3),
## N = 240, 1000 trials per setting.
##
## Used by: simulation/run_simulation_recruitment.R, plots/recruitment.R
## =============================================================================

monthfrac <- 365.25 / 12

## Prevalences
p1 <- c(seq(0.05, 0.95, 0.05), 1/3)
p2 <- (1 - p1) / 2
p3 <- p2
prevalences <- tibble(p1, p2, p3)

## Sample Size and Simulation
N <- 240
NSim <- 1000
Sim_cv <- 2000
threshold <- 50

block_size <- 4

## Survival time and hazard
MST_XT <- 17 * monthfrac # from given median survival time in days
h_XT <- log(2) / MST_XT # hazard=ln(2)/median survival time

MST_SoC <- 12 * monthfrac # in days
h_SoC <- log(2) / MST_SoC

h0 <- h_SoC
beta_Treat <- log(1) ### or directly set coefficient

d <- c(0, 0, 0)

#------------------------------------------------------------------------------
# Tuning parameters for dynamic borrowing
#------------------------------------------------------------------------------

gamma <- 1.5
lambda <- 0.001
