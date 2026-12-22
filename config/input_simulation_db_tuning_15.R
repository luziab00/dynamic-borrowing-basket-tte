## =============================================================================
## config/input_simulation_db_tuning_15.R
##
## Tuning of dynamic borrowing: gamma = 1.5, lambda from 0.05 to 0 (step 0.001).
## HR = 0.70, N = 240, 10000 trials per lambda.
##
## Used by: simulation/run_simulation_db_tuning_parameters.R
## =============================================================================

monthfrac <- 365.25 / 12

## Sample Size and Simulation
N <- 240
NSim <- 10000
threshold <- 50

## Survival time and hazard
MST_XT <- 17 * monthfrac  # from given median survival time in days
h_XT <- log(2) / MST_XT   # hazard=ln(2)/median survival time

MST_SoC <- 12 * monthfrac # in days
h_SoC <- log(2) / MST_SoC

h0 <- h_SoC
beta_Treat <- log(h_XT / h0) ### or directly set coefficient

block_size<-4

HR <- 0.7
coef_active <- log(HR)

lambda_seq <- seq(0.05, 0, by = -0.001)
gamma_test <- 1.5
sim_test_cv <- 20000
probs <- c(1 / 3, 1 / 3, 1 / 3)

beta_subgroups <-c(0,0,0)
block_size<-4
