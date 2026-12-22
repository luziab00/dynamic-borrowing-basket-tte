## =============================================================================
## config/input_simulation_analysis_2a_heterog.R
##
## Partial alternative (2a): treatment effect (HR = 0.70) in B1 and B2.
## Prevalence of B1 varied (p1 = 0.05, 0.20, ..., 0.95; p2 = p3);
## prognostic differences between baskets (beta = 0, -0.1, -0.2). N = 240, 20000 trials per setting.
##
## Used by: simulation/run_simulation.R; also read by the case study
## =============================================================================

monthfrac <- 365.25 / 12

## Prevalences

## Prevalences
p1 <- seq(0.05, 0.95, 0.15)
p2 <- (1 - p1) / 2
p3 <- p2
prevalences <- tibble(p1, p2, p3)

## Sample Size and Simulation
N <- 240
NSim <- 20000
Sim_cv <- 2000
threshold <- 50

block_size <- 4

## Survival time and hazard
MST_XT <- 17 * monthfrac # from given median survival time in days
h_XT <- log(2) / MST_XT # hazard=ln(2)/median survival time

MST_SoC <- 12 * monthfrac # in days
h_SoC <- log(2) / MST_SoC

h0 <- h_SoC
HR<-0.7

vary_hr <- -0.35

d <- matrix(c(vary_hr, vary_hr, rep(0, length(HR))), ncol = 3, byrow = FALSE)

x_label<-"Prevalence for Treatment Recommendation T1"
plot_caption<-paste0("Fixed Parameters: N=240, ", NSim, " simulations, prognostic subgroup effect, treatment prevalence x:1:1,\n HR for T1 and T2 = 0.7 and for T3 = 1")

beta_Treat<-0
beta_subgroups<-c(0,-0.1, -0.2)

multiplicity<-FALSE
alpha_sign<-0.05
#------------------------------------------------------------------------------
# Tuning parameters for dynamic borrowing
#------------------------------------------------------------------------------

gamma <- 1.5
lambda_1 <- 0.001
lambda_2 <- lambda <- exp(-6)
lambda_3 <- exp(-4)
