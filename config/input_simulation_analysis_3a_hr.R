## =============================================================================
## config/input_simulation_analysis_3a_hr.R
##
## Single alternative (3a): treatment effect in B1 varied.
## Equal, skewed and reverse-skewed prevalence; no, worst and best
## prognosis of B1. N = 240, 2000 trials per setting.
##
## Used by: simulation/run_simulation_hr_new_v2.R
## =============================================================================

monthfrac <- 365.25 / 12

## Prevalences

equal <- c(1/3, 1/3, 1/3)
names(equal) <- c("p1", "p2", "p3")

skewed <-  c(0.1, 0.45, 0.45)
names(skewed) <- c("p1", "p2", "p3")

skewed_rev <-  c(0.8, 0.1, 0.1)
names(skewed_rev) <- c("p1", "p2", "p3")

## Sample Size and Simulation
N <- 240
NSim <- 2000
Sim_cv <- 20000
threshold <- 50

block_size <- 4

## Survival time and hazard
MST_XT <- 17 * monthfrac # from given median survival time in days
h_XT <- log(2) / MST_XT # hazard=ln(2)/median survival time

MST_SoC <- 12 * monthfrac # in days
h_SoC <- log(2) / MST_SoC

h0 <- h_SoC

h0 <- h_SoC

vary_coeff<-seq(-2, 0, 0.25)

d <- matrix(c(vary_coeff, rep(0, length(vary_coeff)), rep(0, length(vary_coeff))), ncol = 3, byrow = FALSE)

HR_label<-"HR for T1"
plot_caption<-paste0("Fixed Parameters: HR=1 for T3, N=240 and ", NSim, " simulations")

beta_Treat<-0
beta_subgroups<-c(0,0,0)
multiplicity<-FALSE
alpha_sign<-0.05

#------------------------------------------------------------------------------
# Prognostic effects:
no_prog<-c(0,0,0)
t1_worst_progn<-c(0, -0.1, -0.2)
t1_best_progn<-c(-0.2, -0.1, 0)

prognostics<-list(no_prog, t1_worst_progn, t1_best_progn)
#------------------------------------------------------------------------------
# Tuning parameters for dynamic borrowing
#------------------------------------------------------------------------------

gamma <- 1.5
lambda_1 <- exp(-7)
lambda_2 <- exp(-6)
lambda_3 <- exp(-4)
scaling<-1

hr_of_interest <- 0.7

x_coeff<-expression(beta[~~3~","~"S1"])
x_hr<-expression(HR[~"S1"])
