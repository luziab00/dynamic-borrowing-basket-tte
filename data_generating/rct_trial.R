## =============================================================================
## data_generating/rct_trial.R
##
## Simulate one RCT: patients are randomised regardless of their recommended
## treatment; the subgroup (T1-T3) is only used for the analysis.
##
##   simulate_single_trial()  Generate one trial with exponential survival times,
##                            linear recruitment and censoring at the final analysis.
## =============================================================================

simulate_single_trial <- function(trial,
                                  h0,
                                  corr_cov = 0,
                                  N,
                                  recruitment = "same",
                                  interim = FALSE,
                                  alpha = 0.05,
                                  probabilities = c(1 / 3, 1 / 3, 1 / 3),
                                  treatments = c("T1", "T2", "T3"),
                                  beta_B = c(0, 0, 0),
                                  delta = c(0, 0, 0),
                                  beta_Treat=log(0.6),
                                  RR = 5 / monthfrac,
                                  block_size = 4) {
  # block randomization
  n_blocks <- ceiling(N / block_size)  # Number of blocks
  X_Treat <- replicate(n_blocks, generate_block(block_size, groups = c(0,1)))%>%as.vector()

  X_Treat <- X_Treat[1:N]

  # simulate PDC-screening (independent of randomization)
  treatment_cohort <- sample(treatments,
                             size = N,
                             prob = probabilities,
                             replace = TRUE)

  beta_basket_mapping <- setNames(beta_B, treatments)
  delta_basket_mapping <- setNames(delta, treatments)

  ##simulate OS
  h <- h0 * exp(beta_Treat * X_Treat + beta_basket_mapping[treatment_cohort] + delta_basket_mapping[treatment_cohort] *
                  X_Treat)

  OS <- sapply(h, simulate_OS_simple)

  ## add recruitment
  if (recruitment == "linear") {
    rec <- recruitment_linear(
      OS = OS,
      FN = N * 0.875,
      N = N,
      RR = RR)

      df.OS <- data.frame(
          trial = rep(trial, N),
          OS=rec$OS_new,
          event = rec$event_new,
          hazard = h,
          X_Treat = X_Treat,
          treatment = treatment_cohort,
          time_of_recruitment=as.numeric(rec$time_of_recruitment),
          index_tested= seq(1,N),
          p1=probabilities[1],
          TT=rec$TT
      )
      return(df.OS)
  } else {
    df.OS <- data.frame(
      cbind(
        trial = rep(trial, N),
        OS,
        event = rep(1, N),
        hazard = h,
        X_Treat = X_Treat,
        treatment = treatment_cohort
      )
    )
    return(df.OS)
  }
}
