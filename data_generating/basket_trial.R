## =============================================================================
## data_generating/basket_trial.R
##
## Simulate one basket trial: patients are screened, assigned to a basket by
## their recommended treatment and randomised within the basket.
##
##   draw_cohorts()                  Recruit N patients, optionally until every
##                                   basket reaches a minimum size (threshold).
##   draw_cohorts_max()              Recruitment that stops full baskets ('Max').
##   simulate_single_trial_basket()  Generate one trial: recruitment, block
##                                   randomisation, exponential survival times,
##                                   censoring at the final analysis (0.875 N events).
## =============================================================================

draw_cohorts <- function(states,
                         probabilities,
                         threshold = 50,
                         N = 300,
                         stopfull = FALSE) {
  # Initialize counts for each state
  # use multinomial distribution
  random_samples <- rmultinom(n = N, size = 1, prob = probabilities)
  random_cohort <- apply(random_samples, 2, function(sample) {
    states[which.max(sample)]
  })

  counts <- table(factor(random_cohort, levels = states))

  n_tested <- N
  index <- seq(1, N)
  # Loop until threshold is met for all states
  while (any(counts < threshold)) {
    # draw additional sample
    sample_cohort <- rmultinom(n = 1, size = 1, prob = probabilities)
    new_cohort <- states[which.max(sample_cohort)]
    new_cohort
    n_tested <- n_tested + 1
    if (stopfull) {
      if (is.na(counts[new_cohort]) == TRUE) {
        print(new_cohort)
        print(counts)
      }
      if (counts[new_cohort] < threshold) {
        random_cohort <- append(random_cohort, new_cohort)
        index <- append(index, n_tested)
        counts <- table(factor(random_cohort, levels = states))
      }
    } else {
      random_cohort <- append(random_cohort, new_cohort)
      counts <- table(factor(random_cohort, levels = states))
      index <- append(index, n_tested)
    }
  }
  return(list(
    trial.cohort = data.frame(random_cohort = random_cohort, index = index),
    n_tested = n_tested
  ))
}

draw_cohorts_max <- function(states,
                             probabilities,
                             threshold = 50,
                             N = 300) {
  random_cohort <- c()
  index <- c()
  current_states <- states
  #number of patients tested
  t <- 0
  i <- 0
  counts <- table(factor(random_cohort, levels = states))
  while (i < N) {
    t <- t + 1
    # get number of states with counts <50
    still_missing.states <- counts[counts < threshold]
    still_missing.n_states <- length(still_missing.states)
    # total of missings to reach threshold in all states
    still_missing.missing <- sum(threshold - still_missing.states)
    if (still_missing.missing >= N - i) {
      current_states <- names(still_missing.states)
    }

    sample_cohort <- sample(
      x = states,
      size = 1,
      replace = TRUE,
      prob = probabilities
    )
    if (sample_cohort %in% current_states) {
      i <- i + 1
      random_cohort[i] <- sample_cohort
      index[i] <- t
      counts[sample_cohort]<-counts[sample_cohort]+1
    }
  }
  return(list(
    trial.cohort = data.frame(random_cohort = random_cohort, index = index),
    n_tested = t
  ))
}

simulate_single_trial_basket <- function(trial = 1,
                                         treatments = c("T1", "T2", "T3"),
                                         probabilities = c(1 / 3, 1 / 3, 1 / 3),
                                         threshold = 50,
                                         N = 300,
                                         h0,
                                         stopfull = TRUE,
                                         beta_B = c(0, 0, 0),
                                         delta = c(0, 0, 0),
                                         beta_Treat,
                                         block_size=4,
                                         RR = 5 / monthfrac,
                                         recruitment = "min"
                                         ) {
  if (recruitment == "min") {
    trial.cohorts <- draw_cohorts(
      states = treatments,
      probabilities = probabilities,
      threshold = threshold,
      N = N,
      stopfull = stopfull
    )$trial.cohort
  }  else if (recruitment == "max") {
    trial.cohorts <- draw_cohorts_max(
      states = treatments,
      probabilities = probabilities,
      threshold = threshold,
      N = N
    )$trial.cohort
  }

  baskets <- trial.cohorts[, 1]
  index_tested <- trial.cohorts[, 2]

  t.r <- (as.numeric(index_tested) - 1) * 1 / RR

  N <- length(baskets)

  X1 <- rbinom(N, 1, 0.5)
  X2 <- rnorm(N, mean = 0, sd = 1)

  # simple randomisation
  ## randomize each basket alternating between -1 (SoC) or 1 (Tx)

X_Treat <- rep(0, N)
# Block randomization
for (basket in unique(baskets)) {
  # Get indices of participants in the current basket
  basket_indices <- which(baskets == basket)

  # Number of participants in the basket
  n_participants <- length(basket_indices)

  # Number of blocks needed
  n_blocks <- ceiling(n_participants / block_size)

  # Generate treatment assignments for all blocks
  treatment_assignments <- c()
  for (i in 1:n_blocks) {
    treatment_assignments <- c(treatment_assignments, generate_block(block_size, groups=c(0,1)))
  }

  # Assign treatments to participants in the current basket
  X_Treat[basket_indices] <- treatment_assignments
}

beta_basket_mapping <- setNames(beta_B, treatments)
  delta_basket_mapping <- setNames(delta, treatments)

  h <- h0 * exp(beta_Treat * X_Treat + beta_basket_mapping[baskets] + delta_basket_mapping[baskets] *
                  X_Treat)

  OS <- sapply(h, simulate_OS_simple)

  TT <- OS + t.r
  FN <- N * 0.875

  ### add linear recruitment timeline
  rec <- recruitment_linear(
    OS = OS,
    FN = N * 0.875,
    N = N,
    RR = RR,
    t.r = t.r
  )

  ### avoid final analysis before all patients were recruited

  df.OS <- data.frame(
    trial = rep(trial, N),
    OS = rec$OS_new,
    event = rec$event_new,
    hazard = h,
    X_Treat = X_Treat,
    treatment = baskets,
    time_of_recruitment = as.numeric(rec$time_of_recruitment),
    index_tested = index_tested,
    TT=TT,
    OS_old=OS,
    p1=probabilities[1]
  )

  return(df.OS)
}
