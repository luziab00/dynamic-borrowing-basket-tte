## =============================================================================
## utils/helper_functions.R
##
## Small helper functions shared by the simulation scripts.
##
##   parse_args()               Read the config file name from the command line.
##   simulate_OS_simple()       Exponential survival time for a given hazard.
##   recruitment_linear()       Recruitment times and censoring at the final
##                              analysis (after a fixed number of events).
##   generate_block()           One randomisation block.
##   get_max_value(), treatment_distribution(), count_treatments_in_arm()
##                              Summaries of simulated trials.
##   calculate_z_value()        Signed z statistic from survdiff().
##   save_results()             Write results to a csv file (appends if it exists).
## =============================================================================

library(ggplot2)
library(survival)
library(nph)

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0) {
    stop("No input parameters file provided")
  }
  return(args[1])
}

# Simple OS simulation using exponential distribution
simulate_OS_simple <- function(hazard) {
  -log(runif(1)) / hazard
}

# simulate linear recruitment
#recruitment rate (RR): 5 pro monat -> 5/monthfrac pro tag
#final analysis after FN events: ATTRACT 210 -> N*0.8
recruitment_linear <- function(OS,
                               RR = 5 / monthfrac,
                               FN,
                               N,
                               t.r = NULL) {
  if (length(t.r) == 0) {
    t.r <- seq(0, N - 1) * 1 / RR
  }
  TT <- OS + t.r

  TT.lastevent <- TT %>% sort() %>% .[FN]
  t.last_recruitment<-max(t.r)
  t.final_analysis<-max(TT.lastevent, t.last_recruitment)
  event_new <- ifelse(TT <= t.final_analysis, 1, 0)
  OS_new <- ifelse(event_new == 0, OS - (TT - t.final_analysis), OS)

  OS_new<-ifelse(OS_new<=1, 1, OS_new)

  return(list(
    OS_new = OS_new,
    event_new = event_new,
    TT = TT,
    time_of_recruitment = t.r
  ))
}

generate_block <- function(block_size, groups) {
  n_groups<-length(groups)
  block <- rep(groups, each = block_size / 2)
  return(sample(block))
}

get_max_value <- function(df, column_name) {
  max(df[[column_name]], na.rm = TRUE)
}

treatment_distribution <- function(df, column_name) {
  df[[column_name]] %>% sort() %>% as_factor() %>% summary()
}

count_treatments_in_arm <- function(df) {
  df %>% group_by(treatment, X_Treat) %>%
    summarize(count = n(), .groups = "drop") %>%
    tidyr::complete(treatment, X_Treat, fill = list(count = 0)) %>%
    mutate(name = paste(treatment, X_Treat, sep = "_")) %>%
    select(name, count) %>%
    deframe()
}

calculate_z_value <- function(surv_diff) {
  chi_square_stat <- surv_diff$chisq

  observed_events <- surv_diff$obs
  expected_events <- surv_diff$exp
  direction <- ifelse(observed_events[2] < expected_events[2], 1, -1)

  # Calculate the z-value
  z_value <- direction * sqrt(chi_square_stat)

  # Return the z-value
  return(z_value)
}

save_results <- function(results, filename) {
  # Automatically collapse list-columns
  is_list_col <- sapply(results, is.list)
  if (any(is_list_col)) {
    results[is_list_col] <- lapply(results[is_list_col], function(col) {
      sapply(col, function(x) {
        if (is.null(x)) return(NA)
        if (length(x) == 0) return("")
        paste(as.character(x), collapse = ";")
      })
    })
  }

  # Define file path
  filepath <- file.path(output_dir, filename)

  # Save the file
  if (!file.exists(filepath)) {
    write.csv(results, file = filepath, row.names = FALSE)
  } else {
    write.table(results, file = filepath, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  }
}
