## =============================================================================
## analysis/dynamic_borrowing.R
##
## Dynamic borrowing (DB): Cox model with basket-by-treatment interaction terms
## whose deviations from the reference basket are penalised by an adaptive lasso
## (glmnet). Small estimated deviations are shrunk to zero, which borrows
## information across baskets.
##
##   dynamic_borrowing()       Fit the penalised model for one basket (common or
##                             stratified baseline hazard); returns coefficients.
##   safe_dynamic_borrowing()  Wrapper that returns NA instead of an error.
##   dynamic_borrowing.cv()    Simulate trials under the global null and return
##                             the critical value (alpha-quantile of the estimate)
##                             per basket and lambda.
##   db_analysis()             Analyse one simulated trial: estimate, true effect,
##                             bias and test decision for one basket.
## =============================================================================

dynamic_borrowing <- function(df.OS,
                              gamma,
                              basket_test = "T1",
                              lambda_db = NULL,
                              lambda_method = "default",
                              model = FALSE,
                              strata = FALSE,
                              stand_lambda = FALSE,
                              scaling = 1) {
  df.OS.borrowing <- df.OS %>%
    mutate(id = 1,
           dup_id = row_number(),
           basket = treatment) %>%
    pivot_wider(
      names_from = treatment,
      values_from = id,
      values_fill = 0
    )

  ### add column for each basket (1 if patient in row is in basket and 0 else)

  ### patID   OS_new    event_new   X_Treat     T1        T2        T3
  ### 1       20        1           1           0         1         0
  ### 2       30        0           1           1         0         0
  ### 3       10        1           0           0         0         1

  # get colnames of the other baskets
  baskets_names <- df.OS %>%
    filter(treatment != basket_test) %>%
    dplyr::select(treatment) %>%
    unique() %>%
    unlist() %>%
    sort()

  # create function with treatment x basket interaction for the other baskets
  interactionvars <- lapply(baskets_names, function(x) {
    paste0(x, substring_to_add = ":X_Treat")
  })

  if (strata) {
    formula_dynamic_borrowing <- as.formula(paste(
      "Surv(OS, event)",
      "~",
      " X_Treat",
      "+",
      paste(interactionvars, collapse = " + "),
      "+",
      "strata(basket)"
    ))
  } else{
    formula_dynamic_borrowing <- as.formula(paste(
      "Surv(OS, event)",
      "~",
      " X_Treat",
      "+",
      paste(interactionvars, collapse = " + ")
    ))
  }

  # formula for example Surv(OS_new, event_new)~ X_Treat + basket2:X_Treat + basket3:X_Treat

  initial_cox_model <- coxph(formula_dynamic_borrowing, data = df.OS.borrowing, x =
                               TRUE)

  # predictor matrix for glmnet with the interactions as own column
  # interaction: 1 if pat in basket AND treament=1 else 0

  ### patID   X_Treat     T2:X_Treat    T3:X_Treat
  ### 1       1           1             0
  ### 2       1           0             0
  ### 3       0           0             0

  predictor_matrix <- initial_cox_model$x

  ### use results from
  adaptive_weights <- (abs(coef(initial_cox_model) / scaling))^-gamma
  adaptive_weights[1] <- 0

  if (any(is.na(adaptive_weights) == TRUE)) {
    return(NA)
  }

  if (strata) {
    y <- stratifySurv(Surv(df.OS.borrowing$OS, df.OS.borrowing$event),
                      df.OS.borrowing$basket)
  } else {
    y <- Surv(df.OS.borrowing$OS, df.OS.borrowing$event)
  }

  if (stand_lambda) {
    scaling_factor <- sum(adaptive_weights) / length(adaptive_weights)
  } else {
    scaling_factor <- 1
  }

  adjusted_adaptive_weights <- adaptive_weights / scaling_factor
  lambda_db_model <- lambda_db * scaling_factor

  if (is.null(lambda_db)) {
    print("help")
    cox_model.alasso.cv <- cv.glmnet(
      x = predictor_matrix,
      y = y,
      family = "cox",
      penalty.factor = adaptive_weights,
      type.measure = lambda_method
    )
    return(coef(cox_model.alasso.cv, s = cox_model.alasso.cv$lambda.min))
  } else {
    cox_model.alasso <- glmnet(
      x = predictor_matrix,
      y = y,
      family = "cox",
      penalty.factor = adjusted_adaptive_weights,
      alpha = 1,
      lambda = lambda_db_model
    )

    coeffs <- as.matrix(coef(cox_model.alasso))
    colnames(coeffs) <- round(cox_model.alasso$lambda / scaling_factor, 5)

    if (model) {
      return(cox_model.alasso)
    } else {
      return(coeffs)
    }
  }
}

safe_dynamic_borrowing <- function(df.OS,
                                   gamma,
                                   basket_test,
                                   lambda,
                                   strata,
                                   only_theta = FALSE,
                                   stand_lambda = FALSE,
                                   scaling = 1) {
  out <- tryCatch({
    # call your existing function
    dynamic_borrowing(
      df.OS        = df.OS,
      gamma        = gamma,
      basket_test  = basket_test,
      lambda_db    = lambda,
      strata       = strata,
      stand_lambda = stand_lambda,
      scaling = scaling
    )
  }, error = function(e) {
    NA
  })

  if (is.atomic(out) && length(out) == 1L && is.na(out)) {
    treatments   <- sort(unique(df.OS$treatment))
    baskets      <- setdiff(treatments, basket_test)
    row_nms      <- c("X_Treat", paste0(baskets, ":X_Treat"))

    k <- length(lambda)

    mat_na <- Matrix(
      data   = NA_real_,
      nrow   = length(row_nms),
      ncol   = k,
      sparse = TRUE,
      dimnames = list(row_nms, as.character(lambda))
    )
    out <- mat_na
  }

  if (only_theta) {
    # return the very first coefficient (NA if we fell into the error branch)
    return(out[1])
  } else {
    # return the full matrix (dense or sparse)
    return(out)
  }
}

### function finding critical values

dynamic_borrowing.cv <- function(results_global_null = NULL,
                                 probabilities = c(1 / 3, 1 / 3, 1 / 3),
                                 N,
                                 Sim = 10,
                                 alpha_sign = 0.05,
                                 h0 = log(2)/(365.25),
                                 lambda_cv,
                                 gamma,
                                 plot = FALSE,
                                 save_data = FALSE,
                                 stop_min_full = FALSE,
                                 threshold = 50,
                                 design = "basket",
                                 strata = FALSE,
                                 monthfrac = 365.25 / 12,
                                 stand_lambda = FALSE,
                                 scaling = 1) {
  basket_tests <- c("T1", "T2", "T3")

  trials <- seq(1, Sim)
  cat(
    "Outer loop: Running test",
    probabilities[[1]],
    "with",
    length(availableWorkers()),
    "workers available.\n"
  )

  # Combined future_map
  results <- future_map(trials, function(trial_id) {
    # Conditional logic for trial simulation
    simulated_trial <- if (design == "basket") {
      simulate_single_trial_basket(
        trial = trial_id,
        h0 = h0,
        N = N,
        threshold = threshold,
        stopfull = TRUE,
        probabilities = probabilities,
        treatments = c("T1", "T2", "T3"),
        beta = c(0, 0, 0),
        delta = c(0, 0, 0),
        beta_Treat = 0,
        block_size = 4,
        RR = 5 / monthfrac,
        recruitment = "max"
      )
    } else if (design == "rct") {
      simulate_single_trial(
        trial = trial_id,
        h0 = h0,
        N = N,
        recruitment = "linear",
        interim = FALSE,
        alpha = alpha_sign,
        probabilities = probabilities,
        treatments = c("T1", "T2", "T3"),
        beta = c(0, 0, 0),
        delta = c(0, 0, 0),
        beta_Treat = 0,
        RR = 5 / monthfrac
      )
    } else {
      stop("Unknown design type")
    }

    # Results for non-stratified borrowing
    test_results <- map(basket_tests, function(basket_test) {
      safe_dynamic_borrowing(
        df.OS = simulated_trial,
        gamma = gamma,
        basket_test = basket_test,
        lambda = lambda_cv,
        strata = strata,
        stand_lambda = stand_lambda,
        scaling = scaling
      ) %>% .[1, ] %>% data.frame("test_coeff" = .,
                                  lambda_db = sort(lambda_cv, decreasing = TRUE))
    })

    # Combine results into a tibble
    results_df <- data.frame(trial = trial_id,
                             non_strata = setNames(test_results, basket_tests))
  }, .options = furrr_options(seed = TRUE))

  # Convert results to a single data frame
  results_df <- bind_rows(results)

  colnames(results_df)[3] <- "lambda_db"

  cat("Calculating critical values \n")

  cv_list <- c(
    "non_strata.T1.test_coeff",
    "non_strata.T2.test_coeff",
    "non_strata.T3.test_coeff"
  )

  quantile_results <- results_df %>%
    group_by(lambda_db) %>%
    summarise(across(
      all_of(cv_list),
      ~ quantile(.x, probs = alpha_sign, na.rm = TRUE)
    ))

  colnames(quantile_results)[2:4] <- c("cv_basket1", "cv_basket2", "cv_basket3")

  quantile_results["prev_1"] <- probabilities[[1]]
  quantile_results["prev_2"] <- probabilities[[2]]
  quantile_results["prev_3"] <- probabilities[[3]]

  return(list(coeff_list = results_df, cv_list = quantile_results))
}

### function finding critical values

db_analysis <- function(df,
                        g,
                        l,
                        cv_value=NA,
                        model = FALSE,
                        multiplicity = FALSE,
                        basket_test = "T1",
                        strata = FALSE,
                        stand_lambda = FALSE,
                        scaling = 1) {
  # Perform primary analysis if multiplicity is TRUE
  # true coeff
  mean_hazard_SoC <- mean(df$hazard[df$X_Treat == 0 &
                                      df$treatment == basket_test])
  mean_hazard_PDC <- mean(df$hazard[df$X_Treat == 1 &
                                      df$treatment == basket_test])
  true_HR <- mean_hazard_PDC / mean_hazard_SoC
  true_coeff <- log(mean_hazard_PDC / mean_hazard_SoC)

  if (multiplicity) {
    primary <- pooled_analysis(df, alpha_sign = alpha_pooled)

    # If primary analysis is not significant, return basic results
    if (!primary$test_result) {
      return(
        list(
          test_result = primary$test_result,
          test_coeff = primary$test_coeff,
          p1 = primary$p1,
          p1_true = primary$p1_true,
          trial = primary$trial,
          N_Treat = sum(df$X_Treat == 1),
          N_Control = sum(df$X_Treat == 0),
          hazard_Treat = mean(df$hazard[df$X_Treat == 1]),
          hazard_Control = mean(df$hazard[df$X_Treat == 0]),
          N_events = sum(df$event),
          true_HR = true_HR,
          true_coeff = true_coeff
        )
      )
    }
  }

  # Extract relevant information
  prev1 <- as.numeric(df$p1[[1]])
  prev1_true <- mean(df$treatment == basket_test)
  trial <- df$trial[1]

  # Run the Cox model with dynamic borrowing
  result <- tryCatch({
    dynamic_borrowing(
      df.OS = df,
      gamma = g,
      basket_test = basket_test,
      lambda_db = l,
      model = model,
      strata = strata,
      stand_lambda = stand_lambda,
      scaling = scaling
    )
  }, error = function(e) {
    if (model)
      return(NULL)
    else
      return(NA)
  })

  # If a Cox model is requested, return the model
  if (model) {
    return(result)
  }

  # If the result from dynamic borrowing is NA, set test result to NA
  test_coeff <- result[1]
  test_coeff_borrowing <- list(result[2:3])
  names(test_coeff_borrowing) <- NULL

  if (is.na(test_coeff)) {
    test_result <- NA
    test_coeff_borrowing <- NA
  } else {
    # Compare the test coefficient with a critical value (cv) to determine the result
    test_result <- (test_coeff < cv_value)
  }

  # Return the analysis results as a list
  return(
    list(
      test_result = test_result,
      test_coeff = test_coeff,
      p1 = prev1,
      p1_true = prev1_true,
      trial = trial,
      N_Treat = sum(df$X_Treat == 1),
      N_Control = sum(df$X_Treat == 0),
      hazard_Treat = mean(df$hazard[df$X_Treat == 1]),
      hazard_Control = mean(df$hazard[df$X_Treat == 0]),
      N_events = sum(df$event),
      variance = NA,
      true_HR = true_HR,
      true_coeff = true_coeff,
      test_coeff_borrowing = test_coeff_borrowing
    )
  )
}
