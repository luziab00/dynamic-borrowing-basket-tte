## =============================================================================
## analysis/separate_analysis.R
##
## Basket-specific analyses without borrowing.
##
##   strat_analysis()          'Individual': Cox model using only the patients of
##                             one basket (both arms).
##   filt_all_cont_analysis()  'Shared control': treated patients of one basket
##                             against all control patients.
## =============================================================================

strat_analysis <- function(df, model = FALSE, multiplicity=FALSE, alpha_sign=0.05, basket_test = "T1") {
  # Perform primary analysis if multiplicity is TRUE

  # true coeff
  mean_hazard_SoC <- mean(df$hazard[df$X_Treat == 0 & df$treatment==basket_test])
  mean_hazard_PDC <- mean(df$hazard[df$X_Treat == 1 & df$treatment==basket_test])
  true_HR<-mean_hazard_PDC/mean_hazard_SoC
  true_coeff<-log(mean_hazard_PDC/mean_hazard_SoC)

  if (multiplicity) {
    primary <- pooled_analysis(df, alpha_sign=alpha_pooled)

    # If primary analysis is not significant, return basic results
    if (!primary$test_result) {
      return(list(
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
        true_HR=true_HR,
        true_coeff=true_coeff
      ))
    }
  }

  # Extract relevant information
  prev1 <- as.numeric(df$p1[[1]])
  prev1_true <- mean(df$treatment == basket_test)
  trial <- df$trial[1]

  # Try to fit the Cox model for the subgroup (subset: treatment == "T1")

  df_filtered <- df %>% filter(treatment == basket_test)
  result <- tryCatch({
    cox_model <- coxph(Surv(OS, event) ~ X_Treat, data = df_filtered)
    model_summary <- summary(cox_model)

    # Extract coefficient and p-value if the term exists
    term_name <- "X_Treat"
    test_coeff <- model_summary$coefficients[term_name, "coef"]
    pvalue <- model_summary$coefficients[term_name, "Pr(>|z|)"]
    var<-vcov(cox_model)[[1]]

    list(test_coeff = test_coeff, pvalue = pvalue, cox_model = cox_model, variance=var)
  }, error = function(e) {
    # Return NA in case of error
    list(test_coeff = NA, pvalue = NA, cox_model = NULL, variance=NA)
  })

  # Unpack the result
  test_coeff <- result$test_coeff
  pvalue <- result$pvalue
  cox_model <- result$cox_model

  # Determine test result based on the coefficient and p-value
  test_result <- if (!is.na(test_coeff) && test_coeff <= 0) {
    pvalue <- pvalue / 2
    pvalue < alpha_sign
  } else if (!is.na(test_coeff)) {
    pvalue <- 1
    FALSE
  } else {
    NA
  }

  # Return the model if requested, otherwise return results
  if (model) {
    return(cox_model)
  } else {
    return(list(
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
      variance=result$variance,
      true_HR=true_HR,
      true_coeff=true_coeff
    ))
  }
}

filt_all_cont_analysis <- function(df, model = FALSE, multiplicity = FALSE, alpha_sign=0.05, basket_test = "T1") {
  # true coeff
  mean_hazard_SoC <- mean(df$hazard[df$X_Treat == 0 & df$treatment==basket_test])
  mean_hazard_PDC <- mean(df$hazard[df$X_Treat == 1 & df$treatment==basket_test])
  true_HR<-mean_hazard_PDC/mean_hazard_SoC
  true_coeff<-log(mean_hazard_PDC/mean_hazard_SoC)

  # Perform primary analysis if multiplicity is TRUE
  if (multiplicity) {
    primary <- pooled_analysis(df, alpha_sign=alpha_pooled)

    # If primary analysis is not significant, return basic results
    if (!primary$test_result) {
      return(list(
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
        true_HR=true_HR,
        true_coeff=true_coeff
      ))
    }
  }

  # Extract relevant information
  prev1 <- as.numeric(df$p1[[1]])
  prev1_true <- mean(df$treatment == basket_test)
  trial <- df$trial[1]

  # Filter the data for the required subgroups
  df_filtered <- df %>% filter(treatment == basket_test | X_Treat == 0)

  # Fit Cox model with error handling using tryCatch
  result <- tryCatch({
    cox_model <- coxph(Surv(OS, event) ~ X_Treat, data = df_filtered)
    model_summary <- summary(cox_model)

    # Extract coefficient and p-value if the term exists
    term_name <- "X_Treat"
    test_coeff <- model_summary$coefficients[term_name, "coef"]
    pvalue <- model_summary$coefficients[term_name, "Pr(>|z|)"]
    var<-vcov(cox_model)[[1]]

    list(test_coeff = test_coeff, pvalue = pvalue, cox_model = cox_model, variance=var)
  }, error = function(e) {
    # Return NA in case of error
    list(test_coeff = NA, pvalue = NA, cox_model = NULL, variance=NA)
  })

  # Unpack the result
  test_coeff <- result$test_coeff
  pvalue <- result$pvalue
  cox_model <- result$cox_model

  # Determine test result based on the coefficient and p-value
  test_result <- if (!is.na(test_coeff) && test_coeff <= 0) {
    pvalue <- pvalue / 2
    pvalue < alpha_sign
  } else if (!is.na(test_coeff)) {
    pvalue <- 1
    FALSE
  } else {
    NA
  }

  # Return the model if requested, otherwise return results
  if (model) {
    return(cox_model)
  } else {
    return(list(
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
      variance=result$variance,
      true_HR=true_HR,
      true_coeff=true_coeff
    ))
  }
}
