## =============================================================================
## analysis/pooled_analysis.R
##
## Pooled analysis: one Cox model for the overall treatment effect, ignoring
## baskets.
##
##   pooled_analysis()             Cox model OS ~ treatment.
##   pooled_analysis_stratified()  Same, with baseline hazard stratified by basket.
## =============================================================================

pooled_analysis <- function(df, model = FALSE, alpha_sign=0.05) {
  # Extract prior and true proportions, and trial ID
  prev1 <- as.numeric(df$p1[[1]])
  prev1_true <- mean(df$treatment == "T1")
  trial <- df$trial[1]

  # Fit the Cox model using tryCatch for error handling
  result <- tryCatch({
    cox_model <- coxph(Surv(OS, event) ~ X_Treat, data = df)
    model_summary <- summary(cox_model)

    # Extract the coefficient and p-value for X_Treat
    test_coeff <- model_summary$coefficients["X_Treat", "coef"]
    pvalue <- model_summary$coefficients["X_Treat", "Pr(>|z|)"]
    var<-vcov(cox_model)[[1]]

    list(test_coeff = test_coeff, pvalue = pvalue, cox_model = cox_model, variance=var)
  }, error = function(e) {
    # In case of an error, return NA for test_coeff and pvalue
    list(test_coeff = NA, pvalue = NA, cox_model = NULL, variance=NA)
  })

  # Unpack the results
  test_coeff <- result$test_coeff
  pvalue <- result$pvalue
  cox_model <- result$cox_model

  # Determine test result based on the coefficient and p-value
  test_result <- if (!is.na(test_coeff) && test_coeff <= 0) {
    pvalue <- pvalue / 2
    pvalue < alpha_sign
  } else {
    pvalue <- 1
    FALSE
  }

  # true coeff
  mean_hazard_SoC <- mean(df$hazard[df$X_Treat == 0])
  mean_hazard_PDC <- mean(df$hazard[df$X_Treat == 1])
  true_HR<-mean_hazard_PDC/mean_hazard_SoC
  true_coeff<-log(mean_hazard_PDC/mean_hazard_SoC)
  # Return the Cox model if requested, otherwise return results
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
      hazard_Treat = mean_hazard_PDC,
      hazard_Control = mean_hazard_SoC,
      N_events = sum(df$event),
      variance=result$variance,
      true_HR=true_HR,
      true_coeff=true_coeff
    ))
  }
}

pooled_analysis_stratified <- function(df, model = FALSE, alpha_sign = 0.05) {
  # Extract prior and true proportions, and trial ID
  prev1 <- as.numeric(df$p1[[1]])
  prev1_true <- mean(df$treatment == "T1")
  trial <- df$trial[1]

  # Fit the stratified Cox model using tryCatch for error handling
  result <- tryCatch({
    cox_model <- coxph(Surv(OS, event) ~ X_Treat + strata(treatment), data = df)
    model_summary <- summary(cox_model)

    # Extract the coefficient and p-value for X_Treat
    test_coeff <- model_summary$coefficients["X_Treat", "coef"]
    pvalue <- model_summary$coefficients["X_Treat", "Pr(>|z|)"]
    var <- vcov(cox_model)[[1]]

    list(test_coeff = test_coeff, pvalue = pvalue, cox_model = cox_model, variance = var)
  }, error = function(e) {
    # In case of an error, return NA for test_coeff and pvalue
    list(test_coeff = NA, pvalue = NA, cox_model = NULL, variance = NA)
  })

  # Unpack the results
  test_coeff <- result$test_coeff
  pvalue <- result$pvalue
  cox_model <- result$cox_model

  # Determine test result based on the coefficient and p-value
  test_result <- if (!is.na(test_coeff) && test_coeff <= 0) {
    pvalue <- pvalue / 2
    pvalue < alpha_sign
  } else {
    pvalue <- 1
    FALSE
  }

  # Calculate true hazard ratio and coefficient
  mean_hazard_SoC <- mean(df$hazard[df$X_Treat == 0])
  mean_hazard_PDC <- mean(df$hazard[df$X_Treat == 1])
  true_HR <- mean_hazard_PDC / mean_hazard_SoC
  true_coeff <- log(mean_hazard_PDC / mean_hazard_SoC)

  # Return the Cox model if requested, otherwise return results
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
      hazard_Treat = mean_hazard_PDC,
      hazard_Control = mean_hazard_SoC,
      N_events = sum(df$event),
      variance = result$variance,
      true_HR = true_HR,
      true_coeff = true_coeff
    ))
  }
}
