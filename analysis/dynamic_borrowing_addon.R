## =============================================================================
## analysis/dynamic_borrowing_addon.R
##
## Permutation tests for dynamic borrowing (alternative to simulated critical values).
##
##   permutation_db()           Standard permutation test: null distribution of
##                              the DB estimate for one basket from permuted
##                              treatment labels; returns estimate and p-value.
##   permutation_db_2()         Conditional permutation test (permutation = 2).
##   permutation_db_analysis()  Analyse one simulated trial with either test
##                              (permutation = 1 or 2): estimate, true effect,
##                              bias, p-value and test decision.
## =============================================================================

permutation_db <- function(df.OS,
                           num_permutations = 10000,
                           alpha = 0.05,
                           gamma = 1.5,
                           lambda,
                           strata = FALSE,
                           basket_test = "T1",
                           keep_perm = FALSE,
                           stand_lambda=FALSE) {
  n <- dim(df.OS)[1]

  if (df.OS$trial[[1]] == 1) {
    cat(paste0("p1=", df.OS$p1[[1]], "\n"))
  }

  test_result <- safe_dynamic_borrowing(
    df.OS = df.OS,
    gamma = gamma,
    lambda = lambda,
    strata = strata,
    basket_test = basket_test,
    only_theta = FALSE,
    stand_lambda=stand_lambda

  )%>%as.matrix()

  test_coeff <- test_result[[1]]
  if (is.na(test_coeff) == TRUE) {
    test_result[[2]] <- NA
    test_result[[3]] <- NA
  }

  borrowing_coeff_1_var <- names(test_coeff)[2]
  borrowing_coeff_2_var <- names(test_coeff)[3]

  # Initialize vector to store permuted coefficients
  permuted_coefs <- numeric(num_permutations)
  logrank_stats  <- numeric(num_permutations)

  permuted_borrowing_coeff_1 <- numeric(num_permutations)
  permuted_borrowing_coeff_2  <- numeric(num_permutations)
  data <- data.table(df.OS)

  # Step 2: Permutation loop
  for (i in 1:num_permutations) {
    # Permute the response variable by shuffling it
    permuted_data <- data[, X_Treat := sample(X_Treat), by = treatment]
    permuted_result <- safe_dynamic_borrowing(
      df.OS = permuted_data,
      gamma = gamma,
      lambda = lambda,
      strata = strata,
      basket_test = basket_test,
      only_theta = FALSE,
      stand_lambda=stand_lambda
    )#[1]

    permuted_coefs[i] <- permuted_result[1]
    permuted_borrowing_coeff_1[i] <- permuted_result[2]
    permuted_borrowing_coeff_2[i] <- permuted_result[3]
    # logrank test statistic
    if (keep_perm == TRUE) {
      lr_test <- survdiff(
        Surv(OS, event) ~ X_Treat,
        data = permuted_data,
        subset = (treatment == basket_test)
      )
      logrank_stats[i] <- lr_test$chisq
    }
  }

  p_value <- mean(permuted_coefs <= test_coeff, na.rm = TRUE)

  if (keep_perm) {
    lr_test_original <- survdiff(
      Surv(OS, event) ~ X_Treat,
      data = df.OS,
      subset = (treatment == basket_test)
    )
    lr_test_coeff <- lr_test_original$chisq
    lr_test_pvalue <- lr_test_original$pvalue
    return(
      data.frame(
        Hazard_Ratio = test_coeff,
        borrowing_coeff_1_var = borrowing_coeff_1_var,
        borrowing_coeff_2_var = borrowing_coeff_2_var,
        borrowing_coeff_1 = test_result[[2]],
        borrowing_coeff_2 = test_result[[3]],
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = p_value,
        lr_test_coeff = lr_test_coeff,
        lr_test_pvalue = lr_test_pvalue,
        permuted_coefs = I(list(permuted_coefs)),
        logrank_stats = I(list(logrank_stats)),
        permuted_borrowing_coeff_1 = I(list(permuted_borrowing_coeff_1)),
        permuted_borrowing_coeff_2 = I(list(permuted_borrowing_coeff_2))
      )
    )
  } else {
    return(
      data.frame(
        Hazard_Ratio = test_coeff,
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = p_value
      )
    )
  }
}

permutation_db_2 <- function(df.OS,
                             num_permutations = 10000,
                             alpha = 0.05,
                             gamma = 1.5,
                             lambda,
                             strata = FALSE,
                             basket_test = "T1",
                             keep_perm = FALSE,
                             stand_lambda=FALSE) {
  n <- dim(df.OS)[1]

  if (df.OS$trial[[1]] == 1) {
    cat(paste0("p1=", df.OS$p1[[1]], "\n"))
  }

  test_result <- safe_dynamic_borrowing(
    df.OS = df.OS,
    gamma = gamma,
    lambda = lambda,
    strata = strata,
    basket_test = basket_test,
    only_theta = FALSE,
    stand_lambda=stand_lambda
  )%>%as.matrix()

  test_coeff <- test_result[[1]]

  if (is.na(test_coeff) == TRUE) {
    test_result[[2]] <- NA
    test_result[[3]] <- NA
  }

  borrowing_coeff_1_var <- names(test_result)[2]
  borrowing_coeff_2_var <- names(test_result)[3]

  # Initialize vector to store permuted coefficients
  permuted_coefs <- numeric(num_permutations)
  logrank_stats  <- numeric(num_permutations)

  permuted_borrowing_coeff_1 <- numeric(num_permutations)
  permuted_borrowing_coeff_2  <- numeric(num_permutations)
  data <- data.table(df.OS)

  # Step 2: Permutation loop
  for (i in 1:num_permutations) {
    # Permute the response variable by shuffling it
    permuted_data <- data[treatment == basket_test, X_Treat := sample(X_Treat)]
    permuted_result <- safe_dynamic_borrowing(
      df.OS = permuted_data,
      gamma = gamma,
      lambda = lambda,
      strata = strata,
      basket_test = basket_test,
      only_theta = FALSE,
      stand_lambda=stand_lambda
    )#[ ]
    permuted_coefs[i] <- permuted_result[1]
    permuted_borrowing_coeff_1[i] <- permuted_result[2]
    permuted_borrowing_coeff_2[i] <- permuted_result[3]
    # logrank test statistic
    if (keep_perm == TRUE) {
      lr_test <- survdiff(
        Surv(OS, event) ~ X_Treat,
        data = permuted_data,
        subset = (treatment == basket_test)
      )
      logrank_stats[i] <- lr_test$chisq
    }
  }

  p_value <- mean(permuted_coefs <= test_coeff, na.rm = TRUE)

  if (keep_perm) {
    lr_test_original <- survdiff(
      Surv(OS, event) ~ X_Treat,
      data = df.OS,
      subset = (treatment == basket_test)
    )
    lr_test_coeff <- lr_test_original$chisq
    lr_test_pvalue <- lr_test_original$pvalue

    return(
      data.frame(
        Hazard_Ratio = test_coeff,
        borrowing_coeff_1_var = borrowing_coeff_1_var,
        borrowing_coeff_2_var = borrowing_coeff_2_var,
        borrowing_coeff_1 = test_result[[2]],
        borrowing_coeff_2 = test_result[[3]],
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = p_value,
        lr_test_coeff = lr_test_coeff,
        lr_test_pvalue = lr_test_pvalue,
        permuted_coefs = I(list(permuted_coefs)),
        logrank_stats = I(list(logrank_stats)),
        permuted_borrowing_coeff_1 = I(list(permuted_borrowing_coeff_1)),
        permuted_borrowing_coeff_2 = I(list(permuted_borrowing_coeff_2))
      )
    )
  } else {
    return(
      data.frame(
        Hazard_Ratio = test_coeff,
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = p_value
      )
    )
  }
}

permutation_db_analysis <- function(df.OS,
                                    g,
                                    l,
                                    alpha_sign = 0.05,
                                    num_permutations = 1000,
                                    multiplicity = FALSE,
                                    basket_test = "T1",
                                    strata = FALSE,
                                    permutation = 1,
                                    stand_lambda=FALSE) {
  # Perform primary analysis if multiplicity is TRUE
  # true coeff
  # true coeff

  mean_hazard_SoC <- mean(df.OS$hazard[df.OS$X_Treat == 0 &
                                         df.OS$treatment == basket_test], na.rm=TRUE)

  mean_hazard_PDC <- mean(df.OS$hazard[df.OS$X_Treat == 1 &
                                         df.OS$treatment == basket_test])

  true_HR <- mean_hazard_PDC / mean_hazard_SoC
  true_coeff <- log(mean_hazard_PDC / mean_hazard_SoC)

  if (multiplicity) {
    primary <- pooled_analysis(df.OS, alpha_sign = alpha_pooled)

    # If primary analysis is not significant, return basic results
    if (!primary$test_result) {
      return(
        list(
          test_result = primary$test_result,
          test_coeff = primary$test_coeff,
          p1 = primary$p1,
          p1_true = primary$p1_true,
          trial = primary$trial,
          N_Treat = sum(df.OS$X_Treat == 1),
          N_Control = sum(df.OS$X_Treat == 0),
          hazard_Treat = mean(df.OS$hazard[df.OS$X_Treat == 1]),
          hazard_Control = mean(df.OS$hazard[df.OS$X_Treat == 0]),
          N_events = sum(df.OS$event),
          true_HR = true_HR,
          true_coeff = true_coeff,
          primary = primary$test_result
        )
      )
    }
  }

  # Extract relevant information
  prev1 <- as.numeric(df.OS$p1[[1]])
  prev1_true <- mean(df.OS$treatment == basket_test)
  trial <- df.OS$trial[1]

  if (permutation == 2) {
    result <- permutation_db_2(
      df.OS = df.OS,
      gamma = g,
      basket_test = basket_test,
      lambda = l,
      alpha = alpha_sign,
      strata = strata,
      num_permutations = num_permutations,
      stand_lambda = stand_lambda
    )
  } else {
    result <- permutation_db(
      df.OS = df.OS,
      gamma = g,
      basket_test = basket_test,
      lambda = l,
      alpha = alpha_sign,
      strata = strata,
      num_permutations = num_permutations,
      stand_lambda = stand_lambda
    )
  }

  # If the result from dynamic borrowing is NA, set test result to NA
  test_coeff <- result$Hazard_Ratio

  test_result_permutation <- result$P_Value < alpha_sign

  # Return the analysis results as a list
  return(
    list(
      test_result = test_result_permutation,
      test_coeff = test_coeff,
      p_Value = result$P_Value,
      p1 = prev1,
      p1_true = prev1_true,
      trial = trial,
      N_Treat = sum(df.OS$X_Treat == 1),
      N_Control = sum(df.OS$X_Treat == 0),
      hazard_Treat = mean(df.OS$hazard[df.OS$X_Treat == 1]),
      hazard_Control = mean(df.OS$hazard[df.OS$X_Treat == 0]),
      N_events = sum(df.OS$event),
      variance = NA,
      true_HR = true_HR,
      true_coeff = true_coeff
    )
  )
}
