## =============================================================================
## simulation/run_individual_analysis_paper_cv.R
##
## Case study: one illustrative basket trial per setting (partial alternative,
## with and without prognostic differences), analysed with all methods.
## DB p-values are based on permutation tests; DB critical values for the
## illustration are simulated and cached in results/individual_analysis/cv_reference/.
##
## Usage:  Rscript simulation/run_individual_analysis_paper_cv.R
## Output: results/individual_analysis/ (descriptives, model results, LaTeX tables, KM plots)
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("analysis/pooled_analysis.R")
source("analysis/separate_analysis.R")

source("utils/helper_functions.R")
source("utils/__init__.R")

# Output folder and data-generating setting for this part of the case study
output_dir <- "results/individual_analysis"
input_file<-"config/input_simulation_analysis_2a_heterog.R"
source(input_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, basename(input_file)), overwrite = TRUE)  # keep a copy of the settings with the results

output_dir_spec<-paste(output_dir, str_remove(str_remove(input_file, "config/input_simulation_"), "\\.R"), sep="/")
numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)

set.seed(90)
equal<-c(1/3, 1/3, 1/3)
slight_skewed<-c(0.2, 0.4, 0.4)
skewed<-c(0.1, 0.45, 0.45)

cat(d)

N<-240

bts_max <- simulate_single_trial_basket(
  trial = 1,
  h0 = h0,
  N = N,
  threshold = threshold,
  stopfull = TRUE,
  probabilities = equal,
  treatments = c("T1", "T2", "T3"),
  beta_B = beta_subgroups,
  delta = d,
  beta_Treat = beta_Treat,
  RR = 5 / monthfrac,
  recruitment = "max"
)

bts_max_skewed <- simulate_single_trial_basket(
  trial = 1,
  h0 = h0,
  N = N,
  threshold = threshold,
  stopfull = TRUE,
  probabilities = skewed,
  treatments = c("T1", "T2", "T3"),
  beta_B = beta_subgroups,
  delta = d,
  beta_Treat = beta_Treat,
  RR = 5 / monthfrac,
  recruitment = "max"
)

## ----------------------------------------------------------------------------
## 1. Descriptives: arm sizes, events, median OS — one row per basket x arm,
##    one column per prevalence setting. Goes above the analysis results.
## ----------------------------------------------------------------------------

describe_dataset <- function(data, monthfrac) {
  data <- data %>%
    dplyr::mutate(
      arm        = factor(X_Treat, levels = c(0, 1), labels = c("SoC", "PDC")),
      OS_months  = OS / monthfrac
    )

  counts <- data %>%
    dplyr::group_by(treatment, arm) %>%
    dplyr::summarise(n = dplyr::n(), events = sum(event), .groups = "drop")

  medians <- data %>%
    dplyr::group_by(treatment) %>%
    dplyr::group_modify(~ {
      sf <- summary(survfit(Surv(OS_months, event) ~ arm, data = .x))$table
      tibble::tibble(
        arm          = sub("^arm=", "", rownames(sf)),
        median_os    = sf[, "median"],
        median_lower = sf[, "0.95LCL"],
        median_upper = sf[, "0.95UCL"]
      )
    }) %>%
    dplyr::ungroup()

  dplyr::left_join(counts, medians, by = c("treatment", "arm")) %>%
    dplyr::rename(basket = treatment) %>%
    dplyr::mutate(
      median_display = ifelse(
        is.na(median_os), "NR",
        sprintf("%.1f (%.1f-%s)", median_os, median_lower,
                ifelse(is.na(median_upper), "NR", sprintf("%.1f", median_upper)))
      )
    )
}

descriptives <- dplyr::bind_rows(
  describe_dataset(bts_max,        monthfrac) %>% dplyr::mutate(prev = "Equal Prevalence"),
  describe_dataset(bts_max_skewed, monthfrac) %>% dplyr::mutate(prev = "Skewed Prevalence")
) %>%
  dplyr::mutate(
    basket = factor(basket, levels = c("T1", "T2", "T3"), labels = c("B1", "B2", "B3"))
  ) %>%
  dplyr::arrange(prev, basket, arm)

descriptives_wide <- descriptives %>%
  dplyr::mutate(cell = sprintf("N=%d (%d events), median %s mo", n, events, median_display)) %>%
  dplyr::select(basket, arm, prev, cell) %>%
  tidyr::pivot_wider(names_from = prev, values_from = cell)

descriptives_wide

## ----------------------------------------------------------------------------
## 2. Analysis methods — report the COEFFICIENT (log HR) + p-value, not HR
## ----------------------------------------------------------------------------

## Standard Cox models (Individual, Shared Control, Pooled): coef is already
## on the log(HR) scale — the old script computed `hr <- exp(coef)` but never
## actually used it, so dropping that line changes nothing structurally, just
## removes the temptation to report it downstream.
summary_cox_model <- function(cox_model) {
  cox_summary <- summary(cox_model)
  coef  <- cox_summary$coefficients[, "coef"]
  p_two <- cox_summary$coefficients[, "Pr(>|z|)"]
  p_one <- if (coef < 0) p_two / 2 else 1 - p_two / 2   # one-sided, H_a: theta_k < 0
  data.frame(coeff = round(coef, 3), P_Value = round(p_one, 3))
}

## DB via permutation test — matches the manuscript's Table 3 footnote
## ("For dynamic borrowing methods, p-values are based on permutation tests")
permutation_db <- function(data, num_permutations = 2000, gamma = 1.5, lambda_db = lambda_2,
                           basket_test = "T1", strata = FALSE, stand_lambda = TRUE) {
  test_coeff <- dynamic_borrowing(df.OS = data, gamma = gamma, lambda_db = lambda_db,
                                  strata = strata, basket_test = basket_test,
                                  stand_lambda = stand_lambda)[1]
  if (is.na(test_coeff)) stop("Predictor coefficient not available in model output.")

  permuted_data <- data.table::data.table(data)
  permuted_coefs <- future_map_dbl(1:num_permutations, ~ {
    permuted_data[, X_Treat := sample(X_Treat), by = treatment]
    dynamic_borrowing(df.OS = permuted_data, gamma = gamma, lambda_db = lambda_db,
                      strata = strata, basket_test = basket_test,
                      stand_lambda = stand_lambda)[1]
  }, .options = furrr_options(seed = TRUE))

  data.frame(coeff = round(test_coeff, 3), P_Value = round(mean(permuted_coefs <= test_coeff), 3))
}

## ----------------------------------------------------------------------------
## DB via simulation-based critical values (as in the simulation study)
## Reference distribution: theta_tilde under the global null (no prognostic or
## intervention effects), same design, prevalence, N, gamma, lambda and lambda
## standardisation as the main simulations. Results are cached as .rds.
## p-value = share of null estimates <= observed estimate, so p <= alpha is the
## same decision as theta_obs <= critical value.
## ----------------------------------------------------------------------------
Sim_cv_case  <- 20000   # global-null trials per prevalence x baseline hazard
cv_cache_dir <- "results/individual_analysis/cv_reference"

cv_reference_db <- function(prob, prev_label, strata, lambda_db = lambda_2,
                            Sim = Sim_cv_case, seed = 2026) {
  if (!dir.exists(cv_cache_dir)) dir.create(cv_cache_dir, recursive = TRUE)
  cache_file <- file.path(cv_cache_dir, sprintf(
    "null_coeff_%s_strata_%s_lambda_%s_Sim_%d.rds",
    gsub(" ", "_", tolower(prev_label)), strata, signif(lambda_db, 4), Sim))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  ## own seed, so the RNG stream of the rest of the script is unchanged
  ref <- withr::with_seed(seed, dynamic_borrowing.cv(
    probabilities = prob, N = N, Sim = Sim, alpha_sign = 0.05, h0 = h0,
    lambda_cv = lambda_db, gamma = gamma, save_data = TRUE,
    threshold = threshold, design = "basket", strata = strata,
    stand_lambda = TRUE, monthfrac = monthfrac
  ))$coeff_list

  null_coeffs <- data.frame(
    T1 = ref$non_strata.T1.test_coeff,
    T2 = ref$non_strata.T2.test_coeff,
    T3 = ref$non_strata.T3.test_coeff
  )
  saveRDS(null_coeffs, cache_file)
  null_coeffs
}

get_null_ref <- function(prob, prev_label) {
  list(`FALSE` = cv_reference_db(prob, prev_label, strata = FALSE),
       `TRUE`  = cv_reference_db(prob, prev_label, strata = TRUE))
}

cv_db <- function(data, null_coeffs, lambda_db = lambda_2, gamma = 1.5,
                  basket_test = "T1", strata = FALSE, alpha = 0.05) {
  test_coeff <- dynamic_borrowing(df.OS = data, gamma = gamma, lambda_db = lambda_db,
                                  strata = strata, basket_test = basket_test,
                                  stand_lambda = TRUE)[1]
  if (is.na(test_coeff)) stop("Predictor coefficient not available in model output.")
  null_coeffs <- null_coeffs[!is.na(null_coeffs)]
  data.frame(coeff      = round(test_coeff, 3),
             P_Value    = round(mean(null_coeffs <= test_coeff), 3),
             Crit_Value = round(unname(quantile(null_coeffs, probs = alpha)), 3))
}

cvlist_bts <- readRDS(file = "results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5.rds")
colnames(cvlist_bts)[5:7]<-c("prevalence_p1", "prevalence_p2", "prevalence_p3")
cv_skewed<-cvlist_bts%>%filter(prevalence_p1==0.1)
cv_equal<-cvlist_bts%>%filter(prevalence_p1==1/3)

## ----------------------------------------------------------------------------
## 3. Loop over baskets x prevalence, one row per Analysis method
## ----------------------------------------------------------------------------

run_basket_methods <- function(data, prev_label, basket_label, basket_test, null_ref) {
  db_rows <- function(strata, label) {
    dplyr::bind_rows(
      cbind(cv_db(data, null_coeffs = null_ref[[as.character(strata)]][[basket_test]],
                  lambda_db = lambda_2, strata = strata, basket_test = basket_test),
            Analysis = label, Inference = "Critical value"),
      cbind(permutation_db(data, lambda_db = lambda_2, strata = strata, basket_test = basket_test),
            Analysis = label, Inference = "Standard permutation")
    )
  }
  dplyr::bind_rows(
    cbind(summary_cox_model(strat_analysis(data, model = TRUE, basket_test = basket_test)),
          Analysis = "Individual", Inference = NA_character_),
    cbind(summary_cox_model(filt_all_cont_analysis(data, model = TRUE, basket_test = basket_test)),
          Analysis = "Shared Control", Inference = NA_character_),
    db_rows(FALSE, "DB (common baseline)"),
    db_rows(TRUE,  "DB (stratified baseline)")
  ) %>%
    dplyr::mutate(prev = prev_label, basket = basket_label)
}

baskets <- c("T1" = "B1", "T2" = "B2", "T3" = "B3")

## global-null reference distributions (computed once, then read from cache)
null_ref_equal  <- get_null_ref(equal,  "Equal Prevalence")
null_ref_skewed <- get_null_ref(skewed, "Skewed Prevalence")

results_by_basket <- purrr::imap_dfr(baskets, function(basket_label, basket_test) {
  dplyr::bind_rows(
    run_basket_methods(bts_max,        "Equal Prevalence",  basket_label, basket_test, null_ref_equal),
    run_basket_methods(bts_max_skewed, "Skewed Prevalence", basket_label, basket_test, null_ref_skewed)
  )
})

pooled_row <- dplyr::bind_rows(
  cbind(summary_cox_model(pooled_analysis(bts_max, model = TRUE)),
        Analysis = "Pooled*", prev = "Equal Prevalence"),
  cbind(summary_cox_model(pooled_analysis(bts_max_skewed, model = TRUE)),
        Analysis = "Pooled*", prev = "Skewed Prevalence")
)

## ----------------------------------------------------------------------------
## 4. Wide table for the paper: rows = Analysis, columns = basket x prevalence
## ----------------------------------------------------------------------------

results_by_basket$Analysis <- factor(
  results_by_basket$Analysis,
  levels = c("Individual", "Shared Control", "DB (common baseline)", "DB (stratified baseline)")
)

table_wide <- results_by_basket %>%
  dplyr::mutate(cell = paste0(coeff, ", ", ifelse(P_Value == 0, "<0.001", P_Value))) %>%
  dplyr::select(Analysis, Inference, basket, prev, cell) %>%
  tidyr::pivot_wider(names_from = c(basket, prev), values_from = cell) %>%
  dplyr::arrange(Analysis, Inference)

## ==============================================================================
## Case study table: descriptives + analysis results, one combined LaTeX table
## ==============================================================================

bold_if_sig <- function(p, alpha = 0.05) {
  p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  ifelse(p < alpha, paste0("\\textbf{", p_str, "}"), p_str)
}

## ------------------------------------------------------------------------------
## 1. Descriptives: N per arm, median OS per arm, true coefficient per basket
## ------------------------------------------------------------------------------

get_n_by_arm <- function(data) {
  data %>%
    dplyr::mutate(arm = factor(X_Treat, levels = c(1, 0), labels = c("Intervention", "Control"))) %>%
    dplyr::count(treatment, arm) %>%
    tidyr::pivot_wider(names_from = treatment, values_from = n) %>%
    dplyr::rename(B1 = T1, B2 = T2, B3 = T3)
}

get_median_os_by_arm <- function(data, monthfrac) {
  data %>%
    dplyr::mutate(
      arm       = factor(X_Treat, levels = c(1, 0), labels = c("Intervention", "Control")),
      OS_months = OS / monthfrac
    ) %>%
    dplyr::group_by(treatment) %>%
    dplyr::group_modify(~ {
      sf <- summary(survfit(Surv(OS_months, event) ~ arm, data = .x))$table
      tibble::tibble(
        arm    = sub("^arm=", "", rownames(sf)),
        median = sf[, "median"],
        lower  = sf[, "0.95LCL"],
        upper  = sf[, "0.95UCL"]
      )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      cell = ifelse(is.na(median), "NR",
                    sprintf("%.1f (%.1f-%s)", median, lower,
                            ifelse(is.na(upper), "NR", sprintf("%.1f", upper))))
    ) %>%
    dplyr::select(treatment, arm, cell) %>%
    tidyr::pivot_wider(names_from = treatment, values_from = cell) %>%
    dplyr::rename(B1 = T1, B2 = T2, B3 = T3)
}

## True basket-specific coefficient theta_i = beta1 + beta3_i (manuscript Sec 3/4.2).
## EDIT: point these at whatever your config actually names the DGM parameters
## (here beta_Treat = beta1, beta_subgroups = beta3 vector length 3, matching
## the arguments passed into simulate_single_trial_basket() in your script)
true_coeff <- beta_Treat + d   # length-3 vector, order B1,B2,B3
names(true_coeff) <- c("B1", "B2", "B3")

## ------------------------------------------------------------------------------
## 2. Assemble descriptives rows (same structure for equal + skewed prevalence)
## ------------------------------------------------------------------------------

n_equal   <- get_n_by_arm(bts_max)
n_skewed  <- get_n_by_arm(bts_max_skewed)
med_equal <- get_median_os_by_arm(bts_max, monthfrac)
med_skewed<- get_median_os_by_arm(bts_max_skewed, monthfrac)

row_n_intervention <- c(n_equal[n_equal$arm == "Intervention", c("B1","B2","B3")],
                        n_skewed[n_skewed$arm == "Intervention", c("B1","B2","B3")])
row_n_control      <- c(n_equal[n_equal$arm == "Control", c("B1","B2","B3")],
                        n_skewed[n_skewed$arm == "Control", c("B1","B2","B3")])
row_med_intervention <- c(med_equal[med_equal$arm == "Intervention", c("B1","B2","B3")],
                          med_skewed[med_skewed$arm == "Intervention", c("B1","B2","B3")])
row_med_control      <- c(med_equal[med_equal$arm == "Control", c("B1","B2","B3")],
                          med_skewed[med_skewed$arm == "Control", c("B1","B2","B3")])
row_true_coeff <- c(round(true_coeff, 2), round(true_coeff, 2))  # same DGM both prevalence settings

## ------------------------------------------------------------------------------
## 3. Analysis-method rows: coeff, bolded p-value (reuses results_by_basket /
##    pooled_row from the previous revision)
## ------------------------------------------------------------------------------

db_methods       <- c("DB (common baseline)", "DB (stratified baseline)")
inference_levels <- c("Critical value", "Standard permutation")

analysis_rows <- dplyr::bind_rows(
  ## Individual, Shared Control: "coeff (p)"
  results_by_basket %>%
    dplyr::filter(!Analysis %in% db_methods) %>%
    dplyr::mutate(row = as.character(Analysis), order = as.integer(Analysis) * 10,
                  cell = paste0(coeff, " (", bold_if_sig(P_Value), ")")),
  ## DB: estimate only (identical for both procedures)
  results_by_basket %>%
    dplyr::filter(Analysis %in% db_methods, Inference == inference_levels[1]) %>%
    dplyr::mutate(row = as.character(Analysis), order = as.integer(Analysis) * 10,
                  cell = as.character(coeff)),
  ## DB: one sub-row per inference procedure with the p-value
  results_by_basket %>%
    dplyr::filter(Analysis %in% db_methods) %>%
    dplyr::mutate(row   = paste0("\\hspace{1em}", Inference),
                  order = as.integer(Analysis) * 10 + match(Inference, inference_levels),
                  cell  = paste0("(", bold_if_sig(P_Value), ")"))
)

analysis_wide <- analysis_rows %>%
  dplyr::select(order, row, basket, prev, cell) %>%
  tidyr::pivot_wider(names_from = c(prev, basket), values_from = cell) %>%
  dplyr::arrange(order) %>%
  dplyr::select(-order) %>%
  dplyr::rename(Analysis = row)

## reorder columns explicitly: Equal(B1,B2,B3), Skewed(B1,B2,B3)
col_order <- c("Equal Prevalence_B1", "Equal Prevalence_B2", "Equal Prevalence_B3",
               "Skewed Prevalence_B1", "Skewed Prevalence_B2", "Skewed Prevalence_B3")
analysis_wide <- analysis_wide %>% dplyr::select(Analysis, dplyr::all_of(col_order))

pooled_cell_equal  <- pooled_row %>% dplyr::filter(prev == "Equal Prevalence")  %>%
  dplyr::mutate(cell = paste0(coeff, " (", bold_if_sig(P_Value), ")")) %>% dplyr::pull(cell)
pooled_cell_skewed <- pooled_row %>% dplyr::filter(prev == "Skewed Prevalence") %>%
  dplyr::mutate(cell = paste0(coeff, " (", bold_if_sig(P_Value), ")"))  %>% dplyr::pull(cell)

## ------------------------------------------------------------------------------
## 4. Write the LaTeX table
## ------------------------------------------------------------------------------

file_path <- paste0(output_dir_spec, "_case_study_table.txt")
sink(file_path)

cat("\\begin{table}[]\n")
cat("\\begin{tabular}{lcllcll}\n")
cat("\\hline\n")
cat(" & \\multicolumn{3}{c}{Equal prevalence} & \\multicolumn{3}{c}{Skewed prevalence} \\\\ \\cline{2-7}\n")
cat("Analysis Method & B1 & \\multicolumn{1}{c}{B2} & \\multicolumn{1}{c}{B3} & B1 & \\multicolumn{1}{c}{B2} & \\multicolumn{1}{c}{B3} \\\\\n")

## -- Descriptives block --
cat("N &  &  &  &  &  &  \\\\\n")
cat("Intervention & ", paste(row_n_intervention, collapse = " & "), " \\\\\n", sep = "")
cat("Control & ",      paste(row_n_control,      collapse = " & "), " \\\\\n", sep = "")
cat("Median OS &  &  &  &  &  &  \\\\\n")
cat("Intervention & ", paste(row_med_intervention, collapse = " & "), " \\\\\n", sep = "")
cat("Control & ",      paste(row_med_control,      collapse = " & "), " \\\\\n", sep = "")
cat("True coefficient & ", paste(row_true_coeff, collapse = " & "), " \\\\ \\cline{1-1}\n", sep = "")

## -- Basket-specific analyses --
cat("\\textit{Basket-specific analyses} &  & \\multicolumn{1}{c}{} & \\multicolumn{1}{c}{} &  & \\multicolumn{1}{c}{} & \\multicolumn{1}{c}{} \\\\\n")

for (i in seq_len(nrow(analysis_wide))) {
  row <- analysis_wide[i, ]
  label <- as.character(row$Analysis)
  vals  <- as.character(unlist(row[-1]))
  cat(label, " & \\multicolumn{1}{c}{", vals[1], "} & \\multicolumn{1}{c}{", vals[2], "} & \\multicolumn{1}{c}{", vals[3],
      "} & \\multicolumn{1}{c}{", vals[4], "} & \\multicolumn{1}{c}{", vals[5], "} & \\multicolumn{1}{c}{", vals[6],
      "} \\\\\n", sep = "")
}
cat("\\hline\n")

## -- Overall analysis (pooled) --
cat("\\multicolumn{7}{l}{\\textit{Overall analysis}} \\\\\n")
cat("Pooled* & \\multicolumn{3}{c}{", pooled_cell_equal, "} & \\multicolumn{3}{c}{", pooled_cell_skewed,
    "} \\\\ \\hline\n", sep = "")

cat("\\end{tabular}\n")
cat("\\end{table}\n")
sink()

###############################################################################
### Kaplan Meier Curves
###############################################################################

all_data<-rbind(cbind(bts_max, design="Basket", prev="Equal Prevalence"),
                cbind(bts_max_skewed, design="Basket", prev="Skewed Prevalence"))

all_data$design<-factor(all_data$design, levels=c("RCT", "Basket"), labels=c("RCT Design", "Basket Design"))

arm_plot<-survfit2(Surv(OS/monthfrac, event) ~ X_Treat, data = all_data) %>%
  ggsurvplot_facet(facet.by=c("prev", "design"), data=all_data, short.panel.labs = TRUE, size=0.5, xlim=c(0,72)) +
  labs(
    x = "Months",
    y = "Overall survival probability",
    color="Arm:",
  )+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_color_manual(values =c("#D6604D", "#2166AC"),
                     labels=c("SoC", "PDC"))+
  scale_x_continuous(breaks=seq(0, 72, 12))+
  theme(
    legend.spacing.y = unit(0, "cm"),
    legend.position  = "bottom",
    legend.box.just  = "center",
    legend.spacing.x = unit(1, "cm"),
    legend.key.height = unit(0, "cm"),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6)
  )+
  guides(
    color = guide_legend(order=2,  keywidth = unit(0.5, "cm"), override.aes = list(shape = NA, linewidth = 0.5))
  )+
  facet_wrap(~treatment)

all_data$interaction_var <- interaction(all_data$X_Treat, all_data$treatment)

interaction_plot<-survfit2(Surv(OS/monthfrac, event)  ~ interaction_var, data = all_data) %>%
  ggsurvplot_facet(facet.by=c("prev", "design"), data=all_data, short.panel.labs = TRUE, size=0.5, color = "interaction_var") +
  labs(
    x = "Months",
    y = "Overall survival probability",
    color="Arm:",
  )+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_color_manual(values = c("goldenrod3", "gold", "mediumblue", "deepskyblue", "maroon3", "orchid1"),
                     labels=c("SoC - T1", "PDC - T1", "SoC - T2", "PDC - T2", "SoC - T3", "PDC - T3"))+
  scale_x_continuous(breaks=seq(0, max(all_data$OS/monthfrac+1), 12))+
  theme(
    legend.spacing.y = unit(0, "cm"),
    legend.position  = "bottom",
    legend.box.just  = "center",
    legend.spacing.x = unit(1, "cm"),
    legend.key.height = unit(0, "cm"),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6)
  )+
  guides(
    color = guide_legend(nrow = 2, order=2,  keywidth = unit(0.5, "cm"), override.aes = list(shape = NA, linewidth = 0.5))
  )

interaction_plot

## ----------------------------------------------------------------------------
## equal prognostic
## ----------------------------------------------------------------------------

# Output folder and data-generating setting for this part of the case study
output_dir <- "results/individual_analysis"
input_file<-"config/input_simulation_analysis_2a.R"
source(input_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, basename(input_file)), overwrite = TRUE)  # keep a copy of the settings with the results

output_dir_spec<-paste(output_dir, str_remove(str_remove(input_file, "config/input_simulation_"), "\\.R"), sep="/")
numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)

set.seed(76)
equal<-c(1/3, 1/3, 1/3)
slight_skewed<-c(0.2, 0.4, 0.4)
skewed<-c(0.1, 0.45, 0.45)

cat(d)

N<-240
bts_max <- simulate_single_trial_basket(
  trial = 1,
  h0 = h0,
  N = N,
  threshold = threshold,
  stopfull = TRUE,
  probabilities = equal,
  treatments = c("T1", "T2", "T3"),
  beta_B = beta_subgroups,
  delta = d,
  beta_Treat = beta_Treat,
  RR = 5 / monthfrac,
  recruitment = "max"
)

bts_max_skewed <- simulate_single_trial_basket(
  trial = 1,
  h0 = h0,
  N = N,
  threshold = threshold,
  stopfull = TRUE,
  probabilities = skewed,
  treatments = c("T1", "T2", "T3"),
  beta_B = beta_subgroups,
  delta = d,
  beta_Treat = beta_Treat,
  RR = 5 / monthfrac,
  recruitment = "max"
)

## ----------------------------------------------------------------------------
## 1. Descriptives: arm sizes, events, median OS — one row per basket x arm,
##    one column per prevalence setting. Goes above the analysis results.
## ----------------------------------------------------------------------------

descriptives <- dplyr::bind_rows(
  describe_dataset(bts_max,        monthfrac) %>% dplyr::mutate(prev = "Equal Prevalence"),
  describe_dataset(bts_max_skewed, monthfrac) %>% dplyr::mutate(prev = "Skewed Prevalence")
) %>%
  dplyr::mutate(
    basket = factor(basket, levels = c("T1", "T2", "T3"), labels = c("B1", "B2", "B3"))
  ) %>%
  dplyr::arrange(prev, basket, arm)

descriptives_wide <- descriptives %>%
  dplyr::mutate(cell = sprintf("N=%d (%d events), median %s mo", n, events, median_display)) %>%
  dplyr::select(basket, arm, prev, cell) %>%
  tidyr::pivot_wider(names_from = prev, values_from = cell)

descriptives_wide

## ----------------------------------------------------------------------------
## 2. Loop over baskets x prevalence, one row per Analysis method (functions defined in part 1)
## ----------------------------------------------------------------------------

baskets <- c("T1" = "B1", "T2" = "B2", "T3" = "B3")

## global-null reference distributions (computed once, then read from cache)
null_ref_equal  <- get_null_ref(equal,  "Equal Prevalence")
null_ref_skewed <- get_null_ref(skewed, "Skewed Prevalence")

results_by_basket <- purrr::imap_dfr(baskets, function(basket_label, basket_test) {
  dplyr::bind_rows(
    run_basket_methods(bts_max,        "Equal Prevalence",  basket_label, basket_test, null_ref_equal),
    run_basket_methods(bts_max_skewed, "Skewed Prevalence", basket_label, basket_test, null_ref_skewed)
  )
})

pooled_row <- dplyr::bind_rows(
  cbind(summary_cox_model(pooled_analysis(bts_max, model = TRUE)),
        Analysis = "Pooled*", prev = "Equal Prevalence"),
  cbind(summary_cox_model(pooled_analysis(bts_max_skewed, model = TRUE)),
        Analysis = "Pooled*", prev = "Skewed Prevalence")
)

## ----------------------------------------------------------------------------
## 3. Wide table for the paper: rows = Analysis, columns = basket x prevalence
## ----------------------------------------------------------------------------

results_by_basket$Analysis <- factor(
  results_by_basket$Analysis,
  levels = c("Individual", "Shared Control", "DB (common baseline)", "DB (stratified baseline)")
)

table_wide <- results_by_basket %>%
  dplyr::mutate(cell = paste0(coeff, ", ", ifelse(P_Value == 0, "<0.001", P_Value))) %>%
  dplyr::select(Analysis, Inference, basket, prev, cell) %>%
  tidyr::pivot_wider(names_from = c(basket, prev), values_from = cell) %>%
  dplyr::arrange(Analysis, Inference)

## ==============================================================================
## Case study table: descriptives + analysis results, one combined LaTeX table
## ==============================================================================

## ------------------------------------------------------------------------------
## 1. Descriptives: N per arm, median OS per arm, true coefficient per basket
## ------------------------------------------------------------------------------

## True basket-specific coefficient theta_i = beta1 + beta3_i (manuscript Sec 3/4.2).
## EDIT: point these at whatever your config actually names the DGM parameters
## (here beta_Treat = beta1, beta_subgroups = beta3 vector length 3, matching
## the arguments passed into simulate_single_trial_basket() in your script)
true_coeff <- beta_Treat + d   # length-3 vector, order B1,B2,B3
names(true_coeff) <- c("B1", "B2", "B3")

## ------------------------------------------------------------------------------
## 2. Assemble descriptives rows (same structure for equal + skewed prevalence)
## ------------------------------------------------------------------------------

n_equal   <- get_n_by_arm(bts_max)
n_skewed  <- get_n_by_arm(bts_max_skewed)
med_equal <- get_median_os_by_arm(bts_max, monthfrac)
med_skewed<- get_median_os_by_arm(bts_max_skewed, monthfrac)

row_n_intervention <- c(n_equal[n_equal$arm == "Intervention", c("B1","B2","B3")],
                        n_skewed[n_skewed$arm == "Intervention", c("B1","B2","B3")])
row_n_control      <- c(n_equal[n_equal$arm == "Control", c("B1","B2","B3")],
                        n_skewed[n_skewed$arm == "Control", c("B1","B2","B3")])
row_med_intervention <- c(med_equal[med_equal$arm == "Intervention", c("B1","B2","B3")],
                          med_skewed[med_skewed$arm == "Intervention", c("B1","B2","B3")])
row_med_control      <- c(med_equal[med_equal$arm == "Control", c("B1","B2","B3")],
                          med_skewed[med_skewed$arm == "Control", c("B1","B2","B3")])
row_true_coeff <- c(round(true_coeff, 2), round(true_coeff, 2))  # same DGM both prevalence settings

## ------------------------------------------------------------------------------
## 3. Analysis-method rows: coeff, bolded p-value (reuses results_by_basket /
##    pooled_row from the previous revision)
## ------------------------------------------------------------------------------

db_methods       <- c("DB (common baseline)", "DB (stratified baseline)")
inference_levels <- c("Critical value", "Standard permutation")

analysis_rows <- dplyr::bind_rows(
  ## Individual, Shared Control: "coeff (p)"
  results_by_basket %>%
    dplyr::filter(!Analysis %in% db_methods) %>%
    dplyr::mutate(row = as.character(Analysis), order = as.integer(Analysis) * 10,
                  cell = paste0(coeff, " (", bold_if_sig(P_Value), ")")),
  ## DB: estimate only (identical for both procedures)
  results_by_basket %>%
    dplyr::filter(Analysis %in% db_methods, Inference == inference_levels[1]) %>%
    dplyr::mutate(row = as.character(Analysis), order = as.integer(Analysis) * 10,
                  cell = as.character(coeff)),
  ## DB: one sub-row per inference procedure with the p-value
  results_by_basket %>%
    dplyr::filter(Analysis %in% db_methods) %>%
    dplyr::mutate(row   = paste0("\\hspace{1em}", Inference),
                  order = as.integer(Analysis) * 10 + match(Inference, inference_levels),
                  cell  = paste0("(", bold_if_sig(P_Value), ")"))
)

analysis_wide <- analysis_rows %>%
  dplyr::select(order, row, basket, prev, cell) %>%
  tidyr::pivot_wider(names_from = c(prev, basket), values_from = cell) %>%
  dplyr::arrange(order) %>%
  dplyr::select(-order) %>%
  dplyr::rename(Analysis = row)

## reorder columns explicitly: Equal(B1,B2,B3), Skewed(B1,B2,B3)
col_order <- c("Equal Prevalence_B1", "Equal Prevalence_B2", "Equal Prevalence_B3",
               "Skewed Prevalence_B1", "Skewed Prevalence_B2", "Skewed Prevalence_B3")
analysis_wide <- analysis_wide %>% dplyr::select(Analysis, dplyr::all_of(col_order))

pooled_cell_equal  <- pooled_row %>% dplyr::filter(prev == "Equal Prevalence")  %>%
  dplyr::mutate(cell = paste0(coeff, " (", bold_if_sig(P_Value), ")")) %>% dplyr::pull(cell)
pooled_cell_skewed <- pooled_row %>% dplyr::filter(prev == "Skewed Prevalence") %>%
  dplyr::mutate(cell = paste0(coeff, " (", bold_if_sig(P_Value), ")"))  %>% dplyr::pull(cell)

## ------------------------------------------------------------------------------
## 4. Write the LaTeX table
## ------------------------------------------------------------------------------

file_path <- paste0(output_dir_spec, "_case_study_table.txt")
sink(file_path)

cat("\\begin{table}[]\n")
cat("\\begin{tabular}{lcllcll}\n")
cat("\\hline\n")
cat(" & \\multicolumn{3}{c}{Equal prevalence} & \\multicolumn{3}{c}{Skewed prevalence} \\\\ \\cline{2-7}\n")
cat("Analysis Method & B1 & \\multicolumn{1}{c}{B2} & \\multicolumn{1}{c}{B3} & B1 & \\multicolumn{1}{c}{B2} & \\multicolumn{1}{c}{B3} \\\\\n")

## -- Descriptives block --
cat("N &  &  &  &  &  &  \\\\\n")
cat("Intervention & ", paste(row_n_intervention, collapse = " & "), " \\\\\n", sep = "")
cat("Control & ",      paste(row_n_control,      collapse = " & "), " \\\\\n", sep = "")
cat("Median OS &  &  &  &  &  &  \\\\\n")
cat("Intervention & ", paste(row_med_intervention, collapse = " & "), " \\\\\n", sep = "")
cat("Control & ",      paste(row_med_control,      collapse = " & "), " \\\\\n", sep = "")
cat("True coefficient & ", paste(row_true_coeff, collapse = " & "), " \\\\ \\cline{1-1}\n", sep = "")

## -- Basket-specific analyses --
cat("\\textit{Basket-specific analyses} &  & \\multicolumn{1}{c}{} & \\multicolumn{1}{c}{} &  & \\multicolumn{1}{c}{} & \\multicolumn{1}{c}{} \\\\\n")

for (i in seq_len(nrow(analysis_wide))) {
  row <- analysis_wide[i, ]
  label <- as.character(row$Analysis)
  vals  <- as.character(unlist(row[-1]))
  cat(label, " & \\multicolumn{1}{c}{", vals[1], "} & \\multicolumn{1}{c}{", vals[2], "} & \\multicolumn{1}{c}{", vals[3],
      "} & \\multicolumn{1}{c}{", vals[4], "} & \\multicolumn{1}{c}{", vals[5], "} & \\multicolumn{1}{c}{", vals[6],
      "} \\\\\n", sep = "")
}
cat("\\hline\n")

## -- Overall analysis (pooled) --
cat("\\multicolumn{7}{l}{\\textit{Overall analysis}} \\\\\n")
cat("Pooled* & \\multicolumn{3}{c}{", pooled_cell_equal, "} & \\multicolumn{3}{c}{", pooled_cell_skewed,
    "} \\\\ \\hline\n", sep = "")

cat("\\end{tabular}\n")
cat("\\end{table}\n")
sink()

###############################################################################
### Kaplan Meier Curves
###############################################################################

all_data<-rbind(cbind(bts_max, design="Basket", prev="Equal Prevalence"),
                cbind(bts_max_skewed, design="Basket", prev="Skewed Prevalence"))

all_data$design<-factor(all_data$design, levels=c("RCT", "Basket"), labels=c("RCT Design", "Basket Design"))

arm_plot<-survfit2(Surv(OS/monthfrac, event) ~ X_Treat, data = all_data) %>%
  ggsurvplot_facet(facet.by=c("prev", "design"), data=all_data, short.panel.labs = TRUE, size=0.5, xlim=c(0,72)) +
  labs(
    x = "Months",
    y = "Overall survival probability",
    color="Arm:",
  )+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_color_manual(values =c("#D6604D", "#2166AC"),
                     labels=c("SoC", "PDC"))+
  scale_x_continuous(breaks=seq(0, 72, 12))+
  theme(
    legend.spacing.y = unit(0, "cm"),
    legend.position  = "bottom",
    legend.box.just  = "center",
    legend.spacing.x = unit(1, "cm"),
    legend.key.height = unit(0, "cm"),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6)
  )+
  guides(
    color = guide_legend(order=2,  keywidth = unit(0.5, "cm"), override.aes = list(shape = NA, linewidth = 0.5))
  )+
  facet_wrap(~treatment)

all_data$interaction_var <- interaction(all_data$X_Treat, all_data$treatment)

interaction_plot<-survfit2(Surv(OS/monthfrac, event)  ~ interaction_var, data = all_data) %>%
  ggsurvplot_facet(facet.by=c("prev", "design"), data=all_data, short.panel.labs = TRUE, size=0.5, color = "interaction_var") +
  labs(
    x = "Months",
    y = "Overall survival probability",
    color="Arm:",
  )+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_color_manual(values = c("goldenrod3", "gold", "mediumblue", "deepskyblue", "maroon3", "orchid1"),
                     labels=c("SoC - T1", "PDC - T1", "SoC - T2", "PDC - T2", "SoC - T3", "PDC - T3"))+
  scale_x_continuous(breaks=seq(0, max(all_data$OS/monthfrac+1), 12))+
  theme(
    legend.spacing.y = unit(0, "cm"),
    legend.position  = "bottom",
    legend.box.just  = "center",
    legend.spacing.x = unit(1, "cm"),
    legend.key.height = unit(0, "cm"),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6)
  )+
  guides(
    color = guide_legend(nrow = 2, order=2,  keywidth = unit(0.5, "cm"), override.aes = list(shape = NA, linewidth = 0.5))
  )

interaction_plot
