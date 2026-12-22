## =============================================================================
## simulation/run_simulation_db_tuning_parameters.R
##
## Tuning of the dynamic borrowing parameters: rejection rates and bias over a
## grid of lambda values for a fixed gamma (set in the config).
##
## Usage:  Rscript simulation/run_simulation_db_tuning_parameters.R config/input_simulation_db_tuning_15.R FALSE
##         (second argument: TRUE = stratified baseline hazard)
## Output: results/simulation_db_tuning_<gamma>/
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("utils/helper_functions.R")
source("utils/__init__.R")

cat("Successfully loaded all functions and packages! \n \n")
# Function to parse command line arguments
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  # Check if at least one argument is provided (input_file is required)
  if (length(args) < 1) {
    stop("The 'input_file' argument is required.")
  }

  # Parse positional arguments
  input_file <- args[1]
  strata <- ifelse(length(args) >= 2, as.logical(args[2]), FALSE)

  # Validate the strata argument if provided
  if (length(args) >= 2 && is.na(strata)) {
    stop("The second argument (strata) must be TRUE or FALSE.")
  }

  # Return the parsed arguments as a list
  return(list(input_file = input_file, strata = strata))
}

# Example usage
args <- parse_args()

# Source input parameters from the specified file
input_file <- args$input_file
source(input_file)

strata<-args$strata

cat("Successfully loaded input file! \n \n")

# Define output directory
output_dir <- paste0("results/", str_remove(str_remove(input_file, "config/input_"), "\\.R"))
suffix<-ifelse(strata, "_strat", "")

cat(paste0(output_dir))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, "input_file.R"), overwrite = TRUE)  # keep a copy of the settings with the results

cat("Results are saved in:", output_dir, "\n")
options(warn = -1)

numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)
set.seed(1234)

if (!exists("scaling_tau") || is.na(scaling_tau)) scaling_tau <- 1

##################################################################
### start by calculating cv
################################################################################

### simulate global null
#calculate cv with global nullhypothesis for each lambda

test <- dynamic_borrowing.cv(
  N = N,
  Sim = sim_test_cv,
  alpha = 0.05,
  h0=h0,
  lambda = lambda_seq,
  gamma = gamma_test,
  plot = FALSE,
  save_data = TRUE,
  probabilities = probs,
  stop_min_full = TRUE,
  threshold = threshold,
  strata=strata,
  design="basket",
  stand_lambda=TRUE,
  scaling = scaling_tau
)

cv <- as.numeric(test$cv_list$cv_basket1)
lambda_cv <- as.numeric(test$cv_list$lambda_db)

cv_stand_lambda_df<-test$cv_list

################################################################################
### all possible scenarios
### 0-3 active/inactive baskets
################################################################################

delta_scenarios <- list(
  c(0, 0, 0),
  c(0, coef_active, 0),
  c(0, coef_active, coef_active),
  c(coef_active, coef_active, 0),
  c(coef_active, 0, 0),
  c(coef_active, coef_active, coef_active)
)

trials <- seq(1, NSim)

comb <- expand.grid(num_vec = trials, row = delta_scenarios)

################################################################################
## simulate the data for all scenarios
################################################################################

cat("Generating trial data for all scenarios \n")
tic()

bts_max <- future_pmap(list(trial = comb$num_vec, delta = comb$row), function(trial, delta) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = 240,
    threshold = 50,
    stopfull = TRUE,
    probabilities = probs,
    treatments = c("T1", "T2", "T3"),
    beta = beta_subgroups,
    delta = delta,
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "max"
  )%>% mutate(
    basket_T1 = ifelse(delta[1] == 0, "inactive", "active"),
    basket_T2 = ifelse(delta[2] == 0, "inactive", "active"),
    basket_T3 = ifelse(delta[3] == 0, "inactive", "active"),
    n_active_baskets = sum(delta != 0)
  )
}, .options = furrr_options(seed = TRUE))
toc()

################################################################################
### apply dynamic borrowing on all trials
### calculate bias and rej probability for ever lambda
################################################################################

cat("Analyse trial data with dynamic borrowing \n")
# Basket 1
#-------------------------------------------------------------------------------

test_result1_stand <- future_map(
  bts_max,
  function(dataframe) {
    # Apply dynamic_borrowing and extract the first row
    dynamic_borrowing(
      df = dataframe,
      gamma = gamma_test,
      basket_test = "T1",
      lambda_db = lambda_cv,
      strata = strata,
      stand_lambda=TRUE,
      scaling = scaling_tau
    ) %>%
      as.matrix() %>% t()%>%data.frame()%>%
      rename(test_coeff = X_Treat) %>%
      mutate(
        basket = dataframe[[1, paste0("basket_", "T1")]],
        n_active_baskets = dataframe$n_active_baskets[[1]]
      )%>%
      rownames_to_column(var = "lambda_db")
  },
  .options = furrr_options(seed = TRUE)
) %>%
  bind_rows()

test_result1_stand<-merge(test_result1_stand, cv_stand_lambda_df)

test_result1 <- test_result1_stand %>%
  mutate(
    true_coeff = as.numeric(ifelse(basket == "inactive", 0, coef_active)),
    test_result_T1 = (test_coeff<cv_basket1),
    basket_T1=basket,
    lambda_db=as.numeric(lambda_db)
  ) %>%
  mutate(bias = test_coeff - true_coeff)

rej_prob_p <- test_result1 %>%
  group_by(lambda_db, basket_T1, n_active_baskets) %>%
  summarise(test_result = mean(test_result_T1)) %>%
  ggplot(aes(x = lambda_db, y = test_result, color = factor(n_active_baskets),
             group = interaction(n_active_baskets, basket_T1), linetype = basket_T1)) +
  stat_summary(fun = mean, geom = "line") +
  ylim(0, 1) +
  scale_x_continuous(trans = "log") +
  labs(
    caption = paste0(
      "Rejection probability with gamma=",
      gamma_test,
      ", \n HR=",
      HR,
      " (for active baskets) and N_sim=",NSim,
      " simulations."
    ))+
  theme_bw()
ggsave(paste0(output_dir, "/plot_rej_prob_stand_lambda", suffix, ".png"), plot = rej_prob_p, width=8, height=4)

write.csv(cbind(cbind(test_result1_stand, lambda_method="stand"), gamma=gamma_test, treatment_effect=coef_active), paste0(output_dir, "/simulation_results", suffix, ".csv"))

plan(sequential)
