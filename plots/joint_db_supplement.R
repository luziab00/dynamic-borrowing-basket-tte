## =============================================================================
## plots/joint_db_supplement.R
##
## Supplementary figures on dynamic borrowing: critical values by prevalence
## and the tuning of gamma and lambda.
##
## Usage:  Rscript plots/joint_db_supplement.R
## Input:  results/db_cv/, results/db_tuning/
## Output: results/plots_paper/supplement_db/
## =============================================================================

source("utils/__init__.R")
source("utils/helper_functions.R")

library(tidyverse)

output_dir_file <- file.path("results/plots_paper", "supplement_db")
dir.create(output_dir_file, recursive = TRUE, showWarnings = FALSE)

## simulation based critical values depend on prevalence
cv_results_rct_gamma_1_5 <- readRDS("results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_rct_gamma_1_5.rds")

cv_long_rct_gamma_1_5 <- cv_results_rct_gamma_1_5 %>%
  pivot_longer(
    cols = starts_with("cv_basket"),
    names_to = "basket",
    names_prefix = "cv_basket",
    values_to = "cv_value",
    names_transform = list(basket = as.integer)
  )

plot_cv_rct <- cv_long_rct_gamma_1_5 %>%
  filter(
    near(lambda_db, exp(-6), tol = 1e-10),
    !near(prev_1, 1/3),
    !near(prev_1, 0.1)
  )

p_rct_cv_gamma_1_5<-ggplot(plot_cv_rct, aes(x = prev_1, y = cv_value)) +
  geom_line() +
  geom_point() +
  facet_grid(
    basket ~ strata,
    labeller = labeller(
      strata = c(`FALSE` = "Same BL Hazard", `TRUE` = "Strat. BL Hazard"),
      basket = c(`1` = "B1", `2` = "B2", `3` = "B3")
    )
  ) +
  scale_x_continuous(breaks = c(0.25, 0.50, 0.75)) +
  labs(
    x = expression("B1 prevalence (" * p[1] * "), with " * p[2] * " = " * p[3]),
    y = "Critical Value"
  )+
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "grey85"),
    panel.grid.minor = element_line(linewidth = 0.25)
  )

ggsave(
  filename = file.path(output_dir_file, "cv_rct_gamma1.5_lambda_exp-6.png"),
  plot = p_rct_cv_gamma_1_5,
  width = 8, height = 7, units = "in", dpi = 300
)

cv_results_bts_gamma_1_5 <- readRDS("results/db_cv/cv_for_prev_with_adjusted_weights/cv_results_bts_gamma_1_5.rds")

cv_long_bts_gamma_1_5 <- cv_results_bts_gamma_1_5 %>%
  pivot_longer(
    cols = starts_with("cv_basket"),
    names_to = "basket",
    names_prefix = "cv_basket",
    values_to = "cv_value",
    names_transform = list(basket = as.integer)
  )

plot_cv_bts <- cv_long_bts_gamma_1_5 %>%
  filter(
    near(lambda_db, exp(-6), tol = 1e-10),
    !near(prev_1, 1/3),
    !near(prev_1, 0.1)
  )

p_bts_cv_gamma_1_5 <- ggplot(plot_cv_bts, aes(x = prev_1, y = cv_value)) +
  geom_line() +
  geom_point() +
  facet_grid(
    basket ~ strata,
    labeller = labeller(
      strata = c(`FALSE` = "Common baseline hazard",
                 `TRUE`  = "Stratified baseline hazard"),
      basket = c(`1` = "Basket 1", `2` = "Basket 2", `3` = "Basket 3")
    )
  ) +
  scale_x_continuous(breaks = c(0.25, 0.50, 0.75)) +
  labs(
    x = expression("Prevalence of basket 1, " * p[1] *
                     "  (" * p[2] * " = " * p[3] * " = " * (1 - p[1]) / 2 * ")"),
    y = expression("Critical value " * c[k * "," * alpha] * "  (" * alpha * " = 0.05)")
  ) +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "grey85"),
    panel.grid.minor = element_line(linewidth = 0.25)
  )

ggsave(
  filename = file.path(output_dir_file, "cv_bts_gamma1.5_lambda_exp-6.png"),
  plot = p_bts_cv_gamma_1_5,
  width = 8, height = 7, units = "in"
)

####
## Dynamic borrowing tuning: rejection probability and bias across gamma / lambda
## Reads each results file separately, keeps only the needed columns, and
## summarises immediately, so the full raw data is never held in memory at once.
####

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("utils/helper_functions.R")
source("utils/__init__.R")

library(data.table)
library(dplyr)
library(ggplot2)

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
suffix_effect <- ""
base_dir      <- "results/db_tuning"
alpha         <- 0.05

output_dir_file <- file.path("results/plots_paper", "supplement_db")
dir.create(output_dir_file, recursive = TRUE, showWarnings = FALSE)

# File code -> gamma value it is supposed to contain
gamma_map <- c("05" = 0.5, "1" = 1, "15" = 1.5, "2" = 2, "25" = 2.5)

needed_cols <- c("test_coeff", "cv_basket1", "basket", "n_active_baskets",
                 "lambda_db", "gamma", "treatment_effect", "prev_1")

# Prevalence settings in the tuning study: equal (1/3, 1/3, 1/3) and skewed (0.1, 0.45, 0.45)
prev_setting_of <- function(p1) {
  out <- case_when(
    near(p1, 1/3, tol = 1e-6) ~ "equal",
    near(p1, 0.1, tol = 1e-6) ~ "skewed",
    TRUE ~ NA_character_
  )
  if (anyNA(out)) stop("Unexpected prev_1 value(s): ",
                       paste(unique(p1[is.na(out)]), collapse = ", "))
  out
}

# ---------------------------------------------------------------------------
# Read the needed columns of one results file
# ---------------------------------------------------------------------------
# The two gamma = 2.5 files are malformed: two result blocks were cbind-ed side
# by side (duplicated column names) and gamma / log(0.7) were rbind-ed as two
# constant rows. Block 1 was verified as the genuine gamma = 2.5 run by matching
# its simulated critical values against all other files (nearest neighbour:
# gamma = 2, same baseline-hazard type). Block 2 matches no other file and is
# excluded. Only block 1 is read, and the constant rows are dropped.
read_results <- function(file) {
  hdr <- names(fread(file, nrows = 0))
  if (!anyDuplicated(hdr)) {
    return(fread(file, select = intersect(needed_cols, hdr), showProgress = FALSE))
  }
  message("Malformed file (duplicated columns), keeping block 1 only: ", file)
  first <- which(hdr == "lambda_db")
  idx   <- intersect(seq_len(first[2] - 1), which(hdr %in% needed_cols))
  dt    <- fread(file, select = idx, showProgress = FALSE)
  n_bad <- dt[!basket %in% c("active", "inactive"), .N]
  message("  dropping ", n_bad, " malformed row(s)")
  dt[basket %in% c("active", "inactive")]
}

# ---------------------------------------------------------------------------
# Read one file, check it, and summarise per setting
# ---------------------------------------------------------------------------
read_and_summarise <- function(code, strata) {
  file <- file.path(
    base_dir,
    paste0("simulation_db_tuning_", code, suffix_effect),
    if (strata) "simulation_results_strat.csv" else "simulation_results.csv"
  )
  if (!file.exists(file)) stop("File not found: ", file)

  gamma_expected <- gamma_map[[code]]

  # Read only the columns we need (this is what keeps memory low)
  hdr <- names(fread(file, nrows = 0))
  dt  <- read_results(file)

  # gamma: use the column if present, but check it matches the file name
  if ("gamma" %in% hdr) {
    bad <- !near(dt$gamma, gamma_expected)
    if (any(bad, na.rm = TRUE)) {
      stop(sprintf(
        "File %s: gamma column contains %s but file name implies %s. Check the file before relabelling.",
        file, paste(unique(dt$gamma[bad]), collapse = ", "), gamma_expected
      ))
    }
  } else {
    dt[, gamma := gamma_expected]
  }

  # treatment_effect: should be in the file; fall back to log(0.7) with a warning
  if (!"treatment_effect" %in% hdr) {
    warning(sprintf("File %s has no treatment_effect column; assuming log(0.7).", file))
    dt[, treatment_effect := log(0.7)]
  }

  stopifnot(all(dt$basket %in% c("active", "inactive")))

  dt %>%
    mutate(
      lambda_db  = as.numeric(lambda_db),
      true_coeff = if_else(basket == "inactive", 0, as.numeric(treatment_effect)),
      reject     = test_coeff < cv_basket1,
      bias       = test_coeff - true_coeff,
      prev_setting = prev_setting_of(prev_1)
    ) %>%
    group_by(prev_setting, gamma, lambda_db, basket, n_active_baskets) %>%
    summarise(
      n_sim  = n(),
      n_na   = sum(is.na(reject)),
      rej    = mean(reject, na.rm = TRUE),
      bias   = mean(bias,   na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(strata = strata)
}

# ---------------------------------------------------------------------------
# Summarise all files (one at a time)
# ---------------------------------------------------------------------------
# The raw files (7 GB) are not part of this repository. Without them, the saved
# summary is used.
summary_file <- file.path(base_dir, paste0("summary_db_tuning", suffix_effect, ".csv"))
settings <- expand.grid(code = names(gamma_map), strata = c(FALSE, TRUE),
                        stringsAsFactors = FALSE)

if (dir.exists(file.path(base_dir, paste0("simulation_db_tuning_", settings$code[1], suffix_effect)))) {
  summ <- bind_rows(Map(read_and_summarise, settings$code, settings$strata))
  fwrite(summ, summary_file)
} else {
  summ <- as_tibble(fread(summary_file))
}

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
# Number of simulations per setting (should be one value, or a deliberate few)
print(count(summ, prev_setting, strata, gamma, n_sim))

# Settings with failed fits (rates below are among successful fits only)
print(filter(summ, n_na > 0))

# ---------------------------------------------------------------------------
# Labels and Monte Carlo error
# ---------------------------------------------------------------------------
gamma_levels <- sort(unique(summ$gamma))

summ <- summ %>%
  mutate(
    gamma_lab  = factor(paste0("gamma == ", gamma),
                        levels = paste0("gamma == ", gamma_levels)),
    strata_lab = factor(strata, levels = c(FALSE, TRUE),
                        labels = c("Common baseline hazard",
                                   "Stratified baseline hazard")),
    T1_lab     = if_else(basket == "active", "active", "inactive"),
    mc_se      = sqrt(rej * (1 - rej) / (n_sim - n_na))
  )

facet_lab <- labeller(gamma_lab = label_parsed, strata_lab = label_value)

# Same lambda range in both figures; lambda = 0 (no borrowing) has log = -Inf
plot_df <- summ %>% filter(lambda_db > 0, lambda_db < 2)

# ---------------------------------------------------------------------------
# Plot functions (one figure per prevalence setting)
# ---------------------------------------------------------------------------
make_rej_plot <- function(df) {
  ggplot(df, aes(
    x = log(lambda_db), y = rej,
    colour   = factor(n_active_baskets),
    linetype = T1_lab,
    group    = interaction(n_active_baskets, T1_lab)
  )) +
    geom_ribbon(aes(ymin = rej - 1.96 * mc_se, ymax = rej + 1.96 * mc_se,
                    fill = factor(n_active_baskets)),
                alpha = 0.2, colour = NA, show.legend = FALSE) +
    geom_line() +
    geom_hline(yintercept = alpha, colour = "grey50", linewidth = 0.3) +
    facet_grid(gamma_lab ~ strata_lab, labeller = facet_lab) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      colour   = "Number of active basket:",
      linetype = "B1:",
      x = expression(log(lambda)),
      y = "Rejection probability"
    ) +
    theme_bw() +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey85"))
}

make_bias_plot <- function(df) {
  ggplot(df, aes(
    x = log(lambda_db), y = bias,
    colour   = factor(n_active_baskets),
    linetype = T1_lab,
    group    = interaction(n_active_baskets, T1_lab)
  )) +
    geom_line() +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    facet_grid(gamma_lab ~ strata_lab, labeller = facet_lab) +
    labs(
      colour   = "Number of active baskets:",
      linetype = "B1:",
      x = expression(log(lambda)),
      y = "Bias"
    ) +
    theme_bw() +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey85"))
}

# ---------------------------------------------------------------------------
# Save (PDF for the thesis, PNG for slides)
# ---------------------------------------------------------------------------
save_both <- function(plot, stem, width = 9, height = 11) {
  for (ext in c("pdf", "png")) {
    ggsave(file.path(output_dir_file, paste0(stem, suffix_effect, ".", ext)),
           plot = plot, width = width, height = height, units = "in", dpi = 300)
  }
}

plots <- list()
for (ps in sort(unique(plot_df$prev_setting))) {
  df_ps <- filter(plot_df, prev_setting == ps)
  plots[[paste0("rej_",  ps)]] <- make_rej_plot(df_ps)
  plots[[paste0("bias_", ps)]] <- make_bias_plot(df_ps)
  save_both(plots[[paste0("rej_",  ps)]], paste0("plot_rej_prob_summ_db_both_", ps))
  save_both(plots[[paste0("bias_", ps)]], paste0("bias_db_summ_both_", ps))
}

plots
