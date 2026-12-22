## ============================================================================
## Supplementary figures for the RCT design: rejection probability and bias
## as a function of the B1 prevalence
##
## Same colours / labels as the basket (bts) figures, but for design == "rct"
## and rct_* method names. Everything design-specific is controlled by
## `design_id` below, so this file also works for "bts".
##
##   0. Setup, palettes, labels
##   1. Helpers (loader, flagging step, shared theme)
##   2. Result files and number of simulated trials per setting
##   3. Fig 1/2  rejection probability vs prevalence (no-progn / progn)
##   4. Fig 3/4  bias vs prevalence (no-progn / progn)
##
## Run from the repository root:  Rscript plots/joint_figures_rct.R
## ============================================================================

source("utils/__init__.R")
source("utils/helper_functions.R")
library(ggh4x)

design_id <- "rct"   # "rct" here; set to "bts" to reproduce the basket figures

output_dir_file <- file.path("results/plots_paper", paste0("joint_", design_id))
dir.create(output_dir_file, recursive = TRUE, showWarnings = FALSE)

## ----------------------------------------------------------------------------
## 0. Palettes / labels — identical to the basket script so both sets of
##    figures share one colour/linetype grammar
## ----------------------------------------------------------------------------

methods_label <- c("Pooled", "Shared Control", "Individual",
                   "DB (common baseline)", "DB (stratified baseline)")

color_methods <- setNames(c("dodgerblue", "green3", "orchid2", "firebrick", "goldenrod1"),
                          methods_label)

linetype_methods <- setNames(rep("solid", length(methods_label)), methods_label)
linetype_methods["Pooled"] <- "dashed"

## The pooled (overall) test is called "rct" in the RCT results but
## "bts_pooled" in the basket results. ("rct_pooled_strat" / "bts_pooled_strat"
## also exist but are not shown, as in the basket figures.)
pooled_method <- if (design_id == "rct") "rct" else "bts_pooled"

methods_order_prev <- c(pooled_method, paste0(design_id, c("_filt", "_strat", "_db_2", "_db_strata_2")))

## alpha reference line. NOTE: if multiplicity = TRUE in the runs, the
## per-basket nominal level is 0.05/3, and this line should be drawn there instead.
alpha_ref     <- 0.05
y_breaks_full <- c(0, 0.25, 0.5, 0.75, 1)

scenario_levels <- c("Global null", "Single alternative", "Partial alternative", "Global alternative")
progn_levels    <- c("No Prognostic Differences", "Prognostic Differences")
basket_levels   <- c("B1", "B2", "B3")

## null/active status per (scenario, basket) — kept as character; factors are
## applied after the join (see add_flags())
null_active_lookup <- tibble::tribble(
  ~scenario,              ~treatment_subgroup, ~active,
  "Global null",          "B1", FALSE,
  "Global null",          "B2", FALSE,
  "Global null",          "B3", FALSE,
  "Single alternative",   "B1", TRUE,
  "Single alternative",   "B2", FALSE,
  "Single alternative",   "B3", FALSE,
  "Partial alternative",  "B1", TRUE,
  "Partial alternative",  "B2", TRUE,
  "Partial alternative",  "B3", FALSE,
  "Global alternative",   "B1", TRUE,
  "Global alternative",   "B2", TRUE,
  "Global alternative",   "B3", TRUE
)

x_lab_prev <- expression("B1 prevalence (" * p[1] * "), with " * p[2] * " = " * p[3])
y_lab_rej  <- "Rejection probability (TIER / power)"

## ----------------------------------------------------------------------------
## 1. Helpers
## ----------------------------------------------------------------------------

## Columns actually used downstream — reading only these keeps the 2.2M-row
## csv files manageable in memory
needed_cols <- c("design", "method", "trial", "sim",
                 "prevalence_p1", "prevalence_p2", "prevalence_p3",
                 "test_result", "test_coeff", "bias",
                 "test_result_T2", "test_coeff_T2", "bias_T2",
                 "test_result_T3", "test_coeff_T3", "bias_T3")

read_any <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) readRDS(path)
  else readr::read_csv(path, show_col_types = FALSE,
                       col_select = dplyr::any_of(needed_cols))
}

## One loader for every result file. Reshapes wide (T1/T2/T3 columns) to long
## (one row per basket). The prognostic setting is given per file.
load_long <- function(path, scenario_label, progn_label) {
  df <- read_any(path) %>% dplyr::filter(design == design_id)
  if (nrow(df) == 0) stop("No rows with design == '", design_id, "' in ", path)

  ## HPC result files carry the iteration as `sim`, older ones as `trial`
  if (!"trial" %in% names(df) && "sim" %in% names(df)) df <- dplyr::rename(df, trial = sim)

  df$progn_effect <- progn_label

  df <- df %>%
    dplyr::mutate(
      test_result    = ifelse(is.na(test_coeff),    NA, test_result),
      test_result_T2 = ifelse(is.na(test_coeff_T2), NA, test_result_T2),
      test_result_T3 = ifelse(is.na(test_coeff_T3), NA, test_result_T3)
    )

  id_cols <- intersect(c("design", "prevalence_p1", "prevalence_p2", "prevalence_p3",
                         "trial", "method", "progn_effect"), names(df))

  get_basket <- function(suffix, label) {
    value_cols <- intersect(paste0(c("test_result", "test_coeff", "bias"), suffix), names(df))
    out <- df[, c(id_cols, value_cols), drop = FALSE]
    if (suffix != "") names(out) <- sub(paste0(suffix, "$"), "", names(out))
    out$treatment_subgroup <- label
    out
  }

  b1 <- get_basket("",    "B1")
  b2 <- get_basket("_T2", "B2")
  b3 <- get_basket("_T3", "B3")

  ## Pooled is one overall test per trial -> only in the unsuffixed columns.
  ## Replicate it into B2/B3 so the pooled line appears in every facet.
  pooled <- pooled_method
  pooled_b1 <- dplyr::filter(b1, method == pooled)
  b2 <- dplyr::bind_rows(dplyr::filter(b2, method != pooled),
                         dplyr::mutate(pooled_b1, treatment_subgroup = "B2"))
  b3 <- dplyr::bind_rows(dplyr::filter(b3, method != pooled),
                         dplyr::mutate(pooled_b1, treatment_subgroup = "B3"))

  out <- dplyr::bind_rows(b1, b2, b3) %>% dplyr::mutate(scenario = as.character(scenario_label))
  out
}

load_all <- function(files, ...) {
  if (!"progn_effect" %in% names(files)) files$progn_effect <- NA_character_
  purrr::pmap_dfr(files, function(scenario, progn_effect, path)
    load_long(path, scenario, progn_effect, ...))
}

## Join null/active status on character keys, then set factor orders
add_flags <- function(df) {
  df %>%
    dplyr::mutate(scenario = as.character(scenario),
                  treatment_subgroup = as.character(treatment_subgroup)) %>%
    dplyr::left_join(null_active_lookup, by = c("scenario", "treatment_subgroup")) %>%
    dplyr::mutate(
      scenario           = factor(scenario, levels = scenario_levels),
      progn_effect       = factor(progn_effect, levels = progn_levels),
      treatment_subgroup = factor(treatment_subgroup, levels = basket_levels)
    )
}

## Main-method labels (Pooled / Shared Control / Individual / DB ...)
label_methods <- function(df, methods_order) {
  missing <- setdiff(methods_order, unique(df$method))
  if (length(missing)) message("Methods not found in data: ", paste(missing, collapse = ", "))
  df %>%
    dplyr::filter(method %in% methods_order) %>%
    dplyr::mutate(method_label = factor(method, levels = methods_order, labels = methods_label)) %>%
    add_flags()
}

theme_joint <- function() {
  theme_bw() +
    theme(
      legend.position   = "bottom",
      legend.box.just   = "center",
      legend.spacing.x  = unit(0.6, "cm"),
      legend.key.height = unit(0, "cm"),
      legend.title      = element_text(size = 8),
      legend.text       = element_text(size = 8),
      axis.title        = element_text(size = 10),
      axis.text         = element_text(size = 8),
      strip.text        = element_text(size = 8),
      strip.background  = element_rect(fill = "white")
    )
}

add_null_active_shading <- function(p, data) {
  tag_df <- data %>%
    dplyr::distinct(scenario, treatment_subgroup, active) %>%
    dplyr::mutate(label = ifelse(active, "H[1]", "H[0]"))
  p +
    geom_rect(data = tag_df,
              aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = active),
              inherit.aes = FALSE, alpha = 0.06, show.legend = FALSE) +
    scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "firebrick")) +
    geom_text(data = tag_df, aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, parse = TRUE, hjust = 1.3, vjust = 1.4,
              size = 3.5, color = "black")
}

save_plot <- function(p, out_name, width = 9, height = 8) {
  ggsave(file.path(output_dir_file, paste0(out_name, "_", design_id, ".png")),
         plot = p, width = width, height = height)
  p
}

## ----------------------------------------------------------------------------
## 2. Result files and number of simulated trials per setting
## ----------------------------------------------------------------------------

## RCT results live in the per-setting csv files (no prognostics_effect
## column), so the prognostic setting is given explicitly per file.
## Trials per setting: 20,000 for the global null and all prognostic-difference
## settings, 10,000 for the other settings without prognostic differences.
result_files_prev <- tibble::tribble(
  ~scenario,              ~progn_effect,               ~path,
  "Global null",          "No Prognostic Differences", "results/simulation_analysis_1b/simulation_results.csv.gz",
  "Global null",          "Prognostic Differences",    "results/simulation_analysis_1b_heterog/simulation_results.csv.gz",
  "Single alternative",   "No Prognostic Differences", "results/simulation_analysis_3a/simulation_results.csv.gz",
  "Single alternative",   "Prognostic Differences",    "results/simulation_analysis_3a_heterog/simulation_results.csv.gz",
  "Partial alternative",  "No Prognostic Differences", "results/simulation_analysis_2a/simulation_results.csv.gz",
  "Partial alternative",  "Prognostic Differences",    "results/simulation_analysis_2a_heterog/simulation_results.csv.gz",
  "Global alternative",   "No Prognostic Differences", "results/simulation_analysis_1a/simulation_results.csv.gz",
  "Global alternative",   "Prognostic Differences",    "results/simulation_analysis_1a_heterog/simulation_results.csv.gz"
)

results_prev_raw <- load_all(result_files_prev)
results_prev     <- label_methods(results_prev_raw, methods_order_prev)

## Number of simulated trials per scenario, prognostic setting and prevalence
## (report these in the figure captions)
n_trials <- results_prev %>%
  dplyr::filter(treatment_subgroup == "B1") %>%
  dplyr::group_by(scenario, progn_effect, prevalence_p1, method_label) %>%
  dplyr::summarise(n = dplyr::n_distinct(trial), .groups = "drop") %>%
  dplyr::group_by(scenario, progn_effect) %>%
  dplyr::summarise(min_trials = min(n), max_trials = max(n), .groups = "drop")
print(n_trials)

## ----------------------------------------------------------------------------
## 3. Fig 1/2 — operating characteristics vs prevalence
## ----------------------------------------------------------------------------

make_oc_plot <- function(df, progn_label, x_var, x_lab, out_name, null_zoom = TRUE) {
  plot_df <- df %>%
    dplyr::filter(progn_effect == progn_label) %>%
    dplyr::group_by(scenario, x = .data[[x_var]], method_label, treatment_subgroup, active) %>%
    dplyr::summarise(test_result = mean(test_result, na.rm = TRUE), .groups = "drop")

  p <- ggplot(plot_df, aes(x = x, y = test_result, color = method_label, linetype = method_label))
  p <- add_null_active_shading(p, plot_df) +
    geom_hline(yintercept = alpha_ref, color = "grey50", linewidth = 0.3, linetype = "dashed") +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    scale_color_manual(values = color_methods, name = "Method:") +
    scale_linetype_manual(values = linetype_methods, guide = "none") +
    facet_grid(scenario ~ treatment_subgroup, scales = "free") +
    labs(x = x_lab, y = y_lab_rej) +
    theme_joint()

  ## oob_keep: points above the axis limit are clipped visually, NOT silently
  ## dropped (with plain `limits`, a TIER > 0.2 in the Global-null row would
  ## disappear from the figure without a warning in the plot itself)
  full <- scale_y_continuous(limits = c(0, 1), breaks = y_breaks_full, oob = scales::oob_keep)
  if (null_zoom && "Global null" %in% plot_df$scenario) {
    p <- p + ggh4x::facetted_pos_scales(y = list(
      scenario == "Global null" ~ scale_y_continuous(limits = c(0, 0.2),
                                                     breaks = scales::breaks_pretty(n = 3),
                                                     oob = scales::oob_keep),
      scenario != "Global null" ~ full))
  } else {
    p <- p + full
  }
  save_plot(p, out_name)
}

fig1 <- make_oc_plot(results_prev, "No Prognostic Differences", "prevalence_p1", x_lab_prev, "fig1_op_char")
fig2 <- make_oc_plot(results_prev, "Prognostic Differences",    "prevalence_p1", x_lab_prev, "fig2_op_char_prognostic")

## ----------------------------------------------------------------------------
## 4. Fig 3/4 — bias vs prevalence (± 1 SE)
## ----------------------------------------------------------------------------

make_bias_plot <- function(df, progn_label, out_name) {
  plot_df <- df %>%
    dplyr::filter(progn_effect == progn_label, method_label != "Pooled") %>%
    dplyr::group_by(scenario, prevalence_p1, method_label, treatment_subgroup, active) %>%
    dplyr::summarise(n_sim   = sum(!is.na(bias)),
                     bias_se = sd(bias, na.rm = TRUE) / sqrt(n_sim),
                     bias    = mean(bias, na.rm = TRUE),
                     .groups = "drop")

  pd <- position_dodge(width = 0.02)
  p <- ggplot(plot_df, aes(x = prevalence_p1, y = bias, color = method_label))
  p <- add_null_active_shading(p, plot_df) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_errorbar(aes(ymin = bias - bias_se, ymax = bias + bias_se),
                  width = 0.03, linewidth = 0.3, alpha = 0.6, position = pd) +
    geom_line(linewidth = 0.4, position = pd) +
    geom_point(size = 0.8, position = pd) +
    scale_color_manual(values = color_methods, name = "Method:") +
    facet_grid(scenario ~ treatment_subgroup) +
    labs(x = x_lab_prev, y = "Bias") +
    theme_joint()
  save_plot(p, out_name)
}

fig3 <- make_bias_plot(results_prev, "No Prognostic Differences", "fig3_bias")
fig4 <- make_bias_plot(results_prev, "Prognostic Differences",    "fig4_bias_prognostic")

message("RCT supplementary figures written to: ", output_dir_file)
