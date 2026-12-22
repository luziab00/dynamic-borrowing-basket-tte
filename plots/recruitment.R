## =============================================================================
## plots/recruitment.R
##
## Table and supplementary figure on the recruitment strategies of the basket
## trial.
##
## Usage:  Rscript plots/recruitment.R
## Input:  results/recruitment_simulation_analysis_1/
## Output: results/plots_paper/recruitment/ (tab_bts_max.txt, supp_events_sweep.png)
## =============================================================================

source("utils/__init__.R")
source("utils/helper_functions.R")

output_dir_file <- "results/plots_paper/recruitment"
if (!dir.exists(output_dir_file)) dir.create(output_dir_file, recursive = TRUE)

input_file<-"config/input_simulation_analysis_1.R"
source(input_file)

summary_results <- read_csv("results/recruitment_simulation_analysis_1/simulation_results.csv")

summary_results%>%filter(strategy=="bts_max")%>%head()

mr <- function(x) sprintf("%.0f (%.0f, %.0f)", median(x), min(x), max(x))

tab <- summary_results %>%
  filter(strategy == "bts_max") %>%
  mutate(scenario = case_when(
    near(prev1, 1/3) ~ "Equal prevalence",
    near(prev1, 0.1) ~ "Skewed low B1",
    near(prev1, 0.8) ~ "Skewed high B1"
  )) %>%
  filter(!is.na(scenario)) %>%
  mutate(scenario = factor(scenario, levels = c("Equal prevalence", "Skewed low B1", "Skewed high B1"))) %>%
  group_by(scenario) %>%
  summarise(
    B1 = mr(T1),
    B2 = mr(T2),
    B3 = mr(T3),
    closed = sprintf("%.1f", 100 * mean(max_index > N)),
    screened = mr(max_index),
    accrual = mr(max_recruiment / monthfrac)
  )

rows <- paste(tab$scenario, tab$B1, tab$B2, tab$B3, tab$closed, tab$screened, tab$accrual,
              sep = " & ")

latex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Realized accrual: median (range) over 2000 simulated trials per",
  "prevalence setting, $N=240$, $N^t=50$, $r=5$ patients per month.",
  "Equal prevalence: $p=(1/3,1/3,1/3)$; skewed low B1: $p=(0.1,0.45,0.45)$;",
  "skewed high B1: $p=(0.8,0.1,0.1)$. Closing rule applied: at least one",
  "screened patient was not enrolled because their basket was closed.}",
  "\\label{tab:supp-accrual}",
  "\\small",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  "& \\multicolumn{3}{c}{Basket size} & Closing rule & Screened & Accrual \\\\",
  "\\cmidrule(lr){2-4}",
  "Scenario & B1 & B2 & B3 & applied (\\%) & patients & (months) \\\\",
  "\\midrule",
  paste0(rows, " \\\\"),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

writeLines(latex, file.path(output_dir_file, "tab_bts_max.txt"))

# Events and patients per trial and basket, extracted from simulation_data.rds[[5]]
# (strategy "bts_max"); the 1.2 GB raw file is not part of this repository
events <- read_csv("results/recruitment_simulation_analysis_1/events_bts_max.csv.gz") %>%
  mutate(rate = events / n)

events %>%
  filter(abs(p1 - 1/3) < 1e-6 | p1 == 0.1) %>%
  group_by(p1, treatment) %>%
  summarise(
    events = sprintf("%.0f (%.0f, %.0f)", median(events), min(events), max(events)),
    rate   = sprintf("%.2f (%.2f, %.2f)", median(rate), min(rate), max(rate)),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = treatment, values_from = c(events, rate))

library(ggplot2)
library(patchwork)

sweep <- events %>%
  mutate(basket = sub("T", "B", treatment)) %>%
  group_by(p1, basket) %>%
  summarise(
    events_med = median(events),
    events_q25 = quantile(events, 0.25), events_q75 = quantile(events, 0.75),
    rate_med   = median(rate),
    rate_q25   = quantile(rate, 0.25),   rate_q75   = quantile(rate, 0.75),
    n_med = median(n), n_q25 = quantile(n, 0.25), n_q75 = quantile(n, 0.75),
    .groups = "drop"
  )

p_events <- ggplot(sweep, aes(p1, events_med, colour = basket, fill = basket)) +
  geom_ribbon(aes(ymin = events_q25, ymax = events_q75), alpha = 0.2, colour = NA) +
  geom_line() +
  geom_point(size = 1) +
  labs(x = expression(p[1]), y = "Events at analysis",
       colour = "Basket", fill = "Basket") +
  theme_bw()

p_rate <- ggplot(sweep, aes(p1, rate_med, colour = basket, fill = basket)) +
  geom_ribbon(aes(ymin = rate_q25, ymax = rate_q75), alpha = 0.2, colour = NA) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(yintercept = 210 / 240, linetype = "dashed") +
  labs(x = expression(p[1]), y = "Event rate (events / enrolled)",
       colour = "Basket", fill = "Basket") +
  theme_bw()

p_size <- ggplot(sweep, aes(p1, n_med, colour = basket, fill = basket)) +
  geom_ribbon(aes(ymin = n_q25, ymax = n_q75), alpha = 0.2, colour = NA) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(yintercept = 50, linetype = "dashed") +
  labs(x = expression(p[1]), y = "Basket size",
       colour = "Basket", fill = "Basket") +
  theme_bw()

fig_events <- (p_size  + p_events + p_rate) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

ggsave(file.path(output_dir_file, "supp_events_sweep.png"),
       fig_events, width = 10, height = 3.6)

all_trials %>%
  group_by(sim_id, p1) %>%
  summarise(events_tot   = sum(event),
            t_210        = sort(TT)[210],
            end_accrual  = max(time_of_recruitment),
            .groups = "drop") %>%
  group_by(p1) %>%
  summarise(events_tot_med     = median(events_tot),
            pct_accrual_driven = mean(end_accrual > t_210) * 100)
