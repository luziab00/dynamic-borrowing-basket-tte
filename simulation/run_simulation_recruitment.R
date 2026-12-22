## =============================================================================
## simulation/run_simulation_recruitment.R
##
## Recruitment strategies of the basket trial (No restrictions, Max, Min with
## and without stopping full baskets): recruitment time, number of screened
## patients and basket sizes for each prevalence setting.
##
## Usage:  Rscript simulation/run_simulation_recruitment.R config/input_simulation_analysis_1.R
## Output: results/recruitment_simulation_analysis_1/
## =============================================================================

source("data_generating/rct_trial.R")
source("data_generating/basket_trial.R")
source("analysis/dynamic_borrowing.R")
source("utils/helper_functions.R")
source("utils/__init__.R")

# Source input parameters from the specified file
input_file <- parse_args()

source(input_file)

# Define output directory
output_dir <- paste0("results/recruitment_", str_remove(str_remove(input_file, "config/input_"), "\\.R"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(input_file, file.path(output_dir, "input_file.R"), overwrite = TRUE)  # keep a copy of the settings with the results

options(warn = -1)

numCores <- detectCores() - 2
cat("Number of cores detected: ", numCores, "\n")

plan(sequential)
plan(multisession, workers = numCores)
set.seed(1234)

#-------------------------------------------------------------------------------
# Simulation

prev_list <- apply(prevalences, 1, as.list)
trials <- seq(1, 2000)

comb <- expand.grid(num_vec = trials, row = prev_list)

### generate trial data
### RCT setting --------------------------------------------------------------

cat("Generating RCT data \n")
tic()
rcts <- future_pmap(list(trial = comb$num_vec, prev = comb$row), function(trial, prev) {
  simulate_single_trial(
    trial = trial,
    h0 = h0,
    beta_Treat = 0,
    N = N,
    recruitment = "linear",
    interim = FALSE,
    alpha = 0.05,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = c(0, 0, 0),
    delta = c(0,0,0),
    RR = 5 / monthfrac
  )
}, .options = furrr_options(seed = TRUE))
toc()

rct.max_recruitment <- map_dbl(rcts, get_max_value, column_name = "time_of_recruitment")

rct.max_index <- map_dbl(rcts, get_max_value, column_name = "index_tested")

rct.treatment_numbers <- map(rcts, treatment_distribution, column_name =
                                 "treatment") %>% bind_rows()
rct.treatment_by_random_numbers <- map(rcts, count_treatments_in_arm) %>% bind_rows()
rct.N <- sapply(rcts, nrow)

rct.prev<-map_dbl(rcts, get_max_value, column_name = "p1")

rct.results <- data.frame(
    strategy = "rct",
    prev1 = rct.prev,
    max_recruiment = rct.max_recruitment,
    max_index = rct.max_index,
    rct.treatment_numbers,
    rct.treatment_by_random_numbers,
    N = rct.N
)

### Basket Trial -------------------------------------------------------------
### no threshold
cat("Generating Basket Trial data - no threshold \n")
tic()

bts_no_thres <- future_pmap(list(trial = comb$num_vec, prev = comb$row), function(trial, prev) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = N,
    threshold = 0,
    stopfull = TRUE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = c(0, 0, 0),
    delta = c(0,0,0),
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "min"
  )
}, .options = furrr_options(seed = TRUE))
toc()

  bts_no_thres.max_recruitment <- map_dbl(bts_no_thres, get_max_value, column_name = "time_of_recruitment")
  bts_no_thres.max_index <- map_dbl(bts_no_thres, get_max_value, column_name = "index_tested")
  bts_no_thres.treatment_numbers <- map(bts_no_thres, treatment_distribution, column_name =
                                          "treatment") %>% bind_rows()
  bts_no_thres.treatment_by_random_numbers <- map(bts_no_thres, count_treatments_in_arm) %>% bind_rows()
  bts_no_thres.N <- sapply(bts_no_thres, nrow)

bts_no_thres.prev<-map_dbl(bts_no_thres, get_max_value, column_name = "p1")

  bts_no_thres.results <- data.frame(
    strategy = "bts_no_thres",
    prev1 = bts_no_thres.prev,
    max_recruiment = bts_no_thres.max_recruitment,
    max_index = bts_no_thres.max_index,
    bts_no_thres.treatment_numbers,
    bts_no_thres.treatment_by_random_numbers,
    N = bts_no_thres.N
  )

### min sample size with threshold, stop full baskets
cat("Generating Basket Trial data - min, stop full baskets \n")
tic()

bts_min_fullstop <- future_pmap(list(trial = comb$num_vec, prev = comb$row), function(trial, prev) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = N,
    threshold = threshold,
    stopfull = TRUE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = c(0, 0, 0),
    delta = c(0,0,0),
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "min"
  )
}, .options = furrr_options(seed = TRUE))
toc()

  bts_min_fullstop.max_recruitment <- map_dbl(bts_min_fullstop, get_max_value, column_name = "time_of_recruitment")
  bts_min_fullstop.max_index <- map_dbl(bts_min_fullstop, get_max_value, column_name = "index_tested")
  bts_min_fullstop.treatment_numbers <- map(bts_min_fullstop, treatment_distribution, column_name =
                                              "treatment") %>% bind_rows()
  bts_min_fullstop.treatment_by_random_numbers <- map(bts_min_fullstop, count_treatments_in_arm) %>% bind_rows()
  bts_min_fullstop.N <- sapply(bts_min_fullstop, nrow)
bts_min_fullstop.prev <- map_dbl(bts_min_fullstop, get_max_value, column_name = "p1")

  bts_min_fullstop.results <- data.frame(
    strategy = "bts_min_fullstop",
    prev1 = bts_min_fullstop.prev,
    max_recruiment = bts_min_fullstop.max_recruitment,
    max_index = bts_min_fullstop.max_index,
    bts_min_fullstop.treatment_numbers,
    bts_min_fullstop.treatment_by_random_numbers,
    N = bts_min_fullstop.N
  )

### min sample size with threshold, keep recruiting all
cat("Generating Basket Trial data - min, keep recruiting all \n")
tic()

bts_min_nofullstop <- future_pmap(list(trial = comb$num_vec, prev = comb$row), function(trial, prev) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = N,
    threshold = threshold,
    stopfull = FALSE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = c(0, 0, 0),
    delta = c(0, 0, 0),
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "min"
  )
}, .options = furrr_options(seed = TRUE))
toc()

  bts_min_nofullstop.max_recruitment <- map_dbl(bts_min_nofullstop, get_max_value, column_name = "time_of_recruitment")
  bts_min_nofullstop.max_index <- map_dbl(bts_min_nofullstop, get_max_value, column_name = "index_tested")
  bts_min_nofullstop.treatment_numbers <- map(bts_min_nofullstop, treatment_distribution, column_name =
                                                "treatment") %>% bind_rows()
  bts_min_nofullstop.treatment_numbers <- map(bts_min_nofullstop, treatment_distribution, column_name =
                                                "treatment") %>% bind_rows()
  bts_min_nofullstop.treatment_by_random_numbers <- map(bts_min_nofullstop, count_treatments_in_arm) %>% bind_rows()
  bts_min_nofullstop.N <- sapply(bts_min_nofullstop, nrow)

bts_min_nofullstop.prev <- map_dbl(bts_min_nofullstop, get_max_value, column_name = "p1")

  bts_min_nofullstop.results <- data.frame(
    strategy = "bts_min_nofullstop",
    prev1 = bts_min_nofullstop.prev,
    max_recruiment = bts_min_nofullstop.max_recruitment,
    max_index = bts_min_nofullstop.max_index,
    bts_min_nofullstop.treatment_numbers,
    bts_min_nofullstop.treatment_by_random_numbers,
    N = bts_min_nofullstop.N
  )

### max sample size with threshold
cat("Generating Basket Trial data - fixed max sample size \n")
tic()

bts_max <- future_pmap(list(trial = comb$num_vec, prev = comb$row), function(trial, prev) {
  simulate_single_trial_basket(
    trial = trial,
    h0 = h0,
    N = N,
    threshold = threshold,
    stopfull = FALSE,
    probabilities = prev,
    treatments = c("T1", "T2", "T3"),
    beta = c(0, 0, 0),
    delta = c(0,0,0),
    beta_Treat = 0,
    RR = 5 / monthfrac,
    recruitment = "max"
  )
}, .options = furrr_options(seed = TRUE))
toc()

  bts_max.max_recruitment <- map_dbl(bts_max, get_max_value, column_name = "time_of_recruitment")
  bts_max.max_index <- map_dbl(bts_max, get_max_value, column_name = "index_tested")
  bts_max.treatment_numbers <- map(bts_max, treatment_distribution, column_name =
                                     "treatment") %>% bind_rows()
  bts_max.treatment_by_random_numbers <- map(bts_max, count_treatments_in_arm) %>% bind_rows()
  bts_max.N <- sapply(bts_max, nrow)

  bts_max.prev<- map_dbl(bts_max, get_max_value, column_name = "p1")

  bts_max.results <- data.frame(
    strategy = "bts_max",
    prev1 = bts_max.prev,
    max_recruiment = bts_max.max_recruitment,
    max_index = bts_max.max_index,
    bts_max.treatment_numbers,
    bts_max.treatment_by_random_numbers,
    N = bts_max.N
  )

  results <- rbind(
    rct.results,
    bts_no_thres.results,
    bts_min_fullstop.results,
    bts_min_nofullstop.results,
    bts_max.results
  )

  generated_data <- list(
    list(
      method = "rct",
      data = rcts
    ),
    list(
      method = "basket_no_thres",
      data = bts_no_thres
    ),
    list(
      method = "baskets_min_fullstop",
      data = bts_min_fullstop
    ),
    list(
      method = "basket_min_nofullstop",
      data = bts_min_nofullstop
    ),
    list(
      method = "basket_max",
      data = bts_max
    )
  )

plan(sequential)

#-------------------------------------------------------------------------------

summary_results<-results%>%group_by(prev1, strategy)%>%
    summarise(max_index_mean=mean(max_index, rm.na=TRUE),
              recruitment_time_mean=mean(max_recruiment, rm.na=TRUE)/monthfrac,
              N_mean=mean(N, rm.na=TRUE),
              T1_prop_mean=mean(T1/N, rm.na=TRUE))%>%
    ungroup()%>%
  mutate(screened_max=ifelse(strategy=="rct", max_index_mean/2, max_index_mean))

index_plot<-ggplot(summary_results, aes(x = prev1, y = screened_max, color = strategy)) +
  geom_line(position=position_dodge2(width=0.025)) +
  labs(x=expression(p[1]), y="Total Number of Patients PDC-Screened",
       color="Recruitment:")+
  theme_bw()+
  scale_color_discrete(labels=c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
                              "Basket - No Restrictions", "RCT - No Restrictions"))+
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 2))

recruitment_plot<-ggplot(summary_results, aes(x = prev1, y = recruitment_time_mean, color = strategy)) +
  geom_line(position=position_dodge2(width=0.025)) +
  labs(x=expression(p[1]),  y="Last recruitment (months)",
       color="Recruitment:")+
  theme_bw()+
  scale_color_discrete(labels=c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
                                "Basket - No Restrictions", "RCT - No Restrictions"))+
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 2))

total_sample_size_plot<-ggplot(summary_results, aes(x = prev1, y = N_mean, color = strategy)) +
  geom_line(position=position_dodge2(width=0.025)) +
  labs(x=expression(p[1]),  y="Total Sample Size",
       color="Recruitment:")+
  theme_bw()+
  scale_color_discrete(labels=c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
                                "Basket - No Restrictions", "RCT - No Restrictions"))+
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 2))

observed_prev_plot<-ggplot(summary_results, aes(x = prev1, y = T1_prop_mean, color = strategy)) +
  geom_line() +
  labs(x=expression(p[1]),  y="Observed Prevalence of Treatment Subgroup S1",
       color="Recruitment:")+
  theme_bw()+
  scale_color_discrete(labels=c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
                                "Basket - No Restrictions", "RCT - No Restrictions"))+
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  coord_fixed(ratio = 1) +
  guides(color = guide_legend(nrow = 2))

ggarrange(recruitment_plot, total_sample_size_plot, index_plot, observed_prev_plot, common.legend = TRUE, legend="bottom",  font.label = list(size = 8))%>%
  ggsave(filename=paste(output_dir,"recruitment_plot.png", sep="/"), width=9, height=8)

ggarrange(recruitment_plot, observed_prev_plot, common.legend = TRUE, legend="bottom",  font.label = list(size = 8))%>%
  ggsave(filename=paste(output_dir,"recruitment_plot_presentation.png", sep="/"), width=10, height=4.5)

prev_plot<-prevalences %>% mutate(prob1 = p1) %>%
  pivot_longer(
    cols = c("p1", "p2", "p3"),
    names_to = "Treatment",
    values_to = "prob"
  ) %>%
  ggplot(., aes(x = prob1, y = prob, fill = Treatment)) + geom_area() +
  theme_classic()

ggsave(paste(output_dir, "plot_prev.png", sep = "/"), plot = prev_plot)

treatment_patients_plot <- results %>% select(strategy, T1, T2, T3, prev1) %>%
  group_by(prev1, strategy) %>%
  summarise(T1.m = mean(T1, na.rm=TRUE),
            T2.m = mean(T2, na.rm=TRUE),
            T3.m = mean(T3, na.rm=TRUE))  %>%
  ungroup() %>%
  pivot_longer(
    cols = c("T1.m", "T2.m", "T3.m"),
    names_to = "Treatment",
    values_to = "patients"
  ) %>%
  ggplot(., aes(x = prev1, y = patients, fill = Treatment)) +
  geom_area(alpha=0.8) +
  facet_wrap( ~ strategy, ncol=3, labeller = labeller(strategy =
                                                c("bts_max" = "Basket - Max",
                                                  "bts_min_nofullstop" = "Basket - Min without Stopping",
                                                  "bts_min_fullstop" = "Basket - Min with Stopping",
                                                  "bts_no_thres" = "Basket - No Restrictions",
                                                  "rct" = "RCT - No Restrictions")))+
  theme_bw()+
  labs(x=expression(p[1]), y="Patients in Trial", fill="Treatment Subgroup")+
  scale_fill_manual(labels=c("S1", "S2", "S3"), values=c("darkgoldenrod1", "dodgerblue", "mediumorchid"))+
  theme(legend.position = "bottom",
                                        legend.key.width = unit(0.5, "cm"),
                                        legend.key.size = unit(0.5, 'cm'),
                                        axis.title.x = element_text(size = 10),
                                        axis.text.x = element_text(size = 8),
                                        axis.title.y = element_text(size = 10), #change legend key width
                                        axis.text.y = element_text(size = 8),
                                        legend.title = element_text(size=10, hjust = 0), #change legend title font size
                                        legend.text = element_text(
                                          margin = margin(l=10, r = 10, unit = "pt")),
                                        legend.spacing.x = unit(0.5, "cm"),
                                        legend.box = "horizontal")

treatment_patients_plot_basket <- results %>%filter(strategy!="rct") %>% select(strategy, T1, T2, T3, prev1) %>%
  group_by(prev1, strategy) %>%
  summarise(T1.m = mean(T1, na.rm=TRUE),
            T2.m = mean(T2, na.rm=TRUE),
            T3.m = mean(T3, na.rm=TRUE)) %>%
  ungroup() %>%
  pivot_longer(
    cols = c("T1.m", "T2.m", "T3.m"),
    names_to = "Treatment",
    values_to = "patients"
  ) %>%
  ggplot(., aes(x = prev1, y = patients, fill = Treatment)) +
  geom_area(alpha=0.8) +
  facet_wrap( ~ strategy, ncol=2, labeller = labeller(strategy =
                                                        c("bts_max" = "Basket - Max",
                                                          "bts_min_nofullstop" = "Basket - Min without Stopping",
                                                          "bts_min_fullstop" = "Basket - Min with Stopping",
                                                          "bts_no_thres" = "Basket - No Restrictions",
                                                          "rct" = "RCT - No Restrictions")))+
  theme_bw()+
  labs(x="", y="Patients in Trial", fill="Treatment Subgroup")+
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal")+
  scale_fill_manual(labels=c("S1", "S2", "S3"), values=c("darkgoldenrod1", "dodgerblue", "mediumorchid"))

ggsave(paste(output_dir, "plot_pat_treatments.png", sep = "/"), plot = treatment_patients_plot, height=6, width=9)
ggsave(paste(output_dir, "plot_pat_treatments_baskets.png", sep = "/"), plot = treatment_patients_plot_basket, height=6, width=9)

max_T<-results %>%filter(strategy!="rct") %>% select(strategy, T1, T2, T3, prev1) %>%
  group_by(prev1, strategy) %>%
  summarise(T1.m = mean(T1),
            T2.m = mean(T2),
            T3.m = mean(T3))%>%
  ungroup()%>%rowwise()%>%
  mutate(total=sum(T1.m, T2.m, T3.m))%>%select(total)%>%max()

treatment_patients_plot_rct<-results %>%filter(strategy=="rct") %>% select(strategy, T1, T2, T3, prev1) %>%
  group_by(prev1, strategy) %>%
  summarise(T1.m = mean(T1),
            T2.m = mean(T2),
            T3.m = mean(T3)) %>%
  ungroup() %>%
  pivot_longer(
    cols = c("T1.m", "T2.m", "T3.m"),
    names_to = "Treatment",
    values_to = "patients"
  ) %>%
  ggplot(., aes(x = prev1, y = patients, fill = Treatment)) +
  geom_area() +
  facet_wrap( ~ strategy, ncol=2, labeller = labeller(strategy =
                                                        c("bts_max" = "Basket - Max",
                                                          "bts_min_nofullstop" = "Basket - Min without Stopping",
                                                          "bts_min_fullstop" = "Basket - Min with Stopping",
                                                          "bts_no_thres" = "Basket - No Restrictions",
                                                          "rct" = "RCT - No Restrictions")))+
  theme_bw()+
  labs(x="Prevalence of Treatment T1", y="Patients in Trial", fill="Treatment Subgroup")+
  scale_fill_manual(labels=c("S1", "S2", "S3"), values=c("darkgoldenrod1", "dodgerblue", "mediumorchid"))+
  ylim(0, max_T)

layout <- "
AAAA
AAAA
BBCC
"

plot_treatments_even<-treatment_patients_plot_basket + treatment_patients_plot_rct + guide_area() +
  plot_layout(guides = 'collect', design = layout, heights=c(0.875, 1))+
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 8))

ggsave(paste(output_dir, "plot_pat_treatments_even.png", sep = "/"), plot = plot_treatments_even, height=9, width=9)

plot_rel_imbalance<-results %>%
  mutate(rel_imbalance_T1 = (T1_1 - T1_0) / (T1_1 + T1_0)) %>%
  ggplot(aes(x = as.factor(prev1), y = rel_imbalance_T1, color = strategy, fill = strategy)) +
  geom_boxplot(alpha = 0.3, outlier.size = 0.5, position = position_dodge(width = 0.75), size=0.2) +
  labs(
    x = expression(p[1]),
    y = "Relative Randomization Imbalance in S1",
    color = "Recruitment:",
    fill = "Recruitment:"
  ) +
  theme_bw() +
  scale_color_discrete(
    labels = c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
               "Basket - No Restrictions", "RCT - No Restrictions")
  ) +
  scale_fill_discrete(
    labels = c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
               "Basket - No Restrictions", "RCT - No Restrictions")
  ) +
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

ggsave(paste(output_dir, "plot_rel_imbalance.png", sep = "/"), plot = plot_rel_imbalance, height=5, width=9)

plot_overall_rel_imbalance<-results %>%
  mutate(rel_imbalance_overall = ((T1_1 + T2_1 + T3_1) - (T1_0 + T2_0 + T3_0)) / ((T1_1 + T2_1 + T3_1) + (T1_0 + T2_0 + T3_0))) %>%
  ggplot(aes(x = as.factor(prev1), y = rel_imbalance_overall, color = strategy, fill = strategy)) +
  geom_boxplot(alpha = 0.3, outlier.size = 0.5, position = position_dodge(width = 0.75), size=0.2) +
  labs(
    x = expression(p[1]),
    y = "Overall Relative Randomization Imbalance",
    color = "Recruitment:",
    fill = "Recruitment:"
  ) +
  theme_bw() +
  scale_color_discrete(
    labels = c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
               "Basket - No Restrictions", "RCT - No Restrictions")
  ) +
  scale_fill_discrete(
    labels = c("Basket - Max", "Basket - Min with Stopping", "Basket - Min without Stopping",
               "Basket - No Restrictions", "RCT - No Restrictions")
  ) +
  theme(legend.position = "bottom",
        legend.key.width = unit(0.5, "cm"),
        legend.key.size = unit(0.5, 'cm'),
        axis.title.x = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_text(size = 10), #change legend key width
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size=10, hjust = 0), #change legend title font size
        legend.text = element_text(
          margin = margin(l=10, r = 10, unit = "pt")),
        legend.spacing.x = unit(0.5, "cm"),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

ggsave(paste(output_dir, "plot_rel_imbalance_overall.png", sep = "/"), plot = plot_overall_rel_imbalance, height=5, width=9)

#-------------------------------------------------------------------------------
# Save results and generated data
saveRDS(generated_data, file = paste(output_dir, "simulation_data.rds", sep = "/"))
write.csv(results, paste(output_dir, "simulation_results.csv", sep = "/"), row.names = FALSE)
