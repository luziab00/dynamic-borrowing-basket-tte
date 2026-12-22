# Dynamic borrowing in basket trials with a time-to-event endpoint

Code for the paper

> Luzia Berchtold, Anna Berghoff and Franz König. *Frequentist Dynamic Borrowing in Two-Arm Basket Trials: Evaluating Subgroup Effects with Time-to-Event Endpoints.*


The repository contains the R code of the simulation study: data generation, analysis methods, simulation scripts and the scripts for the figures and tables. Simulation results are not part of the repository; all scripts write them to `results/`.

## Requirements

- R and, for the `.qmd` files, [Quarto](https://quarto.org)
- R packages: `utils/__init__.R` loads the packages used by the simulation and analysis code and installs missing ones. The figure scripts also need `ggh4x` and `here`.
- The 20,000-trial simulations were run on a Slurm cluster (see [HPC runs](#hpc-runs-slurm)); single trials can be run locally.

## Structure

| Folder             | Content                                                                                                                                               |
| ------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| `data_generating/` | Generate basket trials and RCTs                                                                                                                       |
| `analysis/`        | Analysis methods: dynamic borrowing, permutation tests, pooled, individual and shared control                                                         |
| `utils/`           | Packages and helper functions                                                                                                                         |
| `config/`          | Input parameters of each simulation; `config/hpc/` is for the HPC runs                                                                                |
| `simulation/`      | Scripts that run the simulations and the case study; `simulation/hpc/` is for the HPC runs                                                            |
| `plots/`           | Scripts that create the figures and tables                                                                                                            |
| `results/`         | Output folder for simulation results, figures and tables (created by the scripts, not part of the repository)                                       |

## Scenarios

| Code | Scenario | Baskets with an effect |
|---|---|---|
| `1b` | Global null | none |
| `3a` | Single alternative | B1 |
| `2a` | Partial alternative | B1, B2 |
| `1a` | Global alternative | B1, B2, B3 |

`_heterog` means prognostic differences between baskets, `_hr` means the treatment effect is varied instead of the prevalence.
In the code, baskets are called `T1`, `T2`, `T3`. Result columns without a suffix refer to B1, `_T2` to B2 and `_T3` to B3.
Methods starting with `bts_` are for the basket trial, those starting with `rct_` for randomisation across the overall population.

## Recreate the figures

Run everything from the repository root (open `DB_in_TTE.Rproj`). The figure scripts read the simulation results, which are not included in the repository (see [Result files](#result-files)).

| Command | Output |
|---|---|
| `quarto render plots/joint_plots.qmd` | `results/plots_paper/joint/`, `rejection_rates_*.csv`, `results/tables_paper/` |
| `Rscript plots/joint_figures_rct.R` | `results/plots_paper/joint_rct/` |
| `Rscript plots/joint_db_supplement.R` | `results/plots_paper/supplement_db/` |
| `Rscript plots/recruitment.R` | `results/plots_paper/recruitment/` |
| `quarto render plots/sample_size_variation.qmd` | `results/sample_size_variation/` (also reruns the power calibration) |

`joint_plots.qmd` and `sample_size_variation.qmd` read reduced versions of the 20,000-trial HPC results: one `.csv.gz` file per scenario in `results/prevalence_hpc/` (prevalence varied), `results/hr_hpc/` (treatment effect varied) and `results/sample_size_hpc/` (sample size varied). `Rscript plots/prepare_hr_hpc.R` and `Rscript plots/prepare_sample_size_hpc.R` create the last two from the combined HPC output; set `hpc_dir` at the top of each script to the folder that contains it. The prevalence files were reduced the same way; that step is not included as a separate script.

## Rerun the simulations

Start with the critical values for dynamic borrowing: all simulation scripts and the case study read them from `results/db_cv/cv_for_prev_with_adjusted_weights/`.

| Command | Output |
|---|---|
| `Rscript simulation/db_cv_prev.R` | Critical values for dynamic borrowing (one-sided 5% level; run first) |
| `Rscript simulation/run_simulation.R config/input_simulation_analysis_1a.R` | Prevalence varied (same for the other scenarios) |
| `Rscript simulation/run_simulation_hr_new_v2.R config/input_simulation_analysis_1a_hr.R` | Treatment effect varied |
| `Rscript simulation/run_simulation_db_tuning_parameters.R config/input_simulation_db_tuning_15.R FALSE` | Tuning of gamma and lambda (`TRUE` = stratified baseline) |
| `Rscript simulation/run_simulation_recruitment.R config/input_simulation_analysis_1.R` | Recruitment |
| `Rscript simulation/run_individual_analysis_paper_cv.R` | Case study (`results/individual_analysis/`); simulates its reference distributions on the first run and caches them in `results/individual_analysis/cv_reference/` |

