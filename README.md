# Dynamic borrowing in basket trials with a time-to-event endpoint

R code of the simulation study: data generation, analysis methods, simulation scripts and the scripts for the figures. Results are not part of the repository; all scripts write them to `results/`.

<!-- TODO: paper title, authors, link, licence -->

## Structure

| Folder             | Content                                                                                                                                               |
| ------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| `data_generating/` | Generate basket trials and RCTs                                                                                                                       |
| `analysis/`        | Analysis methods: dynamic borrowing, permutation tests, pooled, individual and shared control                                                         |
| `utils/`           | Packages and helper functions                                                                                                                         |
| `config/`          | Input parameters of each simulation; `config/hpc/` is for the HPC runs                                                                                |
| `simulation/`      | Scripts that run the simulations and the case study; `simulation/hpc/` is for the HPC runs                                                            |
| `plots/`           | Scripts that create the figures and tables                                                                                                            |
| `results/`         | Output folder for simulation results, figures and tables (created by the scripts, not part of the repository) |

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

Run everything from the repository root (open `DB_in_TTE.Rproj`). `utils/__init__.R` installs missing packages; `ggh4x` and `here` are also needed. The figure scripts read the simulation results, which are not included in the repository (see [Result files](#result-files)).

| Command | Output |
|---|---|
| `quarto render plots/joint_plots.qmd` | `results/plots_paper/joint/`, `rejection_rates_*.csv`, `results/tables_paper/` |
| `Rscript plots/joint_figures_rct.R` | `results/plots_paper/joint_rct/` |
| `Rscript plots/joint_db_supplement.R` | `results/plots_paper/supplement_db/` |
| `Rscript plots/recruitment.R` | `results/plots_paper/recruitment/` |
| `quarto render plots/sample_size_variation.qmd` | `results/sample_size_variation/` (also reruns the power calibration); needs `results/sample_size_hpc/`, created by `Rscript plots/prepare_sample_size_hpc.R` from the full HPC files |

`joint_plots.qmd` needs the reduced 20,000-trial results in `results/prevalence_hpc/` (prevalence varied) and `results/hr_hpc/` (treatment effect varied); `Rscript plots/prepare_hr_hpc.R` creates the latter from the full HPC output.

## Rerun the simulations

Start with the critical values for dynamic borrowing: all simulation scripts and the case study read them from `results/db_cv/cv_for_prev_with_adjusted_weights/`.

| Command | Output |
|---|---|
| `Rscript simulation/db_cv_prev.R` | Critical values for dynamic borrowing (one-sided 5% level; run first) |
| `Rscript simulation/run_simulation.R config/input_simulation_analysis_1a.R` | Prevalence varied (same for the other scenarios) |
| `Rscript simulation/run_simulation_hr_new_v2.R config/input_simulation_analysis_1a_hr.R` | Treatment effect varied |
| `Rscript simulation/run_simulation_db_tuning_parameters.R config/input_simulation_db_tuning_15.R FALSE` | Tuning of gamma and lambda (`TRUE` = stratified baseline) |
| `Rscript simulation/run_simulation_recruitment.R config/input_simulation_analysis_1.R` | Recruitment |
| `Rscript simulation/run_individual_analysis_paper_cv.R` | Case study (`results/individual_analysis/`) |

### HPC runs (Slurm)

The `combined_iterations_*.rds` files come from `simulation/hpc/`. Each task ID is one simulated trial with its own seed, saved as one `.rds` file. Single trials can be reproduced without Slurm:

```
Rscript simulation/hpc/run_simulation_hpc.R config/hpc/input_simulation_analysis_1a_sample_size_hpc.R 1
```

| Script | Purpose |
|---|---|
| `run_simulation_hpc.R` | All analysis methods, basket trial |
| `run_simulation_hpc_perm.R` | Permutation tests at both lambdas, basket trial |
| `run_simulation_hpc_rct_perm.R` | Permutation tests at both lambdas, randomisation across the overall population |
| `shell.sh` | Slurm job script |
| `hpc_helpers.R` | Logging and analysis helpers shared by the three `run_simulation_hpc*.R` scripts |

| Results | Input file in `config/hpc/` |
|---|---|
| `prevalence_hpc/` | `input_simulation_analysis_*_prev_hpc.R` |
| `sample_size_variation/` | `input_simulation_analysis_*_sample_size_hpc.R` |
| `simulation_analysis_1a/` | `first_runs/input_1a_prev_2000perm.R` |
| `simulation_analysis_{1b,2a,3a}/` | `input_simulation_analysis_*_prev_hpc.R` with `NSim = 2000` and `n_permutation = 2000` |
| `*_hr/` (`_relabel`) | As `first_runs/input_*_hr_progn_10perm.R`, without prognostic effects and with 1,000 permutations |
| `*_hr_heterog/` (`_progn`) | `first_runs/input_*_hr_progn_10perm.R` |
| `simulation_analysis_2a_hr_heterog/` (`_progn_perm`) | `first_runs/input_2a_hr_progn_1000perm.R` |

`shell.sh` runs `ITERS` consecutive simulation IDs per array task and expects `CONFIG`, `ITERS`, `N` and `OFFSET` as environment variables, for example

```
sbatch --array=1-480 --time=01:30:00 \
  --export=ALL,CONFIG=config/hpc/input_simulation_analysis_1a_prev_hpc.R,OFFSET=0,ITERS=50,N=280000 \
  simulation/hpc/shell.sh
```

Each simulation ID writes one result file; these were combined into one data set per setting before plotting.

## Result files

The simulation results are not part of this repository. <!-- TODO: add link to the data archive (e.g. Zenodo) or 'available from the authors on request' --> The table lists the files the figure scripts expect in `results/`.

| Files in `results/` | Trials per setting | Permutations |
|---|---|---|
| `prevalence_hpc/`, `hr_hpc/`, `sample_size_hpc/` | 20,000 | - |
| `simulation_analysis_{1a,2a,3a}/simulation_results.csv.gz` (now only used for `joint_rct/`) | 10,000 | - |
| `simulation_analysis_1b/` and `*_heterog/simulation_results.csv.gz` (now only used for `joint_rct/`) | 20,000 | - |
| `*_hr/simulation_results_all_new.csv.gz` | 2,000 | - |
| `simulation_analysis_{1a,1b,2a,3a}/combined_iterations_*.rds` | 1,991 to 2,000 | 2,000 |
| `*_hr/combined_iterations_*_relabel.rds` | 4,000 (two runs of 2,000) | 1,000 |
| `*_hr_heterog/combined_iterations_*_progn.rds` | 2,000 | 10 |
| `simulation_analysis_2a_hr_heterog/combined_iterations_170926_progn_perm.rds` | 1,998 to 2,000 | 1,000 |
| `sample_size_variation/*/combined_iterations_*.rds` (old runs, no longer used) | 2,000 (global null 5,000) | 2 (permutation results not used) |
| `db_tuning/summary_db_tuning.csv` | 10,000 | - |

The `.csv.gz` files contain one row per trial and method, reduced to the columns used for the figures. Estimates and bias are rounded to 5 decimals. Generated trial data and the raw tuning results are not included because of their size.
