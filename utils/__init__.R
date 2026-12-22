## =============================================================================
## utils/__init__.R
##
## Install (if missing) and load all packages used in the project.
## Sourced at the start of every simulation and plotting script.
## =============================================================================

packages <- c(
  "rlang",
  "ggplot2",
  "survival",
  "nph",
  "gtsummary",
  "survminer",
  "ggsurvfit",
  "parallel",
  "MASS",
  "Matrix",
  "pbmcapply",
  "ggpubr",
  "tidyverse",
  "glmnet",
  "rpact",
  "purrr",
  "future",
  "furrr",
  "tictoc",
  "numbers",
  "future.apply",
  "data.table",
  "patchwork",
  "progressr",
  "nph"
)

# Install packages not yet installed
installed_packages <- packages %in% rownames(installed.packages())
if (any(installed_packages == FALSE)) {
  install.packages(packages[!installed_packages])
}

# Packages loading
invisible(lapply(packages, library, character.only = TRUE))
