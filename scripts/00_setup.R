#!/usr/bin/env Rscript
# ============================================================================
# 00_setup.R — Package installation and global configuration
# Paper: Lana et al. ENVPOL v5 (Tubarão Port PM2.5)
# ============================================================================

PKGS <- c(
  # I/O
  "readxl", "writexl", "jsonlite",
  # Data manipulation
  "dplyr", "tidyr", "lubridate",
  # Stats — paired tests, effect sizes, correlations
  "rstatix", "effectsize", "coin", "boot",
  # PCA / receptor modelling
  "psych", "GPArotation", "vegan",
  # Visualisation
  "ggplot2", "openair", "scales", "patchwork", "ggrepel",
  # Risk assessment / Monte Carlo
  "mc2d", "EnvStats", "truncnorm",
  # Reporting
  "knitr"
)

cat("Installing missing packages...\n")
to_install <- setdiff(PKGS, rownames(installed.packages()))
if (length(to_install) > 0) {
  install.packages(to_install, repos = "https://cloud.r-project.org",
                   dependencies = TRUE, Ncpus = 4)
}

cat("\nLoading packages...\n")
invisible(lapply(PKGS, function(p) suppressPackageStartupMessages(library(p, character.only = TRUE))))

# ----------------------------------------------------------------------------
# Global paths
# ----------------------------------------------------------------------------
PATHS <- list(
  data_dir   = "/Users/lucasrover/Downloads",
  data_main  = "/Users/lucasrover/Downloads/1. Dados Experimentais Organizados 24_03.xlsx",
  data_meteo = "/Users/lucasrover/Downloads/DADOS DE METEOROLOGIA ELEMENTOS - para rosa e concentração.xlsx",
  out_dir    = "/Users/lucasrover/paper-julia-revisao/output_v5",
  fig_dir    = "/Users/lucasrover/paper-julia-revisao/output_v5/figures",
  json_dir   = "/Users/lucasrover/paper-julia-revisao/output_v5/json",
  table_dir  = "/Users/lucasrover/paper-julia-revisao/output_v5/tables"
)
for (p in PATHS[grep("dir$", names(PATHS))]) dir.create(p, recursive = TRUE, showWarnings = FALSE)

# Save paths for downstream scripts
saveRDS(PATHS, file.path(PATHS$out_dir, ".paths.rds"))

# ----------------------------------------------------------------------------
# Global seed
# ----------------------------------------------------------------------------
SEED <- 42L
set.seed(SEED)

cat("\n=== Setup complete ===\n")
cat("R version:", R.version.string, "\n")
cat("Seed     :", SEED, "\n")
cat("Output   :", PATHS$out_dir, "\n")
