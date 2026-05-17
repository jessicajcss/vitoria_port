#!/usr/bin/env Rscript
# ============================================================================
# run_all.R — Master orchestrator
# Paper: Lana et al. ENVPOL v5 (Tubarão Port PM2.5)
#
# Runs every analysis module in dependency order. Use this to reproduce the
# full statistical pipeline reported in the manuscript.
# ============================================================================
options(warn = 1)
scripts <- c(
  "00_setup.R",
  "01_data_load.R",
  "02_descriptive_stats.R",
  "03_paired_tests.R",
  "04_ear_analysis.R",
  "05_enrichment_factor.R",
  "06_apca_outdoor.R",
  "07_apca_indoor.R",
  "08_apca_bootstrap.R",
  "09_fe_si_decoupling.R",
  "10_health_risk_deterministic.R",
  "11_health_risk_montecarlo.R",
  "12_openair_plots.R",
  "13_precipitation_analysis.R",
  "14_sensitivity_analysis.R"
)

here <- normalizePath(dirname(sys.frame(1)$ofile %||%
                                "/Users/lucasrover/paper-julia-revisao/scripts_v5"))
setwd(here)

for (s in scripts) {
  cat("\n", strrep("=", 70), "\nRunning ", s, "\n", strrep("=", 70), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ source(s, echo = FALSE, encoding = "UTF-8"); TRUE },
                 error = function(e) { message("FAILED: ", e$message); FALSE })
  cat(sprintf("[%s] %s — %.1fs\n", ifelse(ok, "OK", "ERR"), s,
              as.numeric(Sys.time() - t0, units = "secs")))
}
cat("\n=== All scripts attempted ===\n")
