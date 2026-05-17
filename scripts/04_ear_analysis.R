#!/usr/bin/env Rscript
# ============================================================================
# 04_ear_analysis.R — Elevated Accumulation Ratio (EAR = C_indoor / C_outdoor)
# Paper: Lana et al. ENVPOL v5, Sections 3.1 and 3.4
#
# Reports for PM2.5 and BC:
#   - median, mean, geometric mean
#   - % of days with EAR > 1
#   - 5th, 95th percentiles
#   - Wilcoxon one-sample vs the null hypothesis EAR = 1 (log-EAR symmetric)
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite); library(writexl)
})

PATHS  <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA   <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
paired <- DATA$paired

ear_block <- function(num, den, label) {
  ear <- num / den
  ear <- ear[is.finite(ear) & ear > 0]
  q   <- quantile(ear, probs = c(0.05, 0.25, 0.50, 0.75, 0.95), names = FALSE)
  geo <- exp(mean(log(ear)))

  # Wilcoxon test against EAR = 1 (work in log-space, symmetric around 0)
  wt <- wilcox.test(log(ear), mu = 0, exact = FALSE)

  list(
    label = label, n = length(ear),
    mean = mean(ear), sd = sd(ear), median = q[3],
    geomean = geo,
    p5 = q[1], p25 = q[2], p75 = q[4], p95 = q[5],
    min = min(ear), max = max(ear),
    pct_above_1 = 100 * mean(ear > 1),
    pct_above_2 = 100 * mean(ear > 2),
    pct_above_5 = 100 * mean(ear > 5),
    wilcoxon_logEAR_V = unname(wt$statistic),
    wilcoxon_logEAR_p = wt$p.value
  )
}

pm <- ear_block(paired$pm25_in, paired$pm25_out, "EAR PM2.5")
bc <- ear_block(paired$bc_in,   paired$bc_out,   "EAR BC")

print_block <- function(x) {
  cat("\n", x$label, " (n = ", x$n, ")\n", sep = "")
  cat(sprintf("  mean = %.3f | median = %.3f | geomean = %.3f | sd = %.3f\n",
              x$mean, x$median, x$geomean, x$sd))
  cat(sprintf("  P5..P95 = [%.3f, %.3f] | range [%.3f, %.3f]\n",
              x$p5, x$p95, x$min, x$max))
  cat(sprintf("  %% > 1 = %.1f%% | %% > 2 = %.1f%% | %% > 5 = %.1f%%\n",
              x$pct_above_1, x$pct_above_2, x$pct_above_5))
  cat(sprintf("  Wilcoxon log(EAR)=0: V = %.1f, p = %.3g\n",
              x$wilcoxon_logEAR_V, x$wilcoxon_logEAR_p))
}
print_block(pm); print_block(bc)

# Export EAR daily series for openair Figure S3
ear_df <- paired %>%
  transmute(date = date, ear_pm25 = pm25_in / pm25_out,
            ear_bc = bc_in / bc_out)
write_xlsx(ear_df, file.path(PATHS$table_dir, "EAR_daily_v5.xlsx"))
write_json(list(pm25 = pm, bc = bc),
           file.path(PATHS$json_dir, "04_ear.json"),
           pretty = TRUE, auto_unbox = TRUE)
cat("\n=== EAR analysis saved ===\n")
