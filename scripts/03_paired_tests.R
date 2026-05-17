#!/usr/bin/env Rscript
# ============================================================================
# 03_paired_tests.R — Indoor vs outdoor paired comparisons
# Paper: Lana et al. ENVPOL v5, Section 3.1
#
# Reproduces:
#   - Shapiro-Wilk on indoor-outdoor differences
#   - Wilcoxon signed-rank (paired)
#   - Paired t-test (with bootstrap 95% CI)
#   - Rank-biserial r as non-parametric effect size
#   - Spearman ρ (daily I/O coherence) — PM2.5 and BC
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite); library(boot); library(rstatix)
})

PATHS  <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA   <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
paired <- DATA$paired
set.seed(42L)

# ----------------------------------------------------------------------------
# Helper: full paired-sample test bundle
# ----------------------------------------------------------------------------
paired_test_bundle <- function(out, ind, label) {
  out <- as.numeric(out); ind <- as.numeric(ind)
  ok  <- complete.cases(out, ind); out <- out[ok]; ind <- ind[ok]
  diff <- ind - out

  # Normality
  sw <- shapiro.test(diff)

  # Wilcoxon signed-rank
  wt <- wilcox.test(ind, out, paired = TRUE, conf.int = TRUE, exact = FALSE)

  # Rank-biserial effect size from Wilcoxon (effectsize package)
  rb <- tryCatch(
    effectsize::rank_biserial(ind, out, paired = TRUE, ci = 0.95),
    error = function(e) NULL
  )

  # Paired t-test (for symmetry with the manuscript narrative)
  tt <- t.test(ind, out, paired = TRUE, conf.level = 0.95)

  # Bootstrap CI on the mean difference (10 000 replicates)
  b_stat <- function(d, i) mean(d[i])
  b <- boot(diff, b_stat, R = 10000L)
  ci_boot <- boot.ci(b, type = "perc")$percent[4:5]

  # Spearman ρ (daily coherence)
  sp <- suppressWarnings(cor.test(out, ind, method = "spearman", exact = FALSE))

  list(
    label = label, n = length(diff),
    mean_out  = mean(out),    mean_in    = mean(ind),
    mean_diff = mean(diff),   median_diff = median(diff),
    shapiro_W = unname(sw$statistic), shapiro_p = sw$p.value,
    wilcoxon_V = unname(wt$statistic), wilcoxon_p = wt$p.value,
    wilcoxon_CI95 = as.numeric(wt$conf.int),
    rank_biserial_r = if (!is.null(rb)) rb$r_rank_biserial else NA_real_,
    rb_CI95 = if (!is.null(rb)) c(rb$CI_low, rb$CI_high) else c(NA, NA),
    t_stat = unname(tt$statistic), t_df = unname(tt$parameter),
    t_p = tt$p.value, t_CI95 = as.numeric(tt$conf.int),
    boot_mean_diff_CI95 = as.numeric(ci_boot),
    spearman_rho = unname(sp$estimate), spearman_p = sp$p.value
  )
}

# ----------------------------------------------------------------------------
# PM2.5 and BC paired tests
# ----------------------------------------------------------------------------
pm25 <- paired_test_bundle(paired$pm25_out, paired$pm25_in, "PM2.5 indoor-outdoor")
bc   <- paired_test_bundle(paired$bc_out,   paired$bc_in,   "BC indoor-outdoor")

print_block <- function(x) {
  cat("\n--- ", x$label, " ---\n", sep = "")
  cat(sprintf("n = %d  | mean out = %.3f, mean in = %.3f  | Δ = %.3f\n",
              x$n, x$mean_out, x$mean_in, x$mean_diff))
  cat(sprintf("Shapiro-Wilk on diffs: W = %.4f, p = %.3g\n",
              x$shapiro_W, x$shapiro_p))
  cat(sprintf("Wilcoxon signed-rank : V = %.1f, p = %.3g  | 95%% CI [%.3f, %.3f]\n",
              x$wilcoxon_V, x$wilcoxon_p, x$wilcoxon_CI95[1], x$wilcoxon_CI95[2]))
  cat(sprintf("Rank-biserial r      : %.3f  (95%% CI [%.3f, %.3f])\n",
              x$rank_biserial_r, x$rb_CI95[1], x$rb_CI95[2]))
  cat(sprintf("Paired t-test        : t(%g) = %.3f, p = %.3g  | 95%% CI [%.3f, %.3f]\n",
              x$t_df, x$t_stat, x$t_p, x$t_CI95[1], x$t_CI95[2]))
  cat(sprintf("Bootstrap mean-Δ CI95: [%.3f, %.3f]\n",
              x$boot_mean_diff_CI95[1], x$boot_mean_diff_CI95[2]))
  cat(sprintf("Spearman ρ (I-O)     : %.3f, p = %.3g\n",
              x$spearman_rho, x$spearman_p))
}
print_block(pm25); print_block(bc)

write_json(list(pm25 = pm25, bc = bc),
           file.path(PATHS$json_dir, "03_paired_tests.json"),
           pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Paired tests saved ===\n")
