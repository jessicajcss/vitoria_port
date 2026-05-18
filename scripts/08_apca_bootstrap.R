#!/usr/bin/env Rscript
# ============================================================================
# 08_apca_bootstrap.R — Bootstrap Procrustes stability for APCA loadings
# Paper: Lana et al. ENVPOL v5, Section 2.5
#
# Method:
#   - B = 1000 bootstrap resamples of rows
#   - Re-fit Varimax-rotated PCA on each resample
#   - Align rotated loadings to the original solution via Procrustes rotation
#     (vegan::procrustes), preserving column signs and order
#   - Report retention rate per variable per factor:
#         retention_jk = mean( |L_jk(b)| > 0.5  for b = 1..B )
#
# Reproduces the bootstrap statistic mentioned in §2.5 (e.g. "RC1: Al, Si, Ti,
# Ca > 94% outdoor"; "RC2 (Mass, BC) > 85%").
# ============================================================================
suppressPackageStartupMessages({
  library(psych); library(vegan); library(dplyr); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
set.seed(42L)

run_bootstrap <- function(rds_path, label, B = 1000L) {
  obj <- readRDS(rds_path)
  X   <- obj$X
  Z   <- scale(X)
  k   <- ncol(obj$pca$weights)

  L0 <- unclass(obj$pca$loadings)            # reference loadings
  retain <- array(0, dim = c(ncol(Z), k),
                  dimnames = list(colnames(Z),
                                  colnames(L0)))

  for (b in seq_len(B)) {
    idx <- sample(seq_len(nrow(Z)), replace = TRUE)
    Zb  <- scale(X[idx, , drop = FALSE])
    fit <- tryCatch(
      psych::principal(Zb, nfactors = k, rotate = "varimax", scores = FALSE),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    Lb <- unclass(fit$loadings)
    # Procrustes alignment Lb -> L0 (orthogonal rotation matrix)
    proc <- vegan::procrustes(L0, Lb, scale = FALSE)
    Lb_aligned <- Lb %*% proc$rotation
    # Sign reconciliation per column (flip if anti-correlated with reference)
    for (j in seq_len(k)) {
      if (sum(L0[, j] * Lb_aligned[, j]) < 0) Lb_aligned[, j] <- -Lb_aligned[, j]
    }
    retain <- retain + (abs(Lb_aligned) > 0.5)
  }
  retain_pct <- 100 * retain / B
  list(label = label, B = B, retention_pct = retain_pct, L0 = L0)
}

out  <- run_bootstrap(file.path(PATHS$out_dir, "apca_outdoor.rds"),
                     "Outdoor")
ind  <- run_bootstrap(file.path(PATHS$out_dir, "apca_indoor.rds"),
                     "Indoor")

print_retain <- function(x) {
  cat("\n--- ", x$label, " | B = ", x$B, " ---\n", sep = "")
  print(round(x$retention_pct, 1))
}
print_retain(out); print_retain(ind)

write_xlsx(list(
  Outdoor_loadings  = data.frame(Variable = rownames(out$L0), out$L0),
  Outdoor_retention = data.frame(Variable = rownames(out$retention_pct), out$retention_pct),
  Indoor_loadings   = data.frame(Variable = rownames(ind$L0),  ind$L0),
  Indoor_retention  = data.frame(Variable = rownames(ind$retention_pct), ind$retention_pct)
), file.path(PATHS$table_dir, "APCA_bootstrap_retention_v5.xlsx"))

write_json(list(outdoor = out$retention_pct, indoor = ind$retention_pct),
           file.path(PATHS$json_dir, "08_apca_bootstrap.json"),
           pretty = TRUE, auto_unbox = TRUE)

cat("\n=== APCA bootstrap Procrustes saved ===\n")
