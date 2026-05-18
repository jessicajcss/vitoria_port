#!/usr/bin/env Rscript
# ============================================================================
# 06_apca_outdoor.R — Absolute Principal Component Analysis (APCA), outdoor
# Paper: Lana et al. ENVPOL v5, Section 3.3 and Supplementary Table S3
#
# Workflow (Thurston & Spengler 1985; Polezer et al. 2018):
#   1. Z-score normalisation of elemental matrix (n × p)
#   2. KMO + Bartlett sphericity tests
#   3. PCA with Varimax rotation
#   4. Compute Absolute Principal Component Scores (APCS):
#         APCS_i = Z_i - Z_0    where Z_0 is the score of an artificial
#         "zero" sample whose standardised elemental values equal
#         -mean(X_j) / sd(X_j) for every element j.
#   5. Multiple linear regression: PM2.5_mass = b0 + Σ b_k · APCS_k
#      Source-specific contribution (μg m-3) per sample = b_k · APCS_k,
#      campaign mean contribution = b_k · mean(APCS_k).
# ============================================================================
suppressPackageStartupMessages({
  library(psych); library(dplyr); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
set.seed(42L)

# ----------------------------------------------------------------------------
# Choose the 13 variables used in the manuscript: Mass, BC, Si, Al, Ca, Ti,
# K, Mn, Fe, V, Pb, S, Zn
# ----------------------------------------------------------------------------
TARGET_VARS <- c("Mass", "BC", "Si", "Al", "Ca", "Ti", "K", "Mn", "Fe",
                 "V", "Pb", "S", "Zn")

elem <- DATA$elem
if (is.null(elem)) stop("Elemental matrix not loaded; rerun 01_data_load.R after fixing the EDXRF sheet name.")

# Heuristic to subset outdoor samples
site_col <- grep("site|local|amb|environment", names(elem), value = TRUE,
                 ignore.case = TRUE)[1]
outdoor <- elem %>%
  filter(grepl("out|ext|P1", .data[[site_col]], ignore.case = TRUE))

X <- outdoor[, intersect(TARGET_VARS, names(outdoor)), drop = FALSE]
X <- as.data.frame(lapply(X, function(v) suppressWarnings(as.numeric(v))))
X <- X[complete.cases(X), ]
cat("Outdoor n =", nrow(X), " | variables:", paste(names(X), collapse = ", "), "\n")

# ----------------------------------------------------------------------------
# Sampling adequacy
# ----------------------------------------------------------------------------
Z <- scale(X)
kmo <- psych::KMO(Z)
bartlett <- psych::cortest.bartlett(cor(Z), n = nrow(Z))
cat(sprintf("KMO (overall) = %.3f | Bartlett chi2 = %.2f, df = %d, p = %.3g\n",
            kmo$MSA, bartlett$chisq, bartlett$df, bartlett$p.value))

# ----------------------------------------------------------------------------
# Varimax-rotated PCA — retain components with eigenvalue > 1 (Kaiser);
# the manuscript reports a 5-factor outdoor solution.
# ----------------------------------------------------------------------------
N_FACTORS <- 5L
pca <- psych::principal(Z, nfactors = N_FACTORS, rotate = "varimax",
                        scores = TRUE, n.obs = nrow(Z))
loadings <- unclass(pca$loadings)
print(round(loadings, 3))
cat("Variance explained (cumulative %):\n")
print(round(pca$Vaccounted * 100, 2))

# ----------------------------------------------------------------------------
# APCS — Thurston & Spengler (1985)
# ----------------------------------------------------------------------------
# Standardised "zero sample": Z_0,j = (0 - mean_j) / sd_j = -mean_j / sd_j
mu <- attr(Z, "scaled:center")
sigma <- attr(Z, "scaled:scale")
Z0_raw <- -mu / sigma                          # length p
# Project Z0 onto the rotated factor space using the same scoring matrix as
# psych::principal. The psych object stores weights in `weights`.
W <- pca$weights                               # p × k
APCS <- as.matrix(pca$scores) - matrix(rep(as.numeric(Z0_raw %*% W),
                                            each = nrow(Z)),
                                       ncol = N_FACTORS)

# Regression on Mass
mass <- X$Mass
fit  <- lm(mass ~ APCS)
print(summary(fit))

# Source contributions in μg m-3
b <- coef(fit)
src_contrib_mean <- b[-1] * colMeans(APCS)
mass_mean <- mean(mass)
src_pct <- 100 * src_contrib_mean / mass_mean
unresolved_mean <- mass_mean - sum(src_contrib_mean)

contrib_tab <- data.frame(
  RC = names(src_contrib_mean),
  Contribution_ug_m3 = round(unname(src_contrib_mean), 3),
  Percent_of_mass    = round(unname(src_pct), 1)
)
contrib_tab <- rbind(contrib_tab,
                     data.frame(RC = "Unresolved",
                                Contribution_ug_m3 = round(unresolved_mean, 3),
                                Percent_of_mass    = round(100 * unresolved_mean / mass_mean, 1)))
print(contrib_tab, row.names = FALSE)

# ----------------------------------------------------------------------------
# Persist outputs
# ----------------------------------------------------------------------------
write_xlsx(list(
  Loadings = data.frame(Variable = rownames(loadings), loadings),
  Variance = data.frame(metric = rownames(pca$Vaccounted), pca$Vaccounted),
  Contributions = contrib_tab,
  Regression = data.frame(term = names(coef(fit)),
                          estimate = coef(fit),
                          se = sqrt(diag(vcov(fit))),
                          t = summary(fit)$coefficients[, "t value"],
                          p = summary(fit)$coefficients[, "Pr(>|t|)"])
), file.path(PATHS$table_dir, "TableS3_APCA_outdoor_v5.xlsx"))

write_json(list(
  n = nrow(Z),
  kmo_overall = kmo$MSA,
  bartlett_chi2 = bartlett$chisq, bartlett_df = bartlett$df, bartlett_p = bartlett$p.value,
  variance_explained = pca$Vaccounted,
  r_squared = summary(fit)$r.squared,
  adj_r_squared = summary(fit)$adj.r.squared,
  contributions = contrib_tab
), file.path(PATHS$json_dir, "06_apca_outdoor.json"),
   pretty = TRUE, auto_unbox = TRUE)

saveRDS(list(pca = pca, APCS = APCS, fit = fit, X = X),
        file.path(PATHS$out_dir, "apca_outdoor.rds"))

cat("\n=== APCA outdoor saved ===\n")
