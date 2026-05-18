#!/usr/bin/env Rscript
# ============================================================================
# 07_apca_indoor.R — Absolute Principal Component Analysis (APCA), indoor
# Paper: Lana et al. ENVPOL v5, Section 3.3 and Supplementary Table S4
#
# Indoor solution is reported as EXPLORATORY in the manuscript (n = 38,
# samples-to-variables ratio 2.9:1, KMO = 0.62 > 0.60 threshold).
# Same algorithm as 06_apca_outdoor.R.
# ============================================================================
suppressPackageStartupMessages({
  library(psych); library(dplyr); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
set.seed(42L)

TARGET_VARS <- c("Mass", "BC", "Si", "Al", "Ca", "Ti", "K", "Mn", "Fe",
                 "V", "Pb", "S", "Zn")

elem <- DATA$elem
site_col <- grep("site|local|amb|environment", names(elem), value = TRUE,
                 ignore.case = TRUE)[1]
indoor <- elem %>%
  filter(grepl("in|int|P2", .data[[site_col]], ignore.case = TRUE))

X <- indoor[, intersect(TARGET_VARS, names(indoor)), drop = FALSE]
X <- as.data.frame(lapply(X, function(v) suppressWarnings(as.numeric(v))))
X <- X[complete.cases(X), ]
cat("Indoor n =", nrow(X), " | variables:", paste(names(X), collapse = ", "), "\n")

Z <- scale(X)
kmo <- psych::KMO(Z)
bartlett <- psych::cortest.bartlett(cor(Z), n = nrow(Z))
cat(sprintf("KMO = %.3f | Bartlett chi2 = %.2f, p = %.3g\n",
            kmo$MSA, bartlett$chisq, bartlett$p.value))
if (kmo$MSA < 0.60) warning("KMO < 0.60 — sampling adequacy questionable.")

N_FACTORS <- 5L
pca <- psych::principal(Z, nfactors = N_FACTORS, rotate = "varimax",
                        scores = TRUE, n.obs = nrow(Z))
loadings <- unclass(pca$loadings)
print(round(loadings, 3))

mu <- attr(Z, "scaled:center"); sigma <- attr(Z, "scaled:scale")
Z0_raw <- -mu / sigma
W <- pca$weights
APCS <- as.matrix(pca$scores) - matrix(rep(as.numeric(Z0_raw %*% W),
                                            each = nrow(Z)),
                                       ncol = N_FACTORS)

fit <- lm(X$Mass ~ APCS)
print(summary(fit))

b <- coef(fit)
src_contrib_mean <- b[-1] * colMeans(APCS)
mass_mean <- mean(X$Mass)
src_pct   <- 100 * src_contrib_mean / mass_mean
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

write_xlsx(list(
  Loadings = data.frame(Variable = rownames(loadings), loadings),
  Variance = data.frame(metric = rownames(pca$Vaccounted), pca$Vaccounted),
  Contributions = contrib_tab,
  Regression = data.frame(term = names(coef(fit)),
                          estimate = coef(fit),
                          se = sqrt(diag(vcov(fit))),
                          t = summary(fit)$coefficients[, "t value"],
                          p = summary(fit)$coefficients[, "Pr(>|t|)"])
), file.path(PATHS$table_dir, "TableS4_APCA_indoor_v5.xlsx"))

write_json(list(
  n = nrow(Z),
  kmo_overall = kmo$MSA,
  bartlett_chi2 = bartlett$chisq, bartlett_df = bartlett$df, bartlett_p = bartlett$p.value,
  variance_explained = pca$Vaccounted,
  r_squared = summary(fit)$r.squared,
  adj_r_squared = summary(fit)$adj.r.squared,
  contributions = contrib_tab,
  note = "Indoor solution is exploratory (n=38, samples-to-vars 2.9:1)."
), file.path(PATHS$json_dir, "07_apca_indoor.json"),
   pretty = TRUE, auto_unbox = TRUE)

saveRDS(list(pca = pca, APCS = APCS, fit = fit, X = X),
        file.path(PATHS$out_dir, "apca_indoor.rds"))

cat("\n=== APCA indoor saved ===\n")
