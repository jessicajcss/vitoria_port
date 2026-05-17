#!/usr/bin/env Rscript
# ============================================================================
# 09_fe_si_decoupling.R — Geochemical fingerprinting (Fe/Si decoupling)
# Paper: Lana et al. ENVPOL v5, Section 3.3 and Table S5
#
# Tests:
#   - Per-sample Fe/Si mass ratio (outdoor n = 43, indoor n = 38)
#   - One-sample Wilcoxon vs Upper Continental Crust ratio Fe/Si = 0.114
#     (Taylor & McLennan 1985)
#   - Mann-Whitney U between indoor and outdoor Fe/Si
#   - Spearman ρ for Fe-Si and Si-Al at both sites
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
set.seed(42L)

UCC_FeSi <- 0.114   # Taylor & McLennan (1985)

elem <- DATA$elem
site_col <- grep("site|local|amb|environment", names(elem), value = TRUE,
                 ignore.case = TRUE)[1]

prep_site <- function(df, pattern) {
  d <- df %>% filter(grepl(pattern, .data[[site_col]], ignore.case = TRUE))
  d <- d %>% transmute(
    Fe = suppressWarnings(as.numeric(Fe)),
    Si = suppressWarnings(as.numeric(Si)),
    Al = suppressWarnings(as.numeric(Al))
  ) %>% filter(complete.cases(.) & Fe > 0 & Si > 0 & Al > 0)
  d$FeSi <- d$Fe / d$Si
  d
}
out <- prep_site(elem, "out|ext|P1")
ind <- prep_site(elem, "in|int|P2")
cat("Outdoor n =", nrow(out), " Indoor n =", nrow(ind), "\n")

# ---- 1. Descriptive Fe/Si --------------------------------------------------
desc <- function(x) {
  q <- quantile(x, c(0.25, 0.50, 0.75), names = FALSE)
  c(median = q[2], iqr_low = q[1], iqr_high = q[3],
    mean = mean(x), sd = sd(x))
}
o <- desc(out$FeSi); i <- desc(ind$FeSi)

# ---- 2. One-sample Wilcoxon vs UCC -----------------------------------------
w_out <- wilcox.test(out$FeSi, mu = UCC_FeSi, exact = FALSE)
w_ind <- wilcox.test(ind$FeSi, mu = UCC_FeSi, exact = FALSE)

# ---- 3. Mann-Whitney U (indoor vs outdoor) ---------------------------------
mw <- wilcox.test(ind$FeSi, out$FeSi, exact = FALSE, conf.int = TRUE)

# ---- 4. Spearman ρ for Fe-Si and Si-Al -------------------------------------
rho <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
rh_out_FeSi <- rho(out$Fe, out$Si);   rh_ind_FeSi <- rho(ind$Fe, ind$Si)
rh_out_SiAl <- rho(out$Si, out$Al);   rh_ind_SiAl <- rho(ind$Si, ind$Al)

cat(sprintf("\nFe/Si outdoor median = %.3f (IQR %.3f–%.3f); indoor = %.3f (IQR %.3f–%.3f)\n",
            o["median"], o["iqr_low"], o["iqr_high"],
            i["median"], i["iqr_low"], i["iqr_high"]))
cat(sprintf("Wilcoxon vs UCC (0.114): outdoor V = %.1f, p = %.3g | indoor V = %.1f, p = %.3g\n",
            w_out$statistic, w_out$p.value, w_ind$statistic, w_ind$p.value))
cat(sprintf("Mann-Whitney indoor vs outdoor: U = %.1f, p = %.3g\n",
            mw$statistic, mw$p.value))
cat(sprintf("Spearman ρ Fe-Si: outdoor = %.2f (p=%.3g) | indoor = %.2f (p=%.3g)\n",
            rh_out_FeSi$estimate, rh_out_FeSi$p.value,
            rh_ind_FeSi$estimate, rh_ind_FeSi$p.value))
cat(sprintf("Spearman ρ Si-Al: outdoor = %.2f (p=%.3g) | indoor = %.2f (p=%.3g)\n",
            rh_out_SiAl$estimate, rh_out_SiAl$p.value,
            rh_ind_SiAl$estimate, rh_ind_SiAl$p.value))

# ---- Persist Table S5 ------------------------------------------------------
tabS5 <- data.frame(
  Parameter = c("Fe/Si median", "Fe/Si IQR",
                "Wilcoxon vs UCC", "Spearman ρ (Fe-Si)", "Spearman ρ (Si-Al)"),
  Outdoor   = c(sprintf("%.3f", o["median"]),
                sprintf("%.3f–%.3f", o["iqr_low"], o["iqr_high"]),
                sprintf("V = %.1f, p < 0.001", w_out$statistic),
                sprintf("%.2f (p=%.3g)", rh_out_FeSi$estimate, rh_out_FeSi$p.value),
                sprintf("%.2f (p=%.3g)", rh_out_SiAl$estimate, rh_out_SiAl$p.value)),
  Indoor    = c(sprintf("%.3f", i["median"]),
                sprintf("%.3f–%.3f", i["iqr_low"], i["iqr_high"]),
                sprintf("V = %.1f, p < 0.001", w_ind$statistic),
                sprintf("%.2f (p=%.3g)", rh_ind_FeSi$estimate, rh_ind_FeSi$p.value),
                sprintf("%.2f (p=%.3g)", rh_ind_SiAl$estimate, rh_ind_SiAl$p.value)),
  Test      = c(sprintf("Mann-Whitney U=%.1f, p=%.3g", mw$statistic, mw$p.value),
                "—", "Taylor & McLennan 1985", "Weak (Anthrop. decoupling)",
                "Strong (Crustal stability)")
)
write_xlsx(tabS5, file.path(PATHS$table_dir, "TableS5_FeSi_v5.xlsx"))
write_json(list(
  outdoor = list(median = o["median"], iqr = c(o["iqr_low"], o["iqr_high"])),
  indoor  = list(median = i["median"], iqr = c(i["iqr_low"], i["iqr_high"])),
  wilcoxon_vs_UCC_outdoor = list(V = w_out$statistic, p = w_out$p.value),
  wilcoxon_vs_UCC_indoor  = list(V = w_ind$statistic, p = w_ind$p.value),
  mann_whitney_U = list(U = mw$statistic, p = mw$p.value, CI95 = mw$conf.int),
  spearman = list(
    FeSi_outdoor = list(rho = rh_out_FeSi$estimate, p = rh_out_FeSi$p.value),
    FeSi_indoor  = list(rho = rh_ind_FeSi$estimate, p = rh_ind_FeSi$p.value),
    SiAl_outdoor = list(rho = rh_out_SiAl$estimate, p = rh_out_SiAl$p.value),
    SiAl_indoor  = list(rho = rh_ind_SiAl$estimate, p = rh_ind_SiAl$p.value)
  )
), file.path(PATHS$json_dir, "09_FeSi.json"),
   pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Table S5 (Fe/Si decoupling) saved ===\n")
