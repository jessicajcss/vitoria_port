#!/usr/bin/env Rscript
# ============================================================================
# 11_health_risk_montecarlo.R — Monte Carlo HRA (10 000 iterations)
# Paper: Lana et al. ENVPOL v5, Section 3.5 and Supplementary Table S6
#
# Input distributions (Table S6):
#   Elemental concentrations: log-normal, element-specific CV
#     Al (50%), Cr (60%), Mn (55%), Co (50%), Ni (50%), V (60%)
#   Exposure parameters: triangular
#     ED (30, 40, 50) yr      — exposure duration
#     EF (300, 350, 365) d   — exposure frequency
#     LT (70, 76.3, 82) yr   — life expectancy (mode at IBGE 2018)
#     Cr(VI) fraction (0.05, 0.15, 0.33) — speciation
#
# Outputs:
#   - Per-element HQ distributions (P5, median, P95)
#   - Cumulative HI distribution
#   - ELCR distributions (realistic, Cr-fraction sampled; conservative 100%)
#   - Probability that HI > 1; probability that ELCR > 1e-5 and > 1e-4
# ============================================================================
suppressPackageStartupMessages({
  library(mc2d); library(EnvStats); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
set.seed(42L)

N_SIM <- 10000L

# Campaign means (μg m-3) and CVs
mu  <- c(Al = 0.071, Cr = 0.003, Mn = 0.015, Co = 0.001, Ni = 0.001, V = 0.003)
cv  <- c(Al = 0.50,  Cr = 0.60,  Mn = 0.55,  Co = 0.50,  Ni = 0.50,  V = 0.60)
RfC <- c(Al = 5.0,   Cr = 0.1,   Mn = 0.05,  Co = 0.006, Ni = 0.014, V = 0.1)
IUR <- c(Cr = 2.0e-2, Co = 9.0e-3, Ni = 2.4e-4)   # only carcinogens with IUR

# Log-normal parameters from arithmetic mean + CV
lnorm_params <- function(m, cvv) {
  sig2 <- log(1 + cvv^2)
  mulog <- log(m) - sig2 / 2
  list(meanlog = mulog, sdlog = sqrt(sig2))
}

# Sample concentrations
C_mc <- sapply(names(mu), function(e) {
  p <- lnorm_params(mu[e], cv[e])
  rlnorm(N_SIM, p$meanlog, p$sdlog)
})

# Triangular exposure parameters
ED <- EnvStats::rtri(N_SIM, min = 30,  max = 50,  mode = 40)
EF <- EnvStats::rtri(N_SIM, min = 300, max = 365, mode = 350)
LT <- EnvStats::rtri(N_SIM, min = 70,  max = 82,  mode = 76.3)
crVI_frac <- EnvStats::rtri(N_SIM, min = 0.05, max = 0.33, mode = 0.15)

# Indoor: ET = 12 h; Outdoor: ET = 24 h. Time-normalised joint exposure:
ET_out <- 24; ET_in <- 12
AT_nc <- ED * 365

# Exposure concentration EC (μg m-3)
ec <- function(C, ET) C * ET * EF * ED / (AT_nc * 24)

HQ_out <- sapply(names(mu), function(e) ec(C_mc[, e], ET_out) / RfC[e])
HQ_in  <- sapply(names(mu), function(e) ec(C_mc[, e], ET_in)  / RfC[e])

HI_out <- rowSums(HQ_out)
HI_in  <- rowSums(HQ_in)

# Carcinogens
AT_c   <- LT * 365
ladd   <- function(C, ET) C * ET * EF * ED / (AT_c * 24)
ELCR_realist <- ladd(C_mc[, "Cr"], ET_out) * IUR["Cr"] * crVI_frac +
                ladd(C_mc[, "Co"], ET_out) * IUR["Co"] +
                ladd(C_mc[, "Ni"], ET_out) * IUR["Ni"]
ELCR_worst   <- ladd(C_mc[, "Cr"], ET_out) * IUR["Cr"] +
                ladd(C_mc[, "Co"], ET_out) * IUR["Co"] +
                ladd(C_mc[, "Ni"], ET_out) * IUR["Ni"]

# Summarise
qsum <- function(x) c(P5 = quantile(x, 0.05),
                      median = median(x),
                      mean = mean(x),
                      P95 = quantile(x, 0.95))

hq_summary <- t(apply(HQ_out, 2, qsum))
cat("HQ outdoor element-wise (P5 | median | mean | P95):\n")
print(round(hq_summary, 4))

cat(sprintf("\nCumulative HI outdoor: median = %.3f | P5-P95 = [%.3f, %.3f] | P(HI>1) = %.2f%%\n",
            median(HI_out), quantile(HI_out, 0.05), quantile(HI_out, 0.95),
            100 * mean(HI_out > 1)))
cat(sprintf("Cumulative HI indoor : median = %.3f | P5-P95 = [%.3f, %.3f]\n",
            median(HI_in),  quantile(HI_in, 0.05),  quantile(HI_in, 0.95)))

cat(sprintf("\nELCR realistic: median = %.2e | P5-P95 = [%.2e, %.2e] | P(>1e-5) = %.1f%% | P(>1e-4) = %.1f%%\n",
            median(ELCR_realist), quantile(ELCR_realist, 0.05), quantile(ELCR_realist, 0.95),
            100 * mean(ELCR_realist > 1e-5), 100 * mean(ELCR_realist > 1e-4)))
cat(sprintf("ELCR worst-case: median = %.2e | P5-P95 = [%.2e, %.2e] | P(>1e-5) = %.1f%% | P(>1e-4) = %.1f%%\n",
            median(ELCR_worst), quantile(ELCR_worst, 0.05), quantile(ELCR_worst, 0.95),
            100 * mean(ELCR_worst > 1e-5), 100 * mean(ELCR_worst > 1e-4)))

# Persist
mc_table <- data.frame(
  variable = c(paste0("HQ_outdoor_", names(mu)),
               "HI_outdoor", "HI_indoor",
               "ELCR_realistic", "ELCR_worst_case"),
  P5     = c(apply(HQ_out, 2, quantile, 0.05),
             quantile(HI_out, 0.05), quantile(HI_in, 0.05),
             quantile(ELCR_realist, 0.05), quantile(ELCR_worst, 0.05)),
  median = c(apply(HQ_out, 2, median),
             median(HI_out), median(HI_in),
             median(ELCR_realist), median(ELCR_worst)),
  mean   = c(apply(HQ_out, 2, mean),
             mean(HI_out), mean(HI_in),
             mean(ELCR_realist), mean(ELCR_worst)),
  P95    = c(apply(HQ_out, 2, quantile, 0.95),
             quantile(HI_out, 0.95), quantile(HI_in, 0.95),
             quantile(ELCR_realist, 0.95), quantile(ELCR_worst, 0.95))
)
write_xlsx(mc_table, file.path(PATHS$table_dir, "TableS6_MonteCarlo_v5.xlsx"))

write_json(list(
  n_sim = N_SIM, seed = 42,
  summary = mc_table,
  prob = list(
    HI_outdoor_gt1 = mean(HI_out > 1),
    HI_indoor_gt1  = mean(HI_in  > 1),
    ELCR_realistic_gt_1e5 = mean(ELCR_realist > 1e-5),
    ELCR_realistic_gt_1e4 = mean(ELCR_realist > 1e-4),
    ELCR_worst_gt_1e5     = mean(ELCR_worst   > 1e-5),
    ELCR_worst_gt_1e4     = mean(ELCR_worst   > 1e-4)
  )
), file.path(PATHS$json_dir, "11_HRA_montecarlo.json"),
   pretty = TRUE, auto_unbox = TRUE)

saveRDS(list(HQ_out = HQ_out, HQ_in = HQ_in,
             HI_out = HI_out, HI_in = HI_in,
             ELCR_realist = ELCR_realist, ELCR_worst = ELCR_worst,
             crVI_frac = crVI_frac),
        file.path(PATHS$out_dir, "mc_v5.rds"))

cat("\n=== Monte Carlo HRA saved ===\n")
