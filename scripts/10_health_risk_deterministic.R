#!/usr/bin/env Rscript
# ============================================================================
# 10_health_risk_deterministic.R — USEPA deterministic HRA (Table 4)
# Paper: Lana et al. ENVPOL v5, Section 3.5 and Supplementary Table S2
#
# Equations:
#   EC   = C × ET × EF × ED / (AT_nc × 24)        [μg m-3]
#   HQ   = EC / RfC
#   HI   = Σ HQ_i
#   LADD = C × ET × EF × ED / (AT_c × 24)         [μg m-3]
#   ELCR = LADD × IUR
#
# Parameters:
#   ET   = 24 h d-1 outdoor; 12 h d-1 indoor (NHAPS baseline)
#   EF   = 350 d yr-1
#   ED   = 40 yr
#   AT_nc = ED × 365
#   AT_c  = 76.3 × 365 (IBGE 2018)
#
# Toxicity (Table S2):
#   Al  RfC = 5.0   μg m-3        (ACGIH TLV proxy)
#   Cr  RfC = 0.1   μg m-3 (Cr particulate, USEPA RAIS 2020)
#       IUR = 2.0e-2 (μg m-3)^-1  (USEPA IRIS 2024 Cr(VI), lag = 0; ADAFs)
#   Mn  RfC = 0.05  μg m-3        (USEPA IRIS 1993)
#   Co  RfC = 0.006 μg m-3 ; IUR = 9.0e-3  (PPRTV 2008)
#   Ni  RfC = 0.014 μg m-3 ; IUR = 2.4e-4 (OEHHA/IRIS)
#   V   RfC = 0.1   μg m-3        (ATSDR MRL V2O5)
#
# Carcinogens computed (with IUR available, inhalation pathway): Cr, Co, Ni.
# Mn deliberately excluded from ELCR (no IUR; IARC Group 3).
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(jsonlite); library(writexl) })

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")

# ---------------------------------------------------------------------------
# Campaign means (μg m-3) — from Table 4 of the manuscript v5
# ---------------------------------------------------------------------------
C_out <- c(Al = 0.071, Cr = 0.003, Mn = 0.015, Co = 0.001, Ni = 0.001, V = 0.003)
C_in  <- c(Al = 0.049, Cr = 0.002, Mn = 0.015, Co = 0.001, Ni = 0.001, V = 0.003)

# ---------------------------------------------------------------------------
# Toxicity values (Supplementary Table S2 — final v5)
# ---------------------------------------------------------------------------
RfC <- c(Al = 5.0,   Cr = 0.1, Mn = 0.05, Co = 0.006, Ni = 0.014, V = 0.1)
IUR <- c(Al = NA,    Cr = 2.0e-2, Mn = NA, Co = 9.0e-3, Ni = 2.4e-4, V = NA)
# Note: Cr IUR applies to Cr(VI) only. Worst-case = 100% Cr(VI); realistic = 15%.

# ---------------------------------------------------------------------------
# Exposure parameters
# ---------------------------------------------------------------------------
EF_yr <- 350
ED    <- 40
LE    <- 76.3
AT_nc <- ED * 365
AT_c  <- LE * 365

ET_out <- 24
ET_in  <- 12

ec    <- function(C, ET) C * ET * EF_yr * ED / (AT_nc * 24)
ladd  <- function(C, ET) C * ET * EF_yr * ED / (AT_c  * 24)

hq_out <- ec(C_out, ET_out) / RfC
hq_in  <- ec(C_in,  ET_in)  / RfC

ladd_out <- ladd(C_out, ET_out)
ladd_in  <- ladd(C_in,  ET_in)

# ELCR scenarios for Cr
Cr_frac_worst    <- 1.00
Cr_frac_realist  <- 0.15
elcr <- function(LADD, frac_Cr = 1) {
  ADJ <- IUR
  ADJ["Cr"] <- IUR["Cr"] * frac_Cr
  LADD * ADJ
}
elcr_out_worst    <- elcr(ladd_out, Cr_frac_worst)
elcr_in_worst     <- elcr(ladd_in,  Cr_frac_worst)
elcr_out_realist  <- elcr(ladd_out, Cr_frac_realist)
elcr_in_realist   <- elcr(ladd_in,  Cr_frac_realist)

tab4 <- data.frame(
  Element = names(C_out),
  C_outdoor = C_out, C_indoor = C_in,
  RfC = RfC,
  HQ_outdoor = round(hq_out, 4),
  HQ_indoor  = round(hq_in,  4),
  IUR = IUR,
  ELCR_outdoor_worst   = signif(elcr_out_worst, 3),
  ELCR_indoor_worst    = signif(elcr_in_worst,  3),
  ELCR_outdoor_realist = signif(elcr_out_realist, 3),
  ELCR_indoor_realist  = signif(elcr_in_realist,  3)
)
print(tab4, row.names = FALSE)

HI_out      <- sum(hq_out, na.rm = TRUE)
HI_in       <- sum(hq_in,  na.rm = TRUE)
sum_elcr_w  <- sum(elcr_out_worst[c("Cr", "Co", "Ni")], na.rm = TRUE)
sum_elcr_r  <- sum(elcr_out_realist[c("Cr", "Co", "Ni")], na.rm = TRUE)
sum_elcr_in_w <- sum(elcr_in_worst[c("Cr", "Co", "Ni")], na.rm = TRUE)
sum_elcr_in_r <- sum(elcr_in_realist[c("Cr", "Co", "Ni")], na.rm = TRUE)

cat(sprintf("\nCumulative HI outdoor = %.3f | indoor = %.3f\n", HI_out, HI_in))
cat(sprintf("Cumulative ELCR (Cr+Co+Ni) outdoor worst = %.2e | realistic = %.2e\n",
            sum_elcr_w, sum_elcr_r))
cat(sprintf("Cumulative ELCR (Cr+Co+Ni) indoor  worst = %.2e | realistic = %.2e\n",
            sum_elcr_in_w, sum_elcr_in_r))

write_xlsx(tab4, file.path(PATHS$table_dir, "Table4_HRA_deterministic_v5.xlsx"))
write_json(list(
  table4 = tab4,
  cumulative = list(
    HI_outdoor = HI_out, HI_indoor = HI_in,
    ELCR_outdoor_worst    = sum_elcr_w,
    ELCR_outdoor_realist  = sum_elcr_r,
    ELCR_indoor_worst     = sum_elcr_in_w,
    ELCR_indoor_realist   = sum_elcr_in_r
  ),
  parameters = list(EF_yr = EF_yr, ED = ED, LE = LE, ET_out = ET_out, ET_in = ET_in)
), file.path(PATHS$json_dir, "10_HRA_deterministic.json"),
   pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Deterministic HRA saved ===\n")
