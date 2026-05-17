#!/usr/bin/env Rscript
# ============================================================================
# 02_descriptive_stats.R — Table 1: descriptive statistics for PM2.5 and BC
# Paper: Lana et al. ENVPOL v5, Section 3.1
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(jsonlite); library(writexl) })

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))
paired <- DATA$paired

describe_one <- function(x, label) {
  x <- x[!is.na(x)]
  q <- quantile(x, probs = c(0.25, 0.50, 0.75), names = FALSE)
  data.frame(
    variable = label,
    n        = length(x),
    mean     = round(mean(x), 3),
    sd       = round(sd(x), 3),
    median   = round(q[2], 3),
    p25      = round(q[1], 3),
    p75      = round(q[3], 3),
    iqr      = round(q[3] - q[1], 3),
    min      = round(min(x), 3),
    max      = round(max(x), 3),
    geomean  = round(exp(mean(log(x[x > 0]))), 3)
  )
}

tab1 <- bind_rows(
  describe_one(paired$pm25_out, "PM2.5 Outdoor (P1)"),
  describe_one(paired$pm25_in,  "PM2.5 Indoor  (P2)"),
  describe_one(paired$bc_out,   "BC Outdoor (P1)"),
  describe_one(paired$bc_in,    "BC Indoor  (P2)")
)

print(tab1, row.names = FALSE)

write_xlsx(tab1, file.path(PATHS$table_dir, "Table1_descriptive_PM25_BC.xlsx"))
write_json(tab1, file.path(PATHS$json_dir, "02_descriptive.json"),
           pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Table 1 saved ===\n")
