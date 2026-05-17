#!/usr/bin/env Rscript
# ============================================================================
# 14_sensitivity_analysis.R — Time-activity sensitivity (24h/24h scenario)
# Paper: Lana et al. ENVPOL v5, Section 3.5
#
# The base case uses 24 h outdoor / 12 h indoor (NHAPS US time-activity
# defaults; Klepeis et al. 2001). Brazilian tropical apartment residents
# plausibly accrue longer indoor exposure because of semi-enclosed
# balconies (varandas) that function as hybrid indoor–outdoor environments.
#
# This script:
#   - Recomputes cumulative HI under 24 h / 24 h normalisation
#   - Reports the proportional change in indoor HI under each ET scenario
#   - Generates a tornado plot (HI sensitivity to ET_indoor)
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite); library(writexl); library(ggplot2)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")

C_in  <- c(Al = 0.049, Cr = 0.002, Mn = 0.015, Co = 0.001, Ni = 0.001, V = 0.003)
RfC   <- c(Al = 5.0,   Cr = 0.1,   Mn = 0.05,  Co = 0.006, Ni = 0.014, V = 0.1)
EF_yr <- 350; ED <- 40; AT_nc <- ED * 365

ec <- function(C, ET) C * ET * EF_yr * ED / (AT_nc * 24)

# ----------------------------------------------------------------------------
# Sweep ET_indoor from 6 to 24 hours; tabulate HI
# ----------------------------------------------------------------------------
ET_seq <- seq(6, 24, by = 2)
hi_curve <- sapply(ET_seq, function(et) sum(ec(C_in, et) / RfC))
df <- data.frame(ET_indoor_h = ET_seq, HI_indoor = round(hi_curve, 3))
print(df, row.names = FALSE)

# Base scenarios reported in the paper
HI_12h <- sum(ec(C_in, 12) / RfC)
HI_24h <- sum(ec(C_in, 24) / RfC)
cat(sprintf("\nHI indoor @ ET = 12 h (NHAPS):  %.3f\n", HI_12h))
cat(sprintf("HI indoor @ ET = 24 h (norm.):  %.3f\n", HI_24h))
cat(sprintf("Indoor HI increases by %.1f%% under 24 h normalisation\n",
            100 * (HI_24h - HI_12h) / HI_12h))

# ----------------------------------------------------------------------------
# Tornado plot: per-element HQ at 12 h vs 24 h
# ----------------------------------------------------------------------------
hq12 <- ec(C_in, 12) / RfC
hq24 <- ec(C_in, 24) / RfC
tornado <- data.frame(Element = names(C_in),
                      HQ_12h  = round(hq12, 4),
                      HQ_24h  = round(hq24, 4),
                      Delta   = round(hq24 - hq12, 4))
tornado <- tornado[order(-tornado$Delta), ]
print(tornado, row.names = FALSE)

p <- ggplot(tornado, aes(x = reorder(Element, Delta))) +
  geom_segment(aes(xend = Element, y = HQ_12h, yend = HQ_24h),
               colour = "grey60", size = 2) +
  geom_point(aes(y = HQ_12h), colour = "#1f77b4", size = 3) +
  geom_point(aes(y = HQ_24h), colour = "#d62728", size = 3) +
  coord_flip() + theme_minimal(base_size = 12) +
  labs(x = NULL, y = "Hazard Quotient",
       title = "Indoor HQ sensitivity — ET 12 h vs 24 h",
       caption = "blue = NHAPS 12 h baseline | red = 24 h normalisation")
ggsave(file.path(PATHS$fig_dir, "Sensitivity_HQ_indoor_ET.png"),
       p, width = 7, height = 5, dpi = 300)

write_xlsx(list(Tornado = tornado, ET_sweep = df),
           file.path(PATHS$table_dir, "Sensitivity_ET_v5.xlsx"))
write_json(list(
  HI_12h = HI_12h, HI_24h = HI_24h,
  pct_increase_24h = 100 * (HI_24h - HI_12h) / HI_12h,
  tornado = tornado, ET_sweep = df
), file.path(PATHS$json_dir, "14_sensitivity.json"),
   pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Sensitivity analysis saved ===\n")
