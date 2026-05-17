#!/usr/bin/env Rscript
# ============================================================================
# 12_openair_plots.R — Wind/percentile/bivariate polar plots
# Paper: Lana et al. ENVPOL v5
#
# Outputs:
#   Fig 1B  — Wind rose (May–October 2019)
#   Fig 4A  — Bivariate polar plot, PM2.5
#   Fig 4B  — Bivariate polar plot, BC
#   Fig 5   — Polar plots Fe, Mn, Pb, Zn, S, V
#   Fig S1  — Pollution rose, daily PM2.5 above 5 μg m-3
#   Fig S2  — Percentile rose, BC
#   Fig S4  — 90th percentile bivariate polar plot for PM2.5
#   Fig S5  — Percentile rose, PM2.5
#
# Wind data: hourly INMET A612 paired with the daily concentration
# (each hourly wind vector carries the corresponding 24-h sample, §2.5).
# ============================================================================
suppressPackageStartupMessages({
  library(openair); library(dplyr); library(lubridate); library(ggplot2)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))

meteo  <- DATA$meteo
paired <- DATA$paired

# ----------------------------------------------------------------------------
# Helper: pair hourly meteo with daily concentration (24-h integrated)
# ----------------------------------------------------------------------------
pair_hourly_daily <- function(meteo, conc_daily, conc_col) {
  m <- meteo
  m$day <- as.Date(m$date)
  d <- data.frame(day = conc_daily$date,
                  conc = conc_daily[[conc_col]])
  merge(m, d, by = "day", all.x = FALSE) %>%
    select(date, ws, wd, conc) %>%
    rename(!!conc_col := conc)
}

# ----------------------------------------------------------------------------
# Fig 1B — Wind rose
# ----------------------------------------------------------------------------
png(file.path(PATHS$fig_dir, "Fig1B_wind_rose.png"),
    width = 1800, height = 1800, res = 300)
windRose(meteo, ws = "ws", wd = "wd",
         angle = 22.5, paddle = FALSE,
         main = "Vitória — May–October 2019")
dev.off()

# ----------------------------------------------------------------------------
# Fig 4A / 4B — Bivariate polar plots PM2.5 and BC
# ----------------------------------------------------------------------------
pm_pair <- pair_hourly_daily(meteo, paired %>% select(date, pm25_out),
                             "pm25_out")
bc_pair <- pair_hourly_daily(meteo, paired %>% select(date, bc_out),
                             "bc_out")

png(file.path(PATHS$fig_dir, "Fig4A_polar_PM25.png"),
    width = 1800, height = 1800, res = 300)
polarPlot(pm_pair, pollutant = "pm25_out",
          main = expression("(A) PM"[2.5]*" — outdoor"),
          key.position = "right",
          statistic = "mean")
dev.off()

png(file.path(PATHS$fig_dir, "Fig4B_polar_BC.png"),
    width = 1800, height = 1800, res = 300)
polarPlot(bc_pair, pollutant = "bc_out",
          main = "(B) Black Carbon — outdoor",
          key.position = "right",
          statistic = "mean")
dev.off()

# ----------------------------------------------------------------------------
# Fig S1 — pollutionRose (frequency of PM2.5 > 5 μg m-3)
# ----------------------------------------------------------------------------
png(file.path(PATHS$fig_dir, "FigS1_pollution_rose_PM25_5.png"),
    width = 1800, height = 1800, res = 300)
pollutionRose(pm_pair, pollutant = "pm25_out",
              breaks = c(0, 5, 10, 15, 25, 60),
              main = expression("PM"[2.5]*" daily means above WHO annual guideline"))
dev.off()

# ----------------------------------------------------------------------------
# Fig S5 — percentileRose PM2.5
# ----------------------------------------------------------------------------
png(file.path(PATHS$fig_dir, "FigS5_percentile_rose_PM25.png"),
    width = 1800, height = 1800, res = 300)
percentileRose(pm_pair, pollutant = "pm25_out",
               percentile = c(10, 25, 50, 75, 90, 95),
               main = expression("PM"[2.5]*" percentile rose"))
dev.off()

# ----------------------------------------------------------------------------
# Fig S2 — percentileRose BC
# ----------------------------------------------------------------------------
png(file.path(PATHS$fig_dir, "FigS2_percentile_rose_BC.png"),
    width = 1800, height = 1800, res = 300)
percentileRose(bc_pair, pollutant = "bc_out",
               percentile = c(10, 25, 50, 75, 90, 95),
               main = "Black Carbon percentile rose")
dev.off()

# ----------------------------------------------------------------------------
# Fig S4 — 90th percentile bivariate polar plot for PM2.5
# ----------------------------------------------------------------------------
png(file.path(PATHS$fig_dir, "FigS4_polar_PM25_p90.png"),
    width = 1800, height = 1800, res = 300)
polarPlot(pm_pair, pollutant = "pm25_out",
          statistic = "percentile", percentile = 90,
          main = expression("PM"[2.5]*" 90th percentile polar plot"),
          key.position = "right")
dev.off()

# ----------------------------------------------------------------------------
# Fig 5 — polar plots for trace elements
# Requires per-day elemental concentrations: try to derive from the EDXRF
# matrix if it carries a 'date' column.
# ----------------------------------------------------------------------------
elem <- DATA$elem
if (!is.null(elem) && "date" %in% tolower(names(elem))) {
  date_col <- grep("^date$", names(elem), ignore.case = TRUE, value = TRUE)[1]
  elem_daily <- elem %>%
    mutate(day = as.Date(.data[[date_col]])) %>%
    group_by(day) %>%
    summarise(across(c(Fe, Mn, Pb, Zn, S, V), ~ mean(suppressWarnings(as.numeric(.x)),
                                                       na.rm = TRUE)),
              .groups = "drop")
  el_pair <- meteo %>%
    mutate(day = as.Date(date)) %>%
    inner_join(elem_daily, by = "day")

  for (el in c("Fe", "Mn", "Pb", "Zn", "S", "V")) {
    png(file.path(PATHS$fig_dir, sprintf("Fig5_polar_%s.png", el)),
        width = 1600, height = 1600, res = 300)
    polarPlot(el_pair, pollutant = el,
              main = sprintf("Bivariate polar plot — %s", el),
              key.position = "right", statistic = "mean")
    dev.off()
  }
} else {
  warning("EDXRF sheet does not expose a 'date' column — Fig 5 polar plots skipped.")
}

cat("\n=== openair figures saved in: ", PATHS$fig_dir, " ===\n")
