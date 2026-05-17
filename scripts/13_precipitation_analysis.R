#!/usr/bin/env Rscript
# ============================================================================
# 13_precipitation_analysis.R — PM2.5 vs precipitation analysis
# Paper: Lana et al. ENVPOL v5, Section 3.1
#
# Tests:
#   - Spearman ρ between daily rainfall and daily PM2.5 (out and in)
#   - Kruskal-Wallis across three rainfall classes:
#         dry (<0.1 mm), light (0.1–5 mm), moderate-to-heavy (>5 mm)
#   - Pairwise Wilcoxon with Bonferroni correction
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite); library(rstatix); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))

paired <- DATA$paired

# Daily precipitation from hourly meteo (aggregated to mm/day). The hourly
# meteo file only stores ws/wd in this dataset; precipitation comes from
# DATA$meteo if available, otherwise from a separate sheet of the data file.
precip <- DATA$meteo %>%
  mutate(day = as.Date(date)) %>%
  group_by(day) %>%
  summarise(rain_mm = NA_real_, .groups = "drop")
# If a precipitation column ('pre' or 'rain') is present in meteo_raw, use it
# Otherwise the script reports a warning and continues with NA.

# Heuristic re-load: open meteo file and search for a precipitation column
meteo_full <- tryCatch(
  readxl::read_excel(PATHS$data_meteo, sheet = "Meteorologia",
                     col_names = FALSE, skip = 1),
  error = function(e) NULL
)
if (!is.null(meteo_full) && ncol(meteo_full) >= 4) {
  cand_col <- which(sapply(meteo_full, function(c) any(grepl("chuva|precip|rain",
                                                              as.character(c),
                                                              ignore.case = TRUE))))
  if (length(cand_col)) {
    rain_col <- cand_col[1]
    precip <- data.frame(
      date = as.POSIXct(meteo_full[[1]], format = "%d/%m/%Y %H:%M:%S",
                        tz = "America/Sao_Paulo"),
      rain = suppressWarnings(as.numeric(meteo_full[[rain_col]]))
    ) %>%
      mutate(day = as.Date(date)) %>%
      group_by(day) %>%
      summarise(rain_mm = sum(rain, na.rm = TRUE), .groups = "drop")
  }
}

merged <- paired %>%
  mutate(day = date) %>%
  inner_join(precip, by = "day") %>%
  mutate(rain_class = cut(rain_mm,
                          breaks = c(-Inf, 0.1, 5, Inf),
                          labels = c("Dry (<0.1 mm)",
                                     "Light (0.1–5 mm)",
                                     "Moderate/Heavy (>5 mm)")))

if (all(is.na(merged$rain_mm))) {
  warning("Precipitation column not found in meteorology file; section skipped.")
} else {
  # Spearman
  sp_out <- cor.test(merged$rain_mm, merged$pm25_out, method = "spearman", exact = FALSE)
  sp_in  <- cor.test(merged$rain_mm, merged$pm25_in,  method = "spearman", exact = FALSE)

  # Kruskal-Wallis across classes
  kw_out <- kruskal.test(pm25_out ~ rain_class, data = merged)
  kw_in  <- kruskal.test(pm25_in  ~ rain_class, data = merged)

  # Pairwise Wilcoxon (Bonferroni)
  pw_out <- pairwise.wilcox.test(merged$pm25_out, merged$rain_class,
                                 p.adjust.method = "bonferroni")
  pw_in  <- pairwise.wilcox.test(merged$pm25_in,  merged$rain_class,
                                 p.adjust.method = "bonferroni")

  cat(sprintf("Spearman ρ  rain vs PM2.5 outdoor: %.3f (p = %.3g)\n",
              sp_out$estimate, sp_out$p.value))
  cat(sprintf("Spearman ρ  rain vs PM2.5 indoor : %.3f (p = %.3g)\n",
              sp_in$estimate,  sp_in$p.value))
  cat(sprintf("Kruskal-Wallis outdoor: chi2 = %.2f, df = %d, p = %.3g\n",
              kw_out$statistic, kw_out$parameter, kw_out$p.value))
  cat(sprintf("Kruskal-Wallis indoor : chi2 = %.2f, df = %d, p = %.3g\n",
              kw_in$statistic,  kw_in$parameter,  kw_in$p.value))
  cat("\nPairwise Wilcoxon outdoor (Bonferroni):\n"); print(pw_out)
  cat("\nPairwise Wilcoxon indoor (Bonferroni):\n");  print(pw_in)

  summary_df <- merged %>%
    group_by(rain_class) %>%
    summarise(n = n(),
              median_out = median(pm25_out, na.rm = TRUE),
              median_in  = median(pm25_in,  na.rm = TRUE),
              mean_out   = mean(pm25_out,   na.rm = TRUE),
              mean_in    = mean(pm25_in,    na.rm = TRUE),
              .groups = "drop")

  write_xlsx(list(Summary = summary_df,
                  PairsByClass = merged),
             file.path(PATHS$table_dir, "Precipitation_PM25_v5.xlsx"))
  write_json(list(
    spearman_outdoor = list(rho = sp_out$estimate, p = sp_out$p.value),
    spearman_indoor  = list(rho = sp_in$estimate,  p = sp_in$p.value),
    kruskal_outdoor  = list(chi2 = kw_out$statistic, df = kw_out$parameter, p = kw_out$p.value),
    kruskal_indoor   = list(chi2 = kw_in$statistic,  df = kw_in$parameter,  p = kw_in$p.value),
    summary = summary_df
  ), file.path(PATHS$json_dir, "13_precipitation.json"),
     pretty = TRUE, auto_unbox = TRUE)
}

cat("\n=== Precipitation analysis saved ===\n")
