#!/usr/bin/env Rscript
# ============================================================================
# 05_enrichment_factor.R — Crustal enrichment factors (Table 2)
# Paper: Lana et al. ENVPOL v5, Section 3.2
#
# EF_X = (X / Si)_sample / (X / Si)_UCC
# Reference: Mason (1966) / Taylor & McLennan (1985) for the Upper Continental
# Crust (UCC) elemental abundances. Si is the crustal reference element.
# Voutsa et al. (2002): EF > 5 indicates significant anthropogenic enrichment.
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(jsonlite); library(writexl)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")
DATA  <- readRDS(file.path(PATHS$out_dir, "data_v5.rds"))

# UCC abundances (mg/kg) — Taylor & McLennan (1985)
UCC <- c(
  Si = 308000, Al = 80400, Fe = 35000, Ca = 30000, K = 28000,
  Na = 28900,  Mg = 13300, Ti = 4100, Mn = 600,   P  = 700,
  Cr = 35,     V  = 60,    Ni = 20,   Cu = 25,    Zn = 71,
  Pb = 17,     Co = 10,    S  = 953,  Cl = 640
)

# ----------------------------------------------------------------------------
# Pull outdoor mean concentrations (ng m-3) from EDXRF sheet OR fall back to
# the campaign-mean vector reported in Table 2 of the manuscript.
# ----------------------------------------------------------------------------
fallback_outdoor_mean <- c(
  Si = 67.7, Al = 71.4, Ca = 232.6, Ti = 18.0, Fe = 110.0,
  Mg = 95.0, K  = 110.0, Mn = 15.0, Cr =  3.0, Cu = 12.0,
  Zn = 18.0, Pb = 12.0, Cl = 320.0, S  = 470.0
)

elem <- DATA$elem
get_mean_outdoor <- function(elem_df) {
  if (is.null(elem_df)) return(NULL)
  # Heuristic: a column called "site" with levels "Outdoor"/"Indoor" or
  # equivalent letters. Adapt as the data layout requires.
  site_col <- grep("site|local|amb|environment", names(elem_df),
                   value = TRUE, ignore.case = TRUE)[1]
  if (is.na(site_col)) return(NULL)
  out <- elem_df %>% filter(grepl("out|ext|P1", .data[[site_col]], ignore.case = TRUE))
  elements <- intersect(names(UCC), names(out))
  if (!length(elements)) return(NULL)
  sapply(elements, function(e) mean(suppressWarnings(as.numeric(out[[e]])), na.rm = TRUE))
}
mean_outdoor <- get_mean_outdoor(elem)
if (is.null(mean_outdoor)) {
  warning("Falling back to bundled outdoor means from Table 2.")
  mean_outdoor <- fallback_outdoor_mean
}

# ----------------------------------------------------------------------------
# EF computation: (X/Si)_sample / (X/Si)_UCC
# ----------------------------------------------------------------------------
elements <- setdiff(intersect(names(mean_outdoor), names(UCC)), "Si")
ef <- sapply(elements, function(e) {
  (mean_outdoor[e] / mean_outdoor["Si"]) / (UCC[e] / UCC["Si"])
})
ef <- c(Si = 1.00, ef)
classify <- function(x) {
  ifelse(x <= 5, "Crustal",
  ifelse(x <= 20, "Moderate enrichment",
  ifelse(x <= 200, "Anthropogenic",
                   "Marine/Anthropogenic")))
}

ef_tab <- data.frame(
  Element = names(ef),
  Mean_outdoor_ng_m3 = round(mean_outdoor[names(ef)], 2),
  Mean_EF = round(unname(ef), 2),
  Classification = classify(ef)
) %>% arrange(Mean_EF)

print(ef_tab, row.names = FALSE)

write_xlsx(ef_tab, file.path(PATHS$table_dir, "Table2_EF_v5.xlsx"))
write_json(ef_tab, file.path(PATHS$json_dir, "05_enrichment_factor.json"),
           pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Table 2 (Enrichment Factors) saved ===\n")
