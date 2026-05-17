#!/usr/bin/env Rscript
# ============================================================================
# 01_data_load.R — Load and prepare PM2.5/BC, elemental and meteo datasets
# Paper: Lana et al. ENVPOL v5
# ============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(lubridate); library(jsonlite)
})

PATHS <- readRDS("/Users/lucasrover/paper-julia-revisao/output_v5/.paths.rds")

# ----------------------------------------------------------------------------
# 1. PM2.5 + BC paired daily series (n = 114 paired days)
# ----------------------------------------------------------------------------
cat("=== Loading PM2.5 + BC ===\n")
mass_raw <- read_excel(PATHS$data_main, sheet = "Dados massa e BC",
                       skip = 2, col_names = FALSE, .name_repair = "minimal")

outdoor <- data.frame(
  date = as.Date(mass_raw[[2]]),
  pm25 = suppressWarnings(as.numeric(mass_raw[[4]])),
  bc   = suppressWarnings(as.numeric(mass_raw[[6]]))
)
outdoor <- outdoor[!is.na(outdoor$date) & !is.na(outdoor$pm25), ]

indoor <- data.frame(
  date = as.Date(mass_raw[[10]]),
  pm25 = suppressWarnings(as.numeric(mass_raw[[12]])),
  bc   = suppressWarnings(as.numeric(mass_raw[[14]]))
)
indoor <- indoor[!is.na(indoor$date) & !is.na(indoor$pm25), ]

cat("Outdoor rows:", nrow(outdoor), " Indoor rows:", nrow(indoor), "\n")

paired <- inner_join(outdoor, indoor, by = "date",
                     suffix = c("_out", "_in")) %>%
  mutate(ear_pm25 = pm25_in / pm25_out,
         ear_bc   = bc_in   / bc_out)
cat("Paired days:", nrow(paired), "\n")

# ----------------------------------------------------------------------------
# 2. Elemental matrix (EDXRF subset: 43 outdoor + 38 indoor)
# ----------------------------------------------------------------------------
cat("\n=== Loading EDXRF elemental matrix ===\n")
elem_sheets <- excel_sheets(PATHS$data_main)
cat("Available sheets:", paste(elem_sheets, collapse = " | "), "\n")
# Adjust the sheet name below if needed; the typical name is "Elementos" or
# similar. We try common variants:
candidates <- c("Elementos", "EDXRF", "Elemental", "Dados Elementos",
                "Elementos PM2.5")
elem_sheet <- intersect(candidates, elem_sheets)[1]

if (!is.na(elem_sheet)) {
  elem_raw <- read_excel(PATHS$data_main, sheet = elem_sheet,
                         col_names = TRUE)
  cat("Elemental sheet:", elem_sheet, " dim:", paste(dim(elem_raw), collapse = " x "), "\n")
} else {
  warning("No elemental sheet found — APCA / EF / health-risk scripts ",
          "will fall back to bundled campaign means.")
  elem_raw <- NULL
}

# ----------------------------------------------------------------------------
# 3. Meteorology — hourly (INMET station A612)
# ----------------------------------------------------------------------------
cat("\n=== Loading meteorological data (INMET A612) ===\n")
meteo_raw <- read_excel(PATHS$data_meteo, sheet = "Meteorologia",
                        col_names = FALSE, skip = 1)
meteo <- data.frame(
  date = as.POSIXct(meteo_raw[[1]], format = "%d/%m/%Y %H:%M:%S",
                    tz = "America/Sao_Paulo"),
  ws   = suppressWarnings(as.numeric(meteo_raw[[2]])),
  wd   = suppressWarnings(as.numeric(meteo_raw[[3]]))
)
meteo <- meteo[!is.na(meteo$date) & !is.na(meteo$ws) & !is.na(meteo$wd) &
                 meteo$ws < 50, ]
cat("Meteo rows:", nrow(meteo), "\n")

# ----------------------------------------------------------------------------
# 4. Persist for downstream scripts
# ----------------------------------------------------------------------------
DATA <- list(
  outdoor = outdoor,
  indoor  = indoor,
  paired  = paired,
  elem    = elem_raw,
  meteo   = meteo
)
saveRDS(DATA, file.path(PATHS$out_dir, "data_v5.rds"))

write_json(list(
  outdoor_total = nrow(outdoor),
  indoor_total  = nrow(indoor),
  paired_pm25   = nrow(paired),
  meteo_hours   = nrow(meteo)
), file.path(PATHS$json_dir, "01_sample_sizes.json"), pretty = TRUE, auto_unbox = TRUE)

cat("\n=== Data loaded — saved to data_v5.rds ===\n")
