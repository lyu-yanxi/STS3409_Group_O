# =============================================================================
# 01_clean_data.R  --  Data pipeline (Member A)
#
# Input : data/raw/era5_dili_1960_2025.csv
#         ERA5 reanalysis (ECMWF), daily statistics, grid cell nearest Dili,
#         Timor-Leste (8.50 S, 125.75 E), 1960-01-01 to 2025-12-31,
#         accessed via the Open-Meteo Historical Weather API (models=era5).
# Output: data/dili_daily_clean.csv   one row per day, cleaned + helper columns
#         data/dili_annual_max.csv    one row per year, annual maxima
#         data/qc_report.txt          quality-control log
#
# Run from the project root:  Rscript scripts/01_clean_data.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

raw_path <- "data/raw/era5_dili_1960_2025.csv"
stopifnot(file.exists(raw_path))

# --- 1. Read -----------------------------------------------------------------
# The Open-Meteo CSV has a 2-line location header, a blank line, then the data.
meta <- read_csv(raw_path, n_max = 1, show_col_types = FALSE)
raw  <- read_csv(raw_path, skip = 3, show_col_types = FALSE)

names(raw) <- c("date", "tmax", "tmin", "prcp", "wind", "srad")
raw$date   <- as.Date(raw$date)

qc <- character()
log_qc <- function(...) { msg <- paste0(...); qc <<- c(qc, msg); message(msg) }

log_qc("Source grid cell: lat ", meta$latitude, ", lon ", meta$longitude,
       ", elevation ", meta$elevation, " m, timezone ", meta$timezone)
log_qc("Rows read: ", nrow(raw), "  (", min(raw$date), " to ", max(raw$date), ")")

# --- 2. Completeness checks --------------------------------------------------
full_calendar <- tibble(date = seq(min(raw$date), max(raw$date), by = "day"))
log_qc("Expected days in calendar: ", nrow(full_calendar))
log_qc("Duplicated dates: ", sum(duplicated(raw$date)))

d <- raw %>%
  distinct(date, .keep_all = TRUE) %>%
  right_join(full_calendar, by = "date") %>%
  arrange(date)

log_qc("Missing dates filled as NA: ", sum(!d$date %in% raw$date))
for (v in c("tmax", "tmin", "prcp", "wind", "srad")) {
  log_qc("Missing values in ", v, ": ", sum(is.na(d[[v]])))
}

# --- 3. Physical range checks (flag impossible values as NA) -----------------
limits <- list(
  tmax = c(10, 45),   # deg C, tropical lowland
  tmin = c(5, 35),    # deg C
  prcp = c(0, 500),   # mm/day
  wind = c(0, 150),   # km/h
  srad = c(0, 40)     # MJ/m^2/day (clear-sky max at this latitude ~ 32)
)
for (v in names(limits)) {
  bad <- which(d[[v]] < limits[[v]][1] | d[[v]] > limits[[v]][2])
  log_qc("Out-of-range ", v, " set to NA: ", length(bad))
  d[[v]][bad] <- NA
}
bad_t <- which(d$tmin > d$tmax)
log_qc("Days with tmin > tmax set to NA: ", length(bad_t))
d$tmin[bad_t] <- NA; d$tmax[bad_t] <- NA

# --- 4. Helper columns -------------------------------------------------------
# Timor-Leste climate: wet season (West Pacific / Australian monsoon) Dec-Apr,
# dry season May-Nov.  Confirmed by the monthly rainfall cycle in this data.
d <- d %>%
  mutate(
    year   = as.integer(format(date, "%Y")),
    month  = as.integer(format(date, "%m")),
    doy    = as.integer(format(date, "%j")),
    season = ifelse(month %in% c(12, 1, 2, 3, 4), "Wet (Dec-Apr)", "Dry (May-Nov)"),
    # a wet season spans two calendar years; Dec 1990 belongs to the 1991 season
    season_year = ifelse(month == 12, year + 1L, year),
    wet_day = prcp >= 1      # WMO/ETCCDI wet-day threshold: 1 mm
  )

log_qc("Wet days (>= 1 mm): ", sum(d$wet_day, na.rm = TRUE),
       " (", round(100 * mean(d$wet_day, na.rm = TRUE), 1), "%)")

# --- 5. Annual maxima (block maxima for extreme-value analysis) -------------
annual_max <- d %>%
  group_by(year) %>%
  summarise(
    n_days    = sum(!is.na(tmax)),
    tmax_max  = max(tmax, na.rm = TRUE),
    tmin_min  = min(tmin, na.rm = TRUE),
    prcp_max  = max(prcp, na.rm = TRUE),
    wind_max  = max(wind, na.rm = TRUE),
    srad_max  = max(srad, na.rm = TRUE),
    prcp_total = sum(prcp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n_days >= 330)          # only keep years with >= 90% coverage

log_qc("Years retained for annual maxima: ", nrow(annual_max))

# --- 6. Requirement check -----------------------------------------------------
for (v in c("tmax", "tmin", "prcp", "wind", "srad")) {
  n <- sum(!is.na(d[[v]]))
  log_qc(sprintf("Requirement n >= 18,250 for %-4s: n = %d  -> %s",
                 v, n, ifelse(n >= 18250, "PASS", "FAIL")))
}

# --- 7. Write -----------------------------------------------------------------
write_csv(d, "data/dili_daily_clean.csv")
write_csv(annual_max, "data/dili_annual_max.csv")
writeLines(c(paste("QC report generated", Sys.time()), qc), "data/qc_report.txt")
message("Done. Wrote data/dili_daily_clean.csv, data/dili_annual_max.csv, data/qc_report.txt")
