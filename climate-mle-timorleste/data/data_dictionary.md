# Data Dictionary

## Source

| Item | Value |
|---|---|
| Dataset | ERA5 reanalysis (ECMWF), daily statistics derived from hourly data |
| Access | Open-Meteo Historical Weather API, `models=era5` |
| Location | ERA5 grid cell nearest Dili, Timor-Leste: 8.50° S, 125.75° E, elevation 7 m |
| Period | 1960-01-01 to 2025-12-31 (66 years, 24,107 days per variable) |
| Time zone | Asia/Dili (UTC+9); daily values are aggregated over local days |
| Raw file | `data/raw/era5_dili_1960_2025.csv` (unmodified download) |
| Cleaning script | `scripts/01_clean_data.R` |
| QC log | `data/qc_report.txt` |

Download URL used:

```
https://archive-api.open-meteo.com/v1/archive?latitude=-8.56&longitude=125.57&start_date=1960-01-01&end_date=2025-12-31&daily=temperature_2m_max,temperature_2m_min,precipitation_sum,wind_speed_10m_max,shortwave_radiation_sum&models=era5&timezone=Asia%2FDili&format=csv
```

ERA5 is a gridded reanalysis at about 0.25° (~28 km) resolution, not a single weather station. Values represent the average over a grid box, so they smooth out local extremes compared with a rain gauge. The grid cell centre is on the coast just east of Dili.

## `data/dili_daily_clean.csv` (one row per day, 24,107 rows)

| Column | Type | Unit | Description |
|---|---|---|---|
| `date` | Date | – | Calendar date (YYYY-MM-DD), local time |
| `tmax` | numeric | °C | Daily maximum 2 m air temperature |
| `tmin` | numeric | °C | Daily minimum 2 m air temperature |
| `prcp` | numeric | mm | Daily total precipitation (rain) |
| `wind` | numeric | km/h | Daily maximum 10 m wind speed (of hourly values) |
| `srad` | numeric | MJ/m² | Daily total incoming shortwave (solar) radiation |
| `year` | integer | – | Calendar year |
| `month` | integer | – | Month, 1–12 |
| `doy` | integer | – | Day of year, 1–366 |
| `season` | text | – | `Wet (Dec-Apr)` or `Dry (May-Nov)` |
| `season_year` | integer | – | Season label year; December belongs to the following year's wet season |
| `wet_day` | logical | – | `TRUE` if `prcp >= 1` mm (WMO/ETCCDI wet-day definition) |

## `data/dili_annual_max.csv` (one row per year, 66 rows)

| Column | Unit | Description |
|---|---|---|
| `year` | – | Calendar year |
| `n_days` | days | Days with data (years with < 330 days are dropped) |
| `tmax_max` | °C | Hottest day of the year (annual maximum of `tmax`) |
| `tmin_min` | °C | Coldest night of the year (annual minimum of `tmin`) |
| `prcp_max` | mm | Wettest day of the year (annual maximum of `prcp`) |
| `wind_max` | km/h | Windiest day of the year |
| `srad_max` | MJ/m² | Sunniest day of the year |
| `prcp_total` | mm | Annual rainfall total |

## Quality control summary

- 0 missing dates, 0 duplicated dates, 0 missing values in any variable.
- 0 values outside physical limits (see `scripts/01_clean_data.R` for the limits used).
- 0 days with `tmin > tmax`.
- All 5 variables have n = 24,107 ≥ 18,250 (assignment requirement).
- 10,997 wet days (45.6%).
