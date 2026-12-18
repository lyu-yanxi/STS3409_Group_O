# Interactive MLE for Timor-Leste Climate Indicators

STS3409 Computational Statistics, Group Assignment 1.

A ShinyR dashboard that fits probability distributions by **maximum likelihood** to 66 years (1960–2025, n = 24,107 days per variable) of daily ERA5 reanalysis data for Dili, Timor-Leste.

**Live app:** _add shinyapps.io link here_

## Contents

```
ui.R, server.R                 Shiny app entry points
R/                             Loaded automatically by Shiny
  00_packages.R                libraries
  theme.R                      colours, fonts and plot styling
  data_prep.R                  data loading, variables, samples (season / annual maxima / thinning)
  mle_engine.R                 log-likelihoods, score equations, optim(), Hessian  <- core MLE code
  mod_explorer.R               Data Explorer tab
  mod_mle.R                    MLE Engine tab
  mod_member_b_placeholders.R  Likelihood Surfaces + Inference tabs (Member B replaces)
www/styles.css                 page styling
data/
  raw/era5_dili_1960_2025.csv  unmodified download
  dili_daily_clean.csv         cleaned daily data (created by scripts/01_clean_data.R)
  dili_annual_max.csv          annual maxima
  data_dictionary.md           every column, unit and source
  qc_report.txt                quality-control log
scripts/01_clean_data.R        raw -> clean pipeline
tests/test_mle_engine.R        checks the MLE engine against fitdistrplus and evd
docs/                          methods notes and team handover
DESCRIPTION                    package dependencies
```

## Run locally

1. Install R (≥ 4.1) and, optionally, RStudio.
2. Install the packages (once):
   ```r
   install.packages(c("shiny", "bslib", "plotly", "DT", "numDeriv",
                      "dplyr", "readr", "fitdistrplus", "evd"))
   ```
3. Open R in this folder (in RStudio: open the folder as a project, or `setwd()` to it) and run:
   ```r
   shiny::runApp()
   ```

Optional:

```r
source("scripts/01_clean_data.R")   # rebuild the cleaned data from the raw CSV
source("tests/test_mle_engine.R")   # verify the MLE engine (should print ALL CHECKS PASSED)
```

## Deploy to shinyapps.io

```r
install.packages("rsconnect")
rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")  # from shinyapps.io > Account > Tokens
rsconnect::deployApp(appName = "timorleste-climate-mle")
```

## Data source

ERA5 reanalysis (ECMWF; Hersbach et al., 2020), daily statistics for the grid cell nearest Dili (8.50° S, 125.75° E), accessed via the Open-Meteo Historical Weather API. See `data/data_dictionary.md` for the exact download URL and variable definitions.

## Team

| Member | Role |
|---|---|
| A | Data pipeline, Data Explorer, MLE Engine |
| B | Likelihood Surfaces, Inference & Diagnostics |
| C | Scientific report, GitHub, submission |
