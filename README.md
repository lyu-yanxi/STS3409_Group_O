# STS3409_Group_O

Interactive Maximum Likelihood Estimation (MLE) for Timor-Leste (Dili, ERA5 1960–2025, $n = 24,107$) daily climate indicators.

## Live ShinyR Application
- https://ainna.shinyapps.io/STS3409_SCL1_GO/

## Repository Structure
- `code timurleste.R` — Single-file Shiny application deployed live (Weibull, Gamma, Normal MLE, likelihood surfaces, Wald vs. Profile Likelihood CIs, diagnostics).
- `dili_daily_clean.csv` — Cleaned daily climate dataset used by the app.
- `climate-mle-timorleste/` — Project scaffold including `DESCRIPTION`, `data/` (raw data, dictionary, QC report), `R/`, `scripts/`, `tests/`, and `docs/`.
- `report.Rmd` / `report.pdf` — Final scientific report.

## How to Run the App Locally
1. Install R (4.0+) and RStudio.
2. Install the required packages (see `climate-mle-timorleste/DESCRIPTION`):
   ```r
   install.packages(c("shiny", "bslib", "dplyr", "ggplot2", "plotly", "DT", "numDeriv", "tidyr", "rsconnect"))
3. Ensure code timurleste.R and dili_daily_clean.csv are in the same folder.
4. Open code timurleste.R in RStudio and click Run App (or run shiny::runApp("code timurleste.R")).
