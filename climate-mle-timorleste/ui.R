# ui.R -- Interactive MLE for Timor-Leste climate (STS3409 Group Assignment 1)
# Helper functions and modules are loaded automatically from the R/ folder.

page_navbar(
  title = "Timor-Leste Climate MLE",
  theme = app_theme(),
  fillable = FALSE,
  header = tagList(
    withMathJax(),
    tags$link(rel = "stylesheet", href = "styles.css")
  ),

  nav_panel("About",
    div(class = "about",
      h2("Maximum likelihood estimation for Timor-Leste climate"),
      p("This dashboard fits probability distributions to 66 years of daily weather data for Dili,",
        "using maximum likelihood. Each tab builds on the previous one."),
      h3("How to use it"),
      tags$ol(
        tags$li(tags$b("Data Explorer:"), " look at the raw data: trends, seasons, and how strongly",
                " each day depends on the day before."),
        tags$li(tags$b("MLE Engine:"), " pick a variable, the days to use and a distribution. The app",
                " writes out the log-likelihood, solves the score equations and compares the result with optim()."),
        tags$li(tags$b("Likelihood Surface:"), " see the log-likelihood over two parameters and where its peak is."),
        tags$li(tags$b("Inference & Diagnostics:"), " standard errors, confidence intervals, and whether the",
                " fitted distribution matches the data.")
      ),
      h3("Data"),
      tags$dl(
        tags$dt("Source"), tags$dd("ERA5 reanalysis (ECMWF), daily values, via the Open-Meteo Historical Weather API"),
        tags$dt("Location"), tags$dd("Grid cell nearest Dili, 8.50°S 125.75°E"),
        tags$dt("Period"), tags$dd("1 January 1960 to 31 December 2025 (24,107 days)"),
        tags$dt("Variables"), tags$dd("Maximum and minimum temperature, rainfall, maximum wind speed, solar radiation"),
        tags$dt("Seasons"), tags$dd("Wet season December to April, dry season May to November")
      )
    )
  ),
  nav_panel("Data Explorer", mod_explorer_ui("explorer")),
  nav_panel("MLE Engine", mod_mle_ui("mle")),
  nav_panel("Likelihood Surface", mod_surface_ui("surface")),
  nav_panel("Inference & Diagnostics", mod_inference_ui("inference"))
)
