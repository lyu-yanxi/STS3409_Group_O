# =============================================================================
# mod_explorer.R  --  Data Explorer module (Member A)
# Interactive EDA: time series, histograms, seasonal cycle, autocorrelation,
# summary statistics.
# =============================================================================

mod_explorer_ui <- function(id) {
  ns <- NS(id)
  dat <- get_app_data()
  yr <- range(dat$daily$year)
  layout_sidebar(
    sidebar = sidebar(
      width = 280,
      selectInput(ns("var"), "Variable", choices = var_choices),
      sliderInput(ns("years"), "Years", min = yr[1], max = yr[2], value = yr,
                  step = 1, sep = "", ticks = FALSE),
      radioButtons(ns("agg"), "Time series shows",
                   c("Daily values" = "day", "Monthly values" = "month", "Yearly values" = "year"),
                   selected = "month"),
      checkboxInput(ns("trend"), "Show linear trend (yearly view)", TRUE)
    ),
    navset_underline(
      nav_panel("Time series",
                plotlyOutput(ns("ts"), height = "430px"),
                uiOutput(ns("trend_text"))),
      nav_panel("Histogram",
                layout_columns(
                  col_widths = c(4, 4, 4),
                  selectInput(ns("hist_subset"), "Days",
                              c("All days" = "all", "Wet season (Dec-Apr)" = "wet",
                                "Dry season (May-Nov)" = "dry")),
                  sliderInput(ns("bins"), "Number of bins", 10, 150, 60, ticks = FALSE),
                  checkboxInput(ns("wet_only"), "Rainfall: only days with at least 1 mm", TRUE)
                ),
                plotlyOutput(ns("hist"), height = "400px")),
      nav_panel("Seasonal cycle",
                plotlyOutput(ns("season_box"), height = "380px"),
                plotlyOutput(ns("heatmap"), height = "420px")),
      nav_panel("Autocorrelation",
                layout_columns(
                  col_widths = c(6, 6),
                  sliderInput(ns("lag_max"), "Maximum lag (days)", 10, 400, 60, ticks = FALSE),
                  checkboxInput(ns("deseason"), "Remove the seasonal cycle first", FALSE)
                ),
                plotlyOutput(ns("acf"), height = "380px"),
                uiOutput(ns("acf_text"))),
      nav_panel("Summary table",
                DTOutput(ns("summary")),
                br(),
                downloadButton(ns("download"), "Download this data (CSV)", class = "btn-outline-primary btn-sm"))
    )
  )
}

mod_explorer_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    dat <- get_app_data()

    vinfo <- reactive(VARIABLES[[input$var]])
    ylab  <- reactive(paste0(vinfo()$label, " (", vinfo()$unit, ")"))
    is_rain <- reactive(input$var == "prcp")

    daily <- reactive({
      d <- dat$daily
      d[d$year >= input$years[1] & d$year <= input$years[2], ]
    })

    # ---- Time series -------------------------------------------------------
    agg_series <- reactive({
      d <- daily(); v <- input$var
      f <- if (is_rain()) sum else mean        # rainfall: totals; others: means
      if (input$agg == "day") {
        data.frame(t = d$date, y = d[[v]])
      } else if (input$agg == "month") {
        key <- format(d$date, "%Y-%m")
        a <- tapply(d[[v]], key, f)
        data.frame(t = as.Date(paste0(names(a), "-15")), y = as.numeric(a))
      } else {
        a <- tapply(d[[v]], d$year, f)
        data.frame(t = as.Date(paste0(names(a), "-07-01")), y = as.numeric(a))
      }
    })

    annual_trend <- reactive({
      d <- daily(); v <- input$var
      f <- if (is_rain()) sum else mean
      a <- tapply(d[[v]], d$year, f)
      df <- data.frame(year = as.numeric(names(a)), y = as.numeric(a))
      list(df = df, fit = lm(y ~ year, data = df))
    })

    output$ts <- renderPlotly({
      s <- agg_series()
      lab <- switch(input$agg,
                    day = "Daily", month = if (is_rain()) "Monthly total" else "Monthly mean",
                    year = if (is_rain()) "Annual total" else "Annual mean")
      p <- plot_ly(s, x = ~t, y = ~y, type = if (input$agg == "day") "scattergl" else "scatter",
                   mode = "lines", name = lab, line = list(width = 1, color = COL$sea))
      if (input$trend && input$agg == "year") {
        tr <- annual_trend()
        p <- add_lines(p, x = as.Date(paste0(tr$df$year, "-07-01")), y = fitted(tr$fit),
                       name = "Linear trend", line = list(color = COL$amber, dash = "dash"))
      }
      p %>% layout(xaxis = list(title = ""),
                   yaxis = list(title = paste0(lab, ", ", if (is_rain() && input$agg != "day") "mm" else vinfo()$unit)),
                   legend = list(orientation = "h", y = -0.12)) %>%
        style_plot()
    })

    output$trend_text <- renderUI({
      req(input$trend)
      tr <- annual_trend(); cf <- summary(tr$fit)$coefficients
      slope <- cf["year", 1] * 10; pv <- cf["year", 4]
      unit <- if (is_rain()) "mm/year" else vinfo()$unit
      p(class = "note", sprintf("Trend in yearly %s: %+.2f %s per decade (p = %.2g).%s",
                       if (is_rain()) "totals" else "means", slope, unit, pv,
                       if (input$agg != "year") " Choose yearly values to draw the trend line." else ""))
    })

    # ---- Histogram -----------------------------------------------------------
    output$hist <- renderPlotly({
      d <- daily()
      if (input$hist_subset == "wet") d <- d[d$season == "Wet (Dec-Apr)", ]
      if (input$hist_subset == "dry") d <- d[d$season == "Dry (May-Nov)", ]
      x <- d[[input$var]]
      if (is_rain() && input$wet_only) x <- x[x >= 1]
      validate(need(length(x) > 10, "Not enough data for this selection."))
      plot_ly(x = x, type = "histogram", nbinsx = input$bins, histnorm = "probability density",
              marker = list(color = COL$sea_lt, line = list(color = "white", width = 0.5))) %>%
        layout(xaxis = list(title = ylab()), yaxis = list(title = "Density"),
               title = list(text = sprintf("n = %s   mean %.2f   sd %.2f   skewness %.2f",
                                           format(length(x), big.mark = ","), mean(x), sd(x),
                                           mean((x - mean(x))^3) / sd(x)^3),
                            x = 0, font = list(size = 13, color = COL$muted))) %>%
        style_plot()
    })

    # ---- Seasonal cycle ------------------------------------------------------
    output$season_box <- renderPlotly({
      d <- daily(); v <- input$var
      mn <- factor(month.abb[d$month], levels = month.abb)
      if (is_rain()) {
        # monthly totals per year, then boxplot across years
        key <- interaction(d$year, d$month, drop = TRUE)
        tot <- tapply(d$prcp, key, sum)
        m <- as.integer(sub(".*\\.", "", names(tot)))
        plot_ly(y = as.numeric(tot), x = factor(month.abb[m], levels = month.abb),
                type = "box", marker = list(color = COL$sea), line = list(color = COL$sea),
                name = "Monthly total") %>%
          layout(yaxis = list(title = "Monthly total rainfall (mm)"), xaxis = list(title = ""),
                 title = list(text = "Monthly rainfall totals, one box per month across all years",
                              x = 0, font = list(size = 13, color = COL$muted)), showlegend = FALSE) %>%
          style_plot()
      } else {
        plot_ly(y = d[[v]], x = mn, type = "box", marker = list(color = COL$sea, size = 2),
                line = list(color = COL$sea), name = vinfo()$label) %>%
          layout(yaxis = list(title = ylab()), xaxis = list(title = ""),
                 title = list(text = "Daily values by month", x = 0, font = list(size = 13, color = COL$muted)),
                 showlegend = FALSE) %>%
          style_plot()
      }
    })

    output$heatmap <- renderPlotly({
      d <- daily(); v <- input$var
      f <- if (is_rain()) sum else mean
      z <- tapply(d[[v]], list(d$year, d$month), f)
      # anomaly relative to each month's long-term average
      za <- sweep(z, 2, colMeans(z, na.rm = TRUE))
      plot_ly(x = month.abb, y = as.numeric(rownames(z)), z = za, type = "heatmap",
              colorscale = if (is_rain())
                list(c(0, "#8c510a"), c(0.5, "#f7f7f7"), c(1, "#01665e")) else
                list(c(0, "#2166ac"), c(0.5, "#f7f7f7"), c(1, "#b2182b")),
              zmid = 0, colorbar = list(title = "Anomaly")) %>%
        layout(title = list(text = sprintf("Each month compared with its 1960-2025 average (%s)",
                                           if (is_rain()) "rainfall total, mm" else paste0("mean, ", vinfo()$unit)),
                            x = 0, font = list(size = 13, color = COL$muted)),
               yaxis = list(title = "", autorange = "reversed")) %>%
        style_plot()
    })

    # ---- Autocorrelation -----------------------------------------------------
    acf_vals <- reactive({
      d <- daily(); x <- d[[input$var]]
      if (input$deseason) x <- x - ave(x, d$doy)          # remove daily climatology
      a <- acf(x, lag.max = input$lag_max, plot = FALSE, na.action = na.pass)
      list(lag = a$lag[-1], acf = a$acf[-1], n = length(x))
    })
    output$acf <- renderPlotly({
      a <- acf_vals(); ci <- 1.96 / sqrt(a$n)
      plot_ly(x = a$lag, y = a$acf, type = "bar", marker = list(color = COL$sea), name = "ACF") %>%
        add_lines(x = range(a$lag), y = c(ci, ci), line = list(dash = "dash", color = COL$amber),
                  name = "95% limits if days were independent", inherit = FALSE) %>%
        add_lines(x = range(a$lag), y = -c(ci, ci), line = list(dash = "dash", color = COL$amber),
                  showlegend = FALSE, inherit = FALSE) %>%
        layout(xaxis = list(title = "Lag (days)"), yaxis = list(title = "Autocorrelation"),
               legend = list(orientation = "h", y = -0.18), bargap = 0.25) %>%
        style_plot()
    })
    output$acf_text <- renderUI({
      a <- acf_vals()
      p(class = "note", HTML(sprintf(
        "Correlation between one day and the next: <b>%.2f</b>. Basic MLE assumes independent observations,
         so bars far outside the dashed limits are a problem. The MLE Engine handles this by fitting one season
         at a time, using every k-th day, or using one maximum per year.", a$acf[1])))
    })

    # ---- Summary table -------------------------------------------------------
    output$summary <- renderDT({
      d <- daily(); v <- input$var
      stats <- function(x) {
        x <- x[is.finite(x)]
        c(n = length(x), mean = mean(x), sd = sd(x), min = min(x),
          q25 = unname(quantile(x, .25)), median = median(x), q75 = unname(quantile(x, .75)),
          max = max(x), skewness = mean((x - mean(x))^3) / sd(x)^3,
          `lag-1 ACF` = cor(x[-1], x[-length(x)]))
      }
      groups <- list(`All days` = d[[v]],
                     `Wet season (Dec-Apr)` = d[[v]][d$season == "Wet (Dec-Apr)"],
                     `Dry season (May-Nov)` = d[[v]][d$season == "Dry (May-Nov)"])
      if (is_rain()) groups$`Wet days only (>= 1 mm)` <- d$prcp[d$prcp >= 1]
      tab <- t(sapply(groups, stats))
      datatable(round(tab, 3), fillContainer = FALSE, options = list(dom = "t", scrollX = TRUE),
                caption = paste("Summary statistics:", ylab()))
    })

    output$download <- downloadHandler(
      filename = function() paste0("dili_", input$var, "_", input$years[1], "_", input$years[2], ".csv"),
      content = function(file) {
        d <- daily()
        write.csv(d[, c("date", "season", input$var)], file, row.names = FALSE)
      }
    )
  })
}
