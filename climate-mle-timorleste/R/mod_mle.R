# =============================================================================
# mod_mle.R  --  MLE Engine module (Member A)
# User picks variable + sample + distribution. The app shows:
#   * the log-likelihood and score equations (LaTeX)
#   * MLEs from optim() AND from solving the score equations directly
#   * the score function crossing zero at the MLE (one panel per parameter)
#   * optimiser diagnostics, and an AIC comparison of candidate distributions
#
# RETURNS a reactive "mle_fit" object (see R/mle_engine.R) for Member B's
# Likelihood Surface and Inference & Diagnostics modules.
# =============================================================================

mod_mle_ui <- function(id) {
  ns <- NS(id)
  yr <- range(get_app_data()$daily$year)
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      selectInput(ns("var"), "Variable", choices = var_choices),
      selectInput(ns("subset"), "Days to use", choices = SUBSETS),
      sliderInput(ns("years"), "Years", min = yr[1], max = yr[2], value = yr, step = 1, sep = "", ticks = FALSE),
      conditionalPanel(
        sprintf("input['%s'] != 'annual_max'", ns("subset")),
        numericInput(ns("thin"), "Use every k-th day", 1, min = 1, max = 60, step = 1),
        p(class = "help", "k = 1 uses every day. A larger k weakens day-to-day dependence.")
      ),
      selectInput(ns("dist"), "Distribution", choices = dist_choices, selected = "gamma"),
      p(class = "help", "Suggested distributions for this variable are listed first.",
        "The fit updates automatically.")
    ),
    uiOutput(ns("status")),
    stat_strip(
      stat_item("Sample size n", textOutput(ns("vb_n"), inline = TRUE)),
      stat_item("Maximum log-likelihood", textOutput(ns("vb_ll"), inline = TRUE)),
      stat_item("AIC", textOutput(ns("vb_aic"), inline = TRUE)),
      stat_item("optim() converged", textOutput(ns("vb_conv"), inline = TRUE))
    ),
    card(card_header("Log-likelihood and score equations"),
         uiOutput(ns("equations"))),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Parameter estimates"),
           DTOutput(ns("est_table")),
           uiOutput(ns("est_note"))),
      card(card_header("Score function"),
           plotlyOutput(ns("score_plot"), height = "320px"),
           p(class = "note", "Each panel changes one parameter and holds the others at their estimates.",
             "The estimate (amber point) is where the score crosses zero."))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Log-likelihood along each parameter"),
           plotlyOutput(ns("ll_plot"), height = "300px"),
           p(class = "note", "Each curve peaks at the estimate, confirming it is a maximum.")),
      card(card_header("Optimiser details"),
           verbatimTextOutput(ns("optim_details")),
           DTOutput(ns("nr_trace")))
    ),
    card(card_header("Compare distributions on the same data"),
         DTOutput(ns("compare")),
         p(class = "note", "Ranked by AIC (lower is better). A difference of more than 10 is strong evidence against the worse model."))
  )
}

mod_mle_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    dat <- get_app_data()

    # Annual maxima are not defined for minimum temperature
    observeEvent(input$var, {
      ch <- if (input$var == "tmin") SUBSETS[SUBSETS != "annual_max"] else SUBSETS
      updateSelectInput(session, "subset", choices = ch,
                        selected = if (input$subset %in% ch) input$subset else "all")
    })

    # Put recommended distributions first, recommended one selected
    observeEvent(list(input$var, input$subset), {
      rec <- recommended_dists(input$var, input$subset)
      others <- setdiff(dist_choices, rec)
      ch <- c(dist_choices[match(rec, dist_choices)], dist_choices[match(others, dist_choices)])
      names(ch)[seq_along(rec)] <- paste0(names(ch)[seq_along(rec)], " (suggested)")
      updateSelectInput(session, "dist", choices = ch, selected = rec[1])
    })

    sample <- reactive({
      req(input$var, input$subset)
      thin <- if (is.null(input$thin) || is.na(input$thin)) 1 else max(1, round(input$thin))
      get_sample(dat, input$var, input$subset, thin = thin, years = input$years)
    })

    # Fit when the button is pressed (and once on start-up)
    fit <- reactiveVal(NULL)
    fit_error <- reactiveVal(NULL)
    do_fit <- function() {
      s <- tryCatch(sample(), error = function(e) e)
      if (inherits(s, "error")) { fit_error(conditionMessage(s)); fit(NULL); return() }
      res <- tryCatch(fit_mle(s$x, input$dist), error = function(e) e)
      if (inherits(res, "error")) {
        fit_error(conditionMessage(res)); fit(NULL)
      } else {
        res$sample_description <- s$description
        res$variable <- input$var
        res$subset <- input$subset
        res$unit <- VARIABLES[[input$var]]$unit
        fit_error(NULL); fit(res)
      }
    }
    # Refit automatically whenever an input changes (debounced so a burst of
    # changes triggers one fit), or when the button is pressed.
    trigger <- debounce(reactive(list(input$var, input$subset, input$years,
                                      input$thin, input$dist, input$fit)), 400)
    observeEvent(trigger(), do_fit())

    output$status <- renderUI({
      if (!is.null(fit_error()))
        return(div(class = "fit-error", fit_error()))
      f <- fit(); req(f)
      div(class = "fit-summary",
          HTML(sprintf("<b>%s</b> distribution fitted to %s", f$label, f$sample_description)))
    })

    output$vb_n    <- renderText({ f <- fit(); req(f); format(f$n, big.mark = ",") })
    output$vb_ll   <- renderText({ f <- fit(); req(f); format(round(f$loglik, 2), big.mark = ",") })
    output$vb_aic  <- renderText({ f <- fit(); req(f); format(round(f$aic, 2), big.mark = ",") })
    output$vb_conv <- renderText({ f <- fit(); req(f)
      if (f$optim$convergence == 0) "Yes" else paste("No, code", f$optim$convergence) })

    output$equations <- renderUI({
      f <- fit(); req(f)
      withMathJax(HTML(paste0(
        "<p>$$", f$dist$tex[1], "$$</p>",
        "<p>Score equations (derivatives set to zero):</p><p>$$", f$dist$tex[2], "$$</p>",
        "<p>$$", f$dist$tex[3], "$$</p>")))
    })

    output$est_table <- renderDT({
      f <- fit(); req(f)
      tab <- data.frame(
        Parameter = f$params,
        `optim() estimate` = f$optim$estimate,
        `Score-equation root` = f$score_root$par,
        `Final MLE` = f$estimate,
        `|Score| at MLE` = sprintf("%.1e", abs(f$score_at_mle)),
        `Std. error` = if (!is.null(f$se)) signif(f$se, 4) else NA,
        check.names = FALSE)
      datatable(tab, rownames = FALSE, fillContainer = FALSE, options = list(dom = "t", scrollX = TRUE)) %>%
        formatSignif(2:4, 5)
    })
    output$est_note <- renderUI({
      f <- fit(); req(f)
      d <- max(abs(f$optim$estimate - f$score_root$par) / pmax(abs(f$estimate), 1e-8))
      p(class = "note", HTML(sprintf(
        "Score equations solved by: %s.<br>Largest relative difference between optim() and the score root: %.1e.<br>
         Standard errors come from the observed information (Hessian). Confidence intervals are in Inference &amp; Diagnostics.",
        f$score_root$method, d)))
    })

    # 1-D slices around the MLE: +/- 4 SE (or +/- 30% if SE unavailable)
    slices <- reactive({
      f <- fit(); req(f)
      lapply(seq_along(f$params), function(j) {
        h <- if (!is.null(f$se) && is.finite(f$se[j]) && f$se[j] > 0) 3 * f$se[j] else 0.3 * abs(f$estimate[j])
        grid <- seq(f$estimate[j] - h, f$estimate[j] + h, length.out = 121)
        if (f$dist$positive[j]) grid <- grid[grid > 0]
        U <- ll <- numeric(length(grid))
        for (i in seq_along(grid)) {
          p <- f$estimate; p[j] <- grid[i]
          ll[i] <- f$loglik_fun(p)
          U[i]  <- if (is.finite(ll[i])) f$dist$score(unname(p), f$x)[j] else NA
        }
        # drop points outside the support or far below the maximum (e.g. GEV
        # near its support boundary), so the plot stays focused on the peak
        keep <- is.finite(ll) & ll > f$loglik - 25
        data.frame(param = f$params[j], value = grid, U = U, ll = ll)[keep, ]
      })
    })

    output$score_plot <- renderPlotly({
      f <- fit(); req(f)
      plots <- lapply(seq_along(slices()), function(j) {
        s <- slices()[[j]]
        plot_ly(s, x = ~value, y = ~U, type = "scatter", mode = "lines",
                line = list(color = COL$sea), showlegend = FALSE) %>%
          add_lines(x = range(s$value), y = c(0, 0), line = list(color = COL$muted, dash = "dot"), inherit = FALSE,
                    showlegend = FALSE) %>%
          add_markers(x = f$estimate[j], y = 0, marker = list(color = COL$amber, size = 9),
                      inherit = FALSE, showlegend = FALSE) %>%
          layout(xaxis = list(title = f$params[j]), yaxis = list(title = if (j == 1) "Score U" else ""))
      })
      subplot(plots, nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.06) %>%
        style_plot(n_axes = length(plots))
    })

    output$ll_plot <- renderPlotly({
      f <- fit(); req(f)
      plots <- lapply(seq_along(slices()), function(j) {
        s <- slices()[[j]]
        plot_ly(s, x = ~value, y = ~ll, type = "scatter", mode = "lines",
                line = list(color = COL$sea), showlegend = FALSE) %>%
          add_markers(x = f$estimate[j], y = f$loglik, marker = list(color = COL$amber, size = 9),
                      inherit = FALSE, showlegend = FALSE) %>%
          layout(xaxis = list(title = f$params[j]), yaxis = list(title = if (j == 1) "log-likelihood" else ""))
      })
      subplot(plots, nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.06) %>%
        style_plot(n_axes = length(plots))
    })

    output$optim_details <- renderText({
      f <- fit(); req(f)
      paste0(
        "Method: optim(method = \"", f$optim$method, "\") on log-scale for positive parameters\n",
        "Starting values (method of moments / L-moments): ",
        paste(sprintf("%s = %.4g", f$params, f$start), collapse = ", "), "\n",
        "Function evaluations: ", f$optim$counts[1],
        ", gradient evaluations: ", f$optim$counts[2], "\n",
        "Convergence code: ", f$optim$convergence, " (0 = success)\n",
        "Time: ", sprintf("%.3f s", f$optim$time_sec), "\n",
        "Score solver iterations: ", f$score_root$iterations)
    })
    output$nr_trace <- renderDT({
      f <- fit(); req(f, !is.null(f$score_root$trace))
      datatable(f$score_root$trace, rownames = FALSE, fillContainer = FALSE,
                caption = "Newton-Raphson iterations for the score equations",
                options = list(dom = "t", pageLength = 50, scrollY = "200px")) %>%
        formatSignif(2:ncol(f$score_root$trace), 6)
    })

    output$compare <- renderDT({
      f <- fit(); req(f)
      keys <- if (f$subset == "annual_max") c("gev", "normal", "gamma", "lognormal", "weibull") else
        if (all(f$x > 0)) c("normal", "lognormal", "gamma", "weibull", "exponential") else "normal"
      tab <- compare_fits(f$x, keys)
      req(tab)
      datatable(tab, rownames = FALSE, fillContainer = FALSE, options = list(dom = "t", scrollX = TRUE)) %>%
        formatRound(c("logLik", "AIC", "BIC", "dAIC"), 2)
    })

    # ---- returned to the main server for Member B's modules ----------------
    fit
  })
}
