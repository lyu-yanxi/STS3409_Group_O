# ==============================================================================
# STS3409: Computational Statistics - Group Assignment 1
# Interactive Maximum Likelihood Estimation for Dili Daily Climate Data
# ==============================================================================

library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)
library(DT)
library(numDeriv)
library(tidyr)
library(rsconnect)

# ------------------------------------------------------------------------------
# 1. DATA LOADING & PREPROCESSING MODULE
# ------------------------------------------------------------------------------
load_climate_data <- function() {
  C <- read.csv("dili_daily_clean.csv",
                stringsAsFactors = FALSE)
  
  if (is.null(C) || nrow(C) == 0) {
    stop("Dataset is empty or cannot be loaded.")
  }
  
  required_columns <- c(
    "date", "tmax", "tmin", "prcp", "wind",
    "srad", "year", "month", "season"
  )
  
  missing_columns <- setdiff(required_columns, names(C))
  
  if (length(missing_columns) > 0) {
    stop(paste(
      "Missing columns:",
      paste(missing_columns, collapse = ", ")
    ))
  }
  
  C$date <- as.Date(C$date)
  
  climate <- C %>%
    mutate(
      Year = as.integer(year),
      Month = as.integer(month),
      Season = as.character(season)
    ) %>%
    arrange(date)
  
  return(climate)
}



# ------------------------------------------------------------------------------
# 2. MATHEMATICAL MLE ENGINE (Log-Likelihood, Score, Hessian, Fisher Info, CIs)
# ------------------------------------------------------------------------------

# Analytical Log-Likelihood Functions
loglik_fn <- function(theta, x, dist) {
  n <- length(x)
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    if (k <= 0 || lambda <= 0 || any(x <= 0)) return(-Inf)
    ll <- n * log(k) - n * k * log(lambda) + (k - 1) * sum(log(x)) - sum((x / lambda)^k)
    return(ll)
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    if (alpha <= 0 || beta <= 0 || any(x <= 0)) return(-Inf)
    ll <- n * alpha * log(beta) - n * lgamma(alpha) + (alpha - 1) * sum(log(x)) - beta * sum(x)
    return(ll)
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    if (sigma <= 0) return(-Inf)
    ll <- -0.5 * n * log(2 * pi) - n * log(sigma) - sum((x - mu)^2) / (2 * sigma^2)
    return(ll)
  }
}

# Analytical Score Vector (Gradient of Log-Likelihood)
score_fn <- function(theta, x, dist) {
  n <- length(x)
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    z <- x / lambda
    zk <- z^k
    d_k <- n / k - n * log(lambda) + sum(log(x)) - sum(zk * log(z))
    d_l <- -n * k / lambda + (k / lambda) * sum(zk)
    return(c(d_k, d_l))
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    d_a <- n * log(beta) - n * digamma(alpha) + sum(log(x))
    d_b <- n * alpha / beta - sum(x)
    return(c(d_a, d_b))
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    d_m <- sum(x - mu) / (sigma^2)
    d_s <- -n / sigma + sum((x - mu)^2) / (sigma^3)
    return(c(d_m, d_s))
  }
}

# Analytical Observed Hessian Matrix H(theta)
hessian_fn <- function(theta, x, dist) {
  n <- length(x)
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    z <- x / lambda
    zk <- z^k
    lnz <- log(z)
    h_kk <- -n / (k^2) - sum(zk * (lnz^2))
    h_ll <- (n * k) / (lambda^2) - (k * (k + 1) / (lambda^2)) * sum(zk)
    h_kl <- -n / lambda + (1 / lambda) * sum(zk) + (k / lambda) * sum(zk * lnz)
    return(matrix(c(h_kk, h_kl, h_kl, h_ll), nrow = 2, byrow = TRUE))
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    h_aa <- -n * trigamma(alpha)
    h_ab <- n / beta
    h_bb <- -n * alpha / (beta^2)
    return(matrix(c(h_aa, h_ab, h_ab, h_bb), nrow = 2, byrow = TRUE))
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    h_mm <- -n / (sigma^2)
    h_ms <- -2 * sum(x - mu) / (sigma^3)
    h_ss <- n / (sigma^2) - 3 * sum((x - mu)^2) / (sigma^4)
    return(matrix(c(h_mm, h_ms, h_ms, h_ss), nrow = 2, byrow = TRUE))
  }
}

# Method of Moments Starting Values for Reliable Convergence
init_params <- function(x, dist) {
  m <- mean(x)
  v <- var(x)
  s <- sd(x)
  if (dist == "Weibull") {
    k0 <- max(0.5, (s / m)^(-1.086))
    l0 <- m / gamma(1 + 1 / k0)
    return(c(k0, l0))
  } else if (dist == "Gamma") {
    a0 <- max(0.5, (m^2) / v)
    b0 <- max(1e-4, m / v)
    return(c(a0, b0))
  } else if (dist == "Normal") {
    return(c(m, s))
  }
}

# Fit MLE using optim() on log-parameter scale (for positive params) then transform
fit_mle_model <- function(x, dist, conf_level = 0.95) {
  theta0 <- init_params(x, dist)
  
  # Unconstrained parameterization for numerical stability in optim()
  to_unconstrained <- function(th) {
    if (dist %in% c("Weibull", "Gamma")) return(log(th))
    return(c(th[1], log(th[2])))
  }
  to_constrained <- function(phi) {
    if (dist %in% c("Weibull", "Gamma")) return(exp(phi))
    return(c(phi[1], exp(phi[2])))
  }
  
  neg_ll_unc <- function(phi) {
    th <- to_constrained(phi)
    val <- -loglik_fn(th, x, dist)
    if (!is.finite(val)) return(1e15)
    return(val)
  }
  
  opt <- optim(
    par = to_unconstrained(theta0),
    fn = neg_ll_unc,
    method = "BFGS",
    control = list(reltol = 1e-12, maxit = 1000)
  )
  
  mle_hat <- to_constrained(opt$par)
  max_ll  <- -opt$value
  
  # Analytical Score & Hessian at MLE
  score_at_mle <- score_fn(mle_hat, x, dist)
  H_obs <- hessian_fn(mle_hat, x, dist)
  I_obs <- -H_obs
  
  # Covariance & Standard Errors
  cov_mat <- tryCatch(solve(I_obs), error = function(e) matrix(NA, 2, 2))
  se_hat  <- sqrt(diag(cov_mat))
  
  # Symmetric Wald CIs
  z_crit <- qnorm(1 - (1 - conf_level) / 2)
  wald_lower <- mle_hat - z_crit * se_hat
  wald_upper <- mle_hat + z_crit * se_hat
  
  # Profile Likelihood CIs (Wilks' Theorem: 2*(ll_max - ll_prof) <= qchisq(conf_level, 1))
  cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  
  prof_ci_1 <- compute_profile_ci(x, dist, mle_hat, se_hat, param_idx = 1, cutoff = cutoff)
  prof_ci_2 <- compute_profile_ci(x, dist, mle_hat, se_hat, param_idx = 2, cutoff = cutoff)
  
  p_names <- switch(dist,
                    "Weibull" = c("Shape (k)", "Scale (lambda)"),
                    "Gamma"   = c("Shape (alpha)", "Rate (beta)"),
                    "Normal"  = c("Mean (mu)", "SD (sigma)")
  )
  
  # AIC & BIC
  k_params <- 2
  n <- length(x)
  aic <- 2 * k_params - 2 * max_ll
  bic <- log(n) * k_params - 2 * max_ll
  
  list(
    dist = dist,
    param_names = p_names,
    mle = mle_hat,
    max_ll = max_ll,
    aic = aic,
    bic = bic,
    convergence = opt$convergence,
    score = score_at_mle,
    hessian = H_obs,
    fisher_info = I_obs,
    cov_mat = cov_mat,
    se = se_hat,
    wald_ci = cbind(Lower = wald_lower, Upper = wald_upper),
    prof_ci = rbind(prof_ci_1$ci, prof_ci_2$ci),
    prof_curve_1 = prof_ci_1$curve,
    prof_curve_2 = prof_ci_2$curve,
    cutoff = cutoff,
    n = n
  )
}

# Exact Profile Likelihood Curve & Root Finder
compute_profile_ci <- function(x, dist, mle_hat, se_hat, param_idx, cutoff) {
  other_idx <- 3 - param_idx
  est <- mle_hat[param_idx]
  se  <- ifelse(is.na(se_hat[param_idx]) || se_hat[param_idx] <= 0, abs(est) * 0.05, se_hat[param_idx])
  
  # Profile log-likelihood for fixed theta[param_idx] = val
  prof_ll_eval <- function(val) {
    if (dist %in% c("Weibull", "Gamma") && val <= 0) return(-Inf)
    if (dist == "Normal" && param_idx == 2 && val <= 0) return(-Inf)
    
    # Closed-form conditional MLE for nuisance parameter accelerates profiling 100x
    if (dist == "Weibull" && param_idx == 1) {
      lam_hat <- (mean(x^val))^(1 / val)
      return(loglik_fn(c(val, lam_hat), x, "Weibull"))
    }
    if (dist == "Gamma" && param_idx == 1) {
      beta_hat <- val / mean(x)
      return(loglik_fn(c(val, beta_hat), x, "Gamma"))
    }
    if (dist == "Gamma" && param_idx == 2) {
      obj <- function(log_a) -loglik_fn(c(exp(log_a), val), x, "Gamma")
      opt_n <- optim(log(mle_hat[1]), obj, method = "BFGS")
      return(-opt_n$value)
    }
    if (dist == "Normal" && param_idx == 1) {
      sig_hat <- sqrt(mean((x - val)^2))
      return(loglik_fn(c(val, sig_hat), x, "Normal"))
    }
    if (dist == "Normal" && param_idx == 2) {
      return(loglik_fn(c(mean(x), val), x, "Normal"))
    }
    
    # General 1D numerical optimization for nuisance parameter (e.g., Weibull lambda)
    is_pos <- !(dist == "Normal" && other_idx == 1)
    start_u <- if (is_pos) log(mle_hat[other_idx]) else mle_hat[other_idx]
    
    obj_general <- function(u) {
      nuis <- if (is_pos) exp(u) else u
      th <- numeric(2)
      th[param_idx] <- val
      th[other_idx] <- nuis
      res <- -loglik_fn(th, x, dist)
      if (!is.finite(res)) return(1e15)
      return(res)
    }
    opt_g <- optim(start_u, obj_general, method = "BFGS")
    return(-opt_g$value)
  }
  
  # Build grid around MLE for plotting & bracketing roots
  span <- 4.5 * se
  low_bound <- est - span
  high_bound <- est + span
  if ((dist %in% c("Weibull", "Gamma")) || (dist == "Normal" && param_idx == 2)) {
    low_bound <- max(est * 0.25, 1e-5)
  }
  
  grid_vals <- seq(low_bound, high_bound, length.out = 60)
  grid_vals <- sort(unique(c(grid_vals, est)))
  prof_vals <- sapply(grid_vals, prof_ll_eval)
  
  # Root-finding via uniroot for exact CI bounds
  root_target <- function(v) prof_ll_eval(v) - cutoff
  
  ci_low <- tryCatch({
    # Expand left bracket if needed
    lb <- low_bound
    while (root_target(lb) > 0 && lb > 1e-6) {
      lb <- if (dist == "Normal" && param_idx == 1) lb - 2 * se else lb * 0.7
    }
    uniroot(root_target, interval = c(lb, est), tol = 1e-7)$root
  }, error = function(e) NA)
  
  ci_high <- tryCatch({
    ub <- high_bound
    while (root_target(ub) > 0) {
      ub <- ub + 2 * se
    }
    uniroot(root_target, interval = c(est, ub), tol = 1e-7)$root
  }, error = function(e) NA)
  
  list(
    ci = c(Lower = ci_low, Upper = ci_high),
    curve = data.frame(param = grid_vals, prof_ll = prof_vals)
  )
}

# ------------------------------------------------------------------------------
# 3. USER INTERFACE (UI)
# ------------------------------------------------------------------------------
ui <- page_navbar(
  title = "STS3409 | Dili Climate MLE Dashboard",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#1B4F72",
    secondary = "#2E86C1",
    base_font = font_google("Inter")
  ),
  
  # Global Sidebar Controls
  sidebar = sidebar(
    width = 310,
    title = "Climate & Model Controls",
    selectInput(
      "var_select", "1. Climate Variable:",
      choices = c(
        "Maximum Temperature (°C)" = "tmax",
        "Minimum Temperature (°C)" = "tmin",
        "Precipitation (mm)" = "prcp",
        "Wind Speed" = "wind",
        "Solar Radiation" = "srad"
      ),
      selected = "wind"
    ),
    selectInput(
      "dist_select", "2. Candidate Distribution:",
      choices = c("Weibull", "Gamma", "Normal"),
      selected = "Weibull"
    ),
    selectInput(
      "regime_select", "3. Season / Data Selection:",
      choices = c(
        "All Daily Records" = "all",
        "Wet Season (Dec-Apr)" = "wet",
        "Dry Season (May-Nov)" = "dry",
        "Annual Maxima" = "ann_max"
      ),
      selected = "all"
    ),
    sliderInput(
      "conf_level", "4. Confidence Level (1 - α):",
      min = 0.80, max = 0.99, value = 0.95, step = 0.01
    ),
    hr(),
    uiOutput("climatological_note")
  ),
  
  # TAB 1: Data Explorer (Requirement 3.A.1)
  nav_panel(
    title = "1. Data Explorer",
    icon = icon("chart-line"),
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      value_box(title = "Sample Size (n)", value = textOutput("vb_n"), theme = "primary"),
      value_box(title = "Sample Mean", value = textOutput("vb_mean"), theme = "info"),
      value_box(title = "Sample SD", value = textOutput("vb_sd"), theme = "secondary"),
      value_box(title = "Skewness", value = textOutput("vb_skew"), theme = "warning")
    ),
    layout_columns(
      col_widths = c(7, 5),
      card(
        card_header("Dili Daily Climate Time Series"),
        plotlyOutput("eda_ts_plot", height = "340px")
      ),
      card(
        card_header("Seasonal Distribution Boxplots"),
        plotlyOutput("eda_season_plot", height = "340px")
      )
    )
  ),
  
  # TAB 2: MLE Engine (Requirement 3.A.2 & User Task 3)
  nav_panel(
    title = "2. MLE Engine",
    icon = icon("calculator"),
    layout_columns(
      col_widths = c(4, 4, 4),
      value_box(title = "Maximized Log-Likelihood ℓ(θ̂)", value = textOutput("vb_maxll"), theme = "primary"),
      value_box(title = "AIC / BIC", value = textOutput("vb_aic_bic"), theme = "info"),
      value_box(title = "Convergence & Score Check", value = textOutput("vb_conv"), theme = "success")
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("MLE Parameter Estimates & Score Function Roots"),
        tableOutput("mle_table"),
        p(class = "text-muted small", "Note: At the global maximum, the analytical score vector ∇ℓ(θ̂) vanishes to zero (||∇ℓ|| ≈ 0).")
      ),
      card(
        card_header("Analytical Formulations for Selected Distribution"),
        uiOutput("math_formulas_ui")
      )
    ),
    card(
      card_header("Score Function Root Verification Curves (∂ℓ/∂θⱼ = 0 at MLE)"),
      plotlyOutput("score_root_plot", height = "300px")
    )
  ),
  
  # TAB 3: Likelihood Surfaces (Requirement 3.A.3 & User Task 4)
  nav_panel(
    title = "3. Likelihood Surfaces",
    icon = icon("mountain"),
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("2D Log-Likelihood Contour Plot with Confidence Region"),
        plotlyOutput("ll_contour_plot", height = "460px")
      ),
      card(
        card_header("Interactive 3D Log-Likelihood Surface"),
        plotlyOutput("ll_surface_3d", height = "460px")
      )
    )
  ),
  
  # TAB 4: Inference & Diagnostics (Requirement 3.A.4 & User Task 5)
  nav_panel(
    title = "4. Inference & Diagnostics",
    icon = icon("stethoscope"),
    layout_columns(
      col_widths = c(5, 7),
      card(
        card_header("Observed Fisher Information Matrix I(θ̂) = -H(θ̂)"),
        tableOutput("fisher_table"),
        hr(),
        card_header("Asymptotic Covariance Matrix I(θ̂)⁻¹"),
        tableOutput("cov_table")
      ),
      card(
        card_header("Wald (Symmetric) vs. Profile Likelihood (Asymmetric) CIs"),
        tableOutput("ci_comparison_table"),
        p(class = "text-muted small", "Asymmetry Ratio = (Upper - MLE) / (MLE - Lower). Ratio = 1.0 indicates symmetry; deviations highlight skewness in parameter uncertainty.")
      )
    ),
    card(
      card_header("Profile Log-Likelihood Curves & Wilks' Chi-Square Thresholds"),
      plotlyOutput("profile_ci_plot", height = "310px")
    ),
    layout_columns(
      col_widths = c(4, 4, 4),
      card(
        card_header("Fitted Density vs. Empirical Histogram"),
        plotlyOutput("diag_density_plot", height = "320px")
      ),
      card(
        card_header("Empirical vs. Theoretical CDF"),
        plotlyOutput("diag_cdf_plot", height = "320px")
      ),
      card(
        card_header("Theoretical Q-Q Plot"),
        plotlyOutput("diag_qq_plot", height = "320px")
      )
    ),
    card(
      card_header("Randomized Quantile Residuals (Dunn-Smyth Residuals) Check"),
      plotlyOutput("diag_resid_plot", height = "260px")
    )
  )
)

# ------------------------------------------------------------------------------
# 4. SERVER LOGIC
# ------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # Load data once at startup
  raw_data <- reactive({
    load_climate_data()
  })
  
  # Filter data according to the selected season or annual maxima
  active_data <- reactive({
    df <- raw_data()
    var <- input$var_select

    if (input$regime_select == "wet") {
      df <- df %>% filter(Season == "Wet (Dec-Apr)")
    } else if (input$regime_select == "dry") {
      df <- df %>% filter(Season == "Dry (May-Nov)")
    } else if (input$regime_select == "ann_max") {
      df <- df %>%
        group_by(Year) %>%
        slice_max(
          order_by = .data[[var]],
          n = 1,
          with_ties = FALSE
        ) %>%
        ungroup()
    }

    return(df)
  })

  # Extract observations for the selected variable and distribution.
  # Gamma and Weibull distributions require strictly positive observations.
  x_vec <- reactive({
    df <- active_data()
    x <- df[[input$var_select]]
    x <- x[is.finite(x)]

    if (input$dist_select %in% c("Weibull", "Gamma")) {
      x <- x[x > 0]
    }

    return(x)
  })

  # Climatological Justification Box in Sidebar
  output$climatological_note <- renderUI({
    msg <- switch(
      input$var_select,
      "tmax" = "Maximum temperature: Compare the Normal, Gamma and Weibull distributions.",
      "tmin" = "Minimum temperature: Examine the distribution of daily minimum temperature.",
      "prcp" = "Precipitation includes zero values. Gamma and Weibull models are fitted to positive rainfall observations only; Normal uses all selected observations.",
      "wind" = "Wind speed: Compare positive continuous distributions such as Weibull and Gamma.",
      "srad" = "Solar radiation: Examine the distribution of daily solar radiation."
    )

    div(class = "alert alert-info small", icon("info-circle"), " ", msg)
  })
  
  # Fit MLE reactively
  mle_res <- reactive({
    x <- x_vec()
    validate(need(length(x) > 10, "Not enough valid observations for this distribution and selection."))
    fit_mle_model(x, dist = input$dist_select, conf_level = input$conf_level)
  })
  
  # --- TAB 1: DATA EXPLORER OUTPUTS ---
  output$vb_n <- renderText({ format(length(x_vec()), big.mark = ",") })
  output$vb_mean <- renderText({ sprintf("%.4f", mean(x_vec())) })
  output$vb_sd <- renderText({ sprintf("%.4f", sd(x_vec())) })
  output$vb_skew <- renderText({
    x <- x_vec()
    m3 <- mean((x - mean(x))^3)
    s3 <- sd(x)^3
    sprintf("%.4f", m3 / s3)
  })
  
  output$eda_ts_plot <- renderPlotly({
    df <- active_data()
    var <- input$var_select
    # Downsample daily points slightly only if > 8000 for snappy browser rendering
    plot_df <- if (nrow(df) > 8000) df[seq(1, nrow(df), by = 3), ] else df
    
    p <- ggplot(plot_df, aes(x = date, y = .data[[var]])) +
      geom_line(color = "#1B4F72", alpha = 0.75, linewidth = 0.4) +
      geom_smooth(method = "loess", span = 0.15, color = "#E74C3C", se = FALSE, linewidth = 0.9) +
      labs(x = "Date", y = var) +
      theme_minimal()
    ggplotly(p)
  })
  
  output$eda_season_plot <- renderPlotly({
    df <- raw_data()
    var <- input$var_select
    p <- ggplot(df, aes(x = Season, y = .data[[var]], fill = Season)) +
      geom_boxplot(alpha = 0.8, outlier.alpha = 0.2) +
      labs(x = "Season", y = var) +
      theme_minimal() +
      theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))
    ggplotly(p)
  })
  
  # --- TAB 2: MLE ENGINE OUTPUTS ---
  output$vb_maxll <- renderText({ sprintf("%.2f", mle_res()$max_ll) })
  output$vb_aic_bic <- renderText({ sprintf("%.1f / %.1f", mle_res()$aic, mle_res()$bic) })
  output$vb_conv <- renderText({
    res <- mle_res()
    norm_grad <- sqrt(sum(res$score^2))
    paste0(ifelse(res$convergence == 0, "Converged", "Check"), sprintf(" (||∇ℓ|| = %.2e)", norm_grad))
  })
  
  output$mle_table <- renderTable({
    res <- mle_res()
    data.frame(
      Parameter = res$param_names,
      `MLE Estimate` = sprintf("%.6f", res$mle),
      `Asymptotic SE` = sprintf("%.6f", res$se),
      `Score ∂ℓ/∂θ at MLE` = sprintf("%.3e", res$score),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$math_formulas_ui <- renderUI({
    dist <- input$dist_select
    if (dist == "Weibull") {
      tagList(
        p(strong("PDF: "), "f(x | k, λ) = (k/λ)(x/λ)^(k-1) exp(-(x/λ)^k)"),
        p(strong("Log-Likelihood: "), "ℓ(k, λ) = n ln(k) - nk ln(λ) + (k-1)∑ln(xᵢ) - ∑(xᵢ/λ)^k"),
        p(strong("Conditional Scale Root: "), "λ̂(k) = [ (1/n) ∑ xᵢ^k ]^(1/k)")
      )
    } else if (dist == "Gamma") {
      tagList(
        p(strong("PDF: "), "f(x | α, β) = [β^α / Γ(α)] x^(α-1) exp(-βx)"),
        p(strong("Log-Likelihood: "), "ℓ(α, β) = nα ln(β) - n ln Γ(α) + (α-1)∑ln(xᵢ) - β∑xᵢ"),
        p(strong("Conditional Rate Root: "), "β̂(α) = α / x̄")
      )
    } else {
      tagList(
        p(strong("PDF: "), "f(x | μ, σ) = (2πσ²)^(-1/2) exp(-(x-μ)² / (2σ²))"),
        p(strong("Log-Likelihood: "), "ℓ(μ, σ) = -(n/2)ln(2π) - n ln(σ) - ∑(xᵢ-μ)² / (2σ²)"),
        p(strong("Analytical Roots: "), "μ̂ = x̄,   σ̂ = √[ (1/n) ∑(xᵢ - x̄)² ]")
      )
    }
  })
  
  output$score_root_plot <- renderPlotly({
    res <- mle_res()
    x <- x_vec()
    dist <- res$dist
    
    # Evaluate partial derivative 1 around MLE[1] holding param 2 at MLE[2]
    p1_grid <- seq(res$mle[1] - 3 * res$se[1], res$mle[1] + 3 * res$se[1], length.out = 50)
    if (dist %in% c("Weibull", "Gamma")) p1_grid <- p1_grid[p1_grid > 0]
    s1_vals <- sapply(p1_grid, function(v) score_fn(c(v, res$mle[2]), x, dist)[1])
    
    # Evaluate partial derivative 2 around MLE[2] holding param 1 at MLE[1]
    p2_grid <- seq(res$mle[2] - 3 * res$se[2], res$mle[2] + 3 * res$se[2], length.out = 50)
    if (dist %in% c("Weibull", "Gamma") || (dist == "Normal")) p2_grid <- p2_grid[p2_grid > 0]
    s2_vals <- sapply(p2_grid, function(v) score_fn(c(res$mle[1], v), x, dist)[2])
    
    df_s1 <- data.frame(Param_Value = p1_grid, Score = s1_vals, Component = res$param_names[1], MLE = res$mle[1])
    df_s2 <- data.frame(Param_Value = p2_grid, Score = s2_vals, Component = res$param_names[2], MLE = res$mle[2])
    df_all <- rbind(df_s1, df_s2)
    
    p <- ggplot(df_all, aes(x = Param_Value, y = Score)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
      geom_line(color = "#2E86C1", linewidth = 1) +
      geom_vline(aes(xintercept = MLE), linetype = "dotted", color = "#E74C3C", linewidth = 0.8) +
      facet_wrap(~ Component, scales = "free") +
      labs(x = "Parameter Value (Red Dotted = MLE Root)", y = "Score Function ∂ℓ/∂θ") +
      theme_minimal()
    ggplotly(p)
  })
  
  # --- TAB 3: LIKELIHOOD SURFACES OUTPUTS ---
  surface_grid <- reactive({
    res <- mle_res()
    x <- x_vec()
    dist <- res$dist
    
    p1_seq <- seq(res$mle[1] - 3.5 * res$se[1], res$mle[1] + 3.5 * res$se[1], length.out = 40)
    p2_seq <- seq(res$mle[2] - 3.5 * res$se[2], res$mle[2] + 3.5 * res$se[2], length.out = 40)
    
    if (dist %in% c("Weibull", "Gamma")) {
      p1_seq <- p1_seq[p1_seq > 0]
      p2_seq <- p2_seq[p2_seq > 0]
    } else if (dist == "Normal") {
      p2_seq <- p2_seq[p2_seq > 0]
    }
    
    z_mat <- outer(p1_seq, p2_seq, Vectorize(function(a, b) loglik_fn(c(a, b), x, dist)))
    list(p1 = p1_seq, p2 = p2_seq, z = z_mat)
  })
  
  output$ll_contour_plot <- renderPlotly({
    res <- mle_res()
    sg <- surface_grid()
    
    plot_ly(
      x = sg$p1, y = sg$p2, z = t(sg$z),
      type = "contour",
      colorscale = "Viridis",
      contours = list(showlabels = TRUE)
    ) %>%
      add_markers(
        x = res$mle[1], y = res$mle[2],
        marker = list(color = "red", size = 10, symbol = "x"),
        name = "MLE (θ̂)"
      ) %>%
      layout(
        xaxis = list(title = res$param_names[1]),
        yaxis = list(title = res$param_names[2])
      )
  })
  
  output$ll_surface_3d <- renderPlotly({
    res <- mle_res()
    sg <- surface_grid()
    
    plot_ly(
      x = sg$p1, y = sg$p2, z = t(sg$z),
      type = "surface",
      colorscale = "Viridis"
    ) %>%
      add_markers(
        x = res$mle[1], y = res$mle[2], z = res$max_ll,
        marker = list(color = "red", size = 6),
        name = "Maximum ℓ(θ̂)"
      ) %>%
      layout(
        scene = list(
          xaxis = list(title = res$param_names[1]),
          yaxis = list(title = res$param_names[2]),
          zaxis = list(title = "Log-Likelihood ℓ")
        )
      )
  })
  
  # --- TAB 4: INFERENCE & DIAGNOSTICS OUTPUTS ---
  output$fisher_table <- renderTable({
    res <- mle_res()
    mat <- res$fisher_info
    df <- as.data.frame(apply(mat, c(1, 2), function(v) sprintf("%.4f", v)))
    colnames(df) <- res$param_names
    rownames(df) <- res$param_names
    df
  }, rownames = TRUE, bordered = TRUE)
  
  output$cov_table <- renderTable({
    res <- mle_res()
    mat <- res$cov_mat
    df <- as.data.frame(apply(mat, c(1, 2), function(v) sprintf("%.6e", v)))
    colnames(df) <- res$param_names
    rownames(df) <- res$param_names
    df
  }, rownames = TRUE, bordered = TRUE)
  
  output$ci_comparison_table <- renderTable({
    res <- mle_res()
    w_asym <- (res$wald_ci[, 2] - res$mle) / (res$mle - res$wald_ci[, 1])
    p_asym <- (res$prof_ci[, 2] - res$mle) / (res$mle - res$prof_ci[, 1])
    
    data.frame(
      Parameter = res$param_names,
      MLE = sprintf("%.5f", res$mle),
      `Wald CI` = sprintf("[%.5f, %.5f]", res$wald_ci[, 1], res$wald_ci[, 2]),
      `Wald Asym.` = sprintf("%.3f", w_asym),
      `Profile CI` = sprintf("[%.5f, %.5f]", res$prof_ci[, 1], res$prof_ci[, 2]),
      `Profile Asym.` = sprintf("%.3f", p_asym),
      check.names = FALSE
    )
  }, striped = TRUE, bordered = TRUE)
  
  output$profile_ci_plot <- renderPlotly({
    res <- mle_res()
    c1 <- res$prof_curve_1 %>% mutate(Parameter = res$param_names[1], MLE = res$mle[1],
                                      P_Low = res$prof_ci[1, 1], P_High = res$prof_ci[1, 2],
                                      W_Low = res$wald_ci[1, 1], W_High = res$wald_ci[1, 2])
    c2 <- res$prof_curve_2 %>% mutate(Parameter = res$param_names[2], MLE = res$mle[2],
                                      P_Low = res$prof_ci[2, 1], P_High = res$prof_ci[2, 2],
                                      W_Low = res$wald_ci[2, 1], W_High = res$wald_ci[2, 2])
    df_p <- rbind(c1, c2)
    
    p <- ggplot(df_p, aes(x = param, y = prof_ll)) +
      geom_line(color = "#1B4F72", linewidth = 1) +
      geom_hline(yintercept = res$cutoff, linetype = "dashed", color = "#E74C3C") +
      geom_vline(aes(xintercept = P_Low), color = "#27AE60", linetype = "solid", linewidth = 0.8) +
      geom_vline(aes(xintercept = P_High), color = "#27AE60", linetype = "solid", linewidth = 0.8) +
      geom_vline(aes(xintercept = W_Low), color = "#F39C12", linetype = "dotted", linewidth = 0.8) +
      geom_vline(aes(xintercept = W_High), color = "#F39C12", linetype = "dotted", linewidth = 0.8) +
      facet_wrap(~ Parameter, scales = "free") +
      labs(
        x = "Parameter Value (Green Solid = Profile CI | Orange Dotted = Wald CI)",
        y = "Profile Log-Likelihood ℓₚ(θ)"
      ) +
      theme_minimal()
    ggplotly(p)
  })
  
  # Helper for Theoretical PDF / CDF / Quantile functions
  dist_funs <- reactive({
    res <- mle_res()
    p1 <- res$mle[1]; p2 <- res$mle[2]
    if (res$dist == "Weibull") {
      list(
        pdf = function(z) dweibull(z, shape = p1, scale = p2),
        cdf = function(z) pweibull(z, shape = p1, scale = p2),
        qtf = function(p) qweibull(p, shape = p1, scale = p2)
      )
    } else if (res$dist == "Gamma") {
      list(
        pdf = function(z) dgamma(z, shape = p1, rate = p2),
        cdf = function(z) pgamma(z, shape = p1, rate = p2),
        qtf = function(p) qgamma(p, shape = p1, rate = p2)
      )
    } else {
      list(
        pdf = function(z) dnorm(z, mean = p1, sd = p2),
        cdf = function(z) pnorm(z, mean = p1, sd = p2),
        qtf = function(p) qnorm(p, mean = p1, sd = p2)
      )
    }
  })
  
  output$diag_density_plot <- renderPlotly({
    x <- x_vec()
    dfuns <- dist_funs()
    grid_x <- seq(min(x), max(x), length.out = 200)
    df_dens <- data.frame(x = grid_x, y = dfuns$pdf(grid_x))
    
    p <- ggplot(data.frame(x = x), aes(x = x)) +
      geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "#AED6F1", color = "white") +
      geom_line(data = df_dens, aes(x = x, y = y), color = "#C0392B", linewidth = 1.1) +
      labs(x = input$var_select, y = "Density") +
      theme_minimal()
    ggplotly(p)
  })
  
  output$diag_cdf_plot <- renderPlotly({
    x <- sort(x_vec())
    dfuns <- dist_funs()
    # Subsample for plotting efficiency if large
    idx <- if (length(x) > 2000) round(seq(1, length(x), length.out = 2000)) else seq_along(x)
    x_sub <- x[idx]
    ecdf_vals <- idx / length(x)
    tcdf_vals <- dfuns$cdf(x_sub)
    
    df_cdf <- rbind(
      data.frame(x = x_sub, CDF = ecdf_vals, Type = "Empirical CDF"),
      data.frame(x = x_sub, CDF = tcdf_vals, Type = "Fitted MLE CDF")
    )
    
    p <- ggplot(df_cdf, aes(x = x, y = CDF, color = Type, linetype = Type)) +
      geom_line(linewidth = 0.9) +
      scale_color_manual(values = c("Empirical CDF" = "#1B4F72", "Fitted MLE CDF" = "#E74C3C")) +
      labs(x = input$var_select, y = "Cumulative Probability") +
      theme_minimal()
    ggplotly(p)
  })
  
  output$diag_qq_plot <- renderPlotly({
    x <- sort(x_vec())
    dfuns <- dist_funs()
    n <- length(x)
    idx <- if (n > 2000) round(seq(1, n, length.out = 2000)) else seq_len(n)
    probs <- (idx - 0.5) / n
    theo_q <- dfuns$qtf(probs)
    emp_q  <- x[idx]
    
    df_qq <- data.frame(Theoretical = theo_q, Empirical = emp_q)
    p <- ggplot(df_qq, aes(x = Theoretical, y = Empirical)) +
      geom_point(color = "#2E86C1", alpha = 0.5, size = 1.2) +
      geom_abline(slope = 1, intercept = 0, color = "#E74C3C", linetype = "dashed", linewidth = 0.9) +
      labs(x = "Theoretical Quantiles", y = "Empirical Quantiles") +
      theme_minimal()
    ggplotly(p)
  })
  
  output$diag_resid_plot <- renderPlotly({
    x <- x_vec()
    dfuns <- dist_funs()
    # Probability Integral Transform (PIT) & Dunn-Smyth Randomized Quantile Residuals
    u <- pmin(pmax(dfuns$cdf(x), 1e-12), 1 - 1e-12)
    rq_resid <- qnorm(u)
    
    idx <- if (length(rq_resid) > 3000) round(seq(1, length(rq_resid), length.out = 3000)) else seq_along(rq_resid)
    df_res <- data.frame(Index = idx, Residual = rq_resid[idx])
    
    p <- ggplot(df_res, aes(x = Index, y = Residual)) +
      geom_point(alpha = 0.35, color = "#1B4F72", size = 0.9) +
      geom_hline(yintercept = c(-1.96, 0, 1.96), linetype = c("dashed", "solid", "dashed"),
                 color = c("#E74C3C", "black", "#E74C3C")) +
      labs(x = "Observation Index", y = "Quantile Residual (Std. Normal)") +
      theme_minimal()
    ggplotly(p)
  })
}

# Run Application
shinyApp(ui = ui, server = server)
