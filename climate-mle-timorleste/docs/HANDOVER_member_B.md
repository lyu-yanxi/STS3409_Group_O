# Handover to Member B

Your two tabs are stubs in `R/mod_member_b_placeholders.R`. Replace that file with your modules and keep these four function names:

```r
mod_surface_ui(id)            mod_surface_server(id, fit)
mod_inference_ui(id)          mod_inference_server(id, fit)
```

`server.R` already passes `fit` to both. `fit` is a **reactive**: call `fit()` to get the current fitted model, or `NULL` before the first fit (use `req(fit())`). It updates whenever the user changes anything in the MLE Engine tab.

## What is inside `fit()` (an `mle_fit` object)

| Element | Meaning |
|---|---|
| `estimate` | Named vector of MLEs, e.g. `c(shape = 1.36, rate = 0.165)` |
| `params` | Parameter names |
| `loglik` | Maximum log-likelihood ℓ(θ̂) |
| `loglik_fun(par)` | **ℓ(θ) for the current sample.** Use for surfaces and profile likelihood. Returns `-Inf` outside the parameter space. |
| `nll_fun(par)` | −ℓ(θ) |
| `hessian` | Observed information J(θ̂) = Hessian of −ℓ at θ̂ (rows/cols named) |
| `vcov`, `se` | `solve(hessian)` and its sqrt-diagonal (Wald SEs) |
| `x`, `n` | The data the model was fitted to |
| `dist$d(x, par)`, `dist$p(q, par)`, `dist$q(p, par)` | Density, CDF, quantile at any parameter vector (for overlays, Q-Q plots, return levels) |
| `dist$positive` | Logical: which parameters must be > 0 |
| `dist$score(par, x)` | Analytic score vector |
| `label`, `dist_key` | e.g. `"Gamma"`, `"gamma"` |
| `sample_description`, `variable`, `unit`, `subset` | Text for plot titles |
| `aic`, `bic` | Information criteria |

## Snippets to start from

```r
# 2-D log-likelihood surface for parameters 1 and 2 (3rd held at MLE for GEV)
f  <- fit(); th <- f$estimate; se <- f$se
g1 <- seq(th[1] - 4*se[1], th[1] + 4*se[1], length.out = 60)
g2 <- seq(th[2] - 4*se[2], th[2] + 4*se[2], length.out = 60)
z  <- outer(g1, g2, Vectorize(function(a, b) { p <- th; p[1] <- a; p[2] <- b; f$loglik_fun(p) }))
plotly::plot_ly(x = g1, y = g2, z = t(z), type = "contour")   # or type = "surface"

# Profile log-likelihood for parameter j
profile_ll <- function(f, j, value) {
  others <- setdiff(seq_along(f$estimate), j)
  obj <- function(q) { p <- f$estimate; p[j] <- value; p[others] <- q; -f$loglik_fun(p) }
  -optim(f$estimate[others], obj, method = if (length(others) > 1) "Nelder-Mead" else "BFGS")$value
}
# 95% profile CI: values of theta_j where 2*(f$loglik - profile_ll) <= qchisq(0.95, 1)
# 95% Wald CI:    f$estimate[j] +/- 1.96 * f$se[j]
```

For positive parameters, keep grid values > 0 (`f$dist$positive`). For the GEV, `loglik_fun` returns `-Inf` outside the support: drop those points or set them to `NA`.

## Good cases to demo

- **Precipitation → Annual maxima → GEV.** ξ̂ = 0.67 with SE 0.15, a strongly asymmetric likelihood. The profile CI for ξ will differ visibly from the Wald CI, which is exactly what the brief asks you to show.
- **Precipitation → Wet season → Gamma vs Lognormal.** Q-Q plots will show the Gamma under-predicting the heaviest rain days.
- **Max temperature → Dry season → Normal.** A near-perfect Q-Q plot, as a contrast.

Note for your write-up: daily data are autocorrelated (see Data Explorer → Autocorrelation), so Hessian-based SEs from daily fits are too optimistic. Annual-maxima fits don't have this problem.

## Running locally

From the project root, in R: `shiny::runApp()`. Run the engine checks with `Rscript tests/test_mle_engine.R`.
