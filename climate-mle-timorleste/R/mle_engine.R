# =============================================================================
# mle_engine.R  --  Maximum Likelihood Estimation engine (Member A)
#
# Every distribution is described by one list in `DISTRIBUTIONS` with:
#   params       parameter names (natural scale)
#   positive     which parameters must be > 0 (fitted on the log scale)
#   support      function(x) TRUE if all data are in the support
#   start        function(x) method-of-moments starting values
#   loglik       function(par, x) total log-likelihood  l(theta)
#   score        function(par, x) analytic score vector U(theta) = dl/dtheta
#   solve_score  function(x) solve U(theta) = 0 directly (closed form,
#                uniroot on the profiled equation, or Newton-Raphson)
#   d, p, q      density / CDF / quantile functions with par = named vector
#   tex          LaTeX for the log-likelihood and score equations (shown in app)
#
# The main entry point is fit_mle(x, dist_key). It returns an "mle_fit" object
# that Member B's Likelihood Surface and Inference modules consume. See
# docs/HANDOVER_member_B.md for the exact contents.
# =============================================================================

# ---------------------------------------------------------------------------
# GEV helpers (written by hand so the log-likelihood is explicit)
# ---------------------------------------------------------------------------
.gev_xi_tol <- 1e-6

gev_loglik <- function(par, x) {
  mu <- par[1]; sigma <- par[2]; xi <- par[3]
  if (sigma <= 0) return(-Inf)
  t <- (x - mu) / sigma
  if (abs(xi) < .gev_xi_tol) {                       # Gumbel limit
    return(-length(x) * log(sigma) - sum(t) - sum(exp(-t)))
  }
  z <- 1 + xi * t
  if (any(z <= 0)) return(-Inf)                      # outside support
  -length(x) * log(sigma) - (1 + 1 / xi) * sum(log(z)) - sum(z^(-1 / xi))
}

dgev_ <- function(x, mu, sigma, xi) {
  t <- (x - mu) / sigma
  if (abs(xi) < .gev_xi_tol) return(exp(-t - exp(-t)) / sigma)
  z <- 1 + xi * t
  out <- numeric(length(x))
  ok <- z > 0
  out[ok] <- z[ok]^(-1 / xi - 1) * exp(-z[ok]^(-1 / xi)) / sigma
  out
}
pgev_ <- function(q, mu, sigma, xi) {
  t <- (q - mu) / sigma
  if (abs(xi) < .gev_xi_tol) return(exp(-exp(-t)))
  z <- pmax(1 + xi * t, 0)
  ifelse(z > 0, exp(-z^(-1 / xi)), ifelse(xi > 0, 0, 1))
}
qgev_ <- function(p, mu, sigma, xi) {
  if (abs(xi) < .gev_xi_tol) return(mu - sigma * log(-log(p)))
  mu + sigma * ((-log(p))^(-xi) - 1) / xi
}

# ---------------------------------------------------------------------------
# Generic damped Newton-Raphson for U(theta) = 0 (used when no closed form)
# ---------------------------------------------------------------------------
newton_raphson <- function(theta0, loglik, score, max_iter = 100, tol = 1e-8) {
  theta <- theta0
  trace <- data.frame(iter = 0, t(theta), loglik = loglik(theta), max_abs_score = NA)
  for (i in seq_len(max_iter)) {
    U <- score(theta)
    H <- numDeriv::jacobian(score, theta)            # = Hessian of l(theta)
    H <- (H + t(H)) / 2
    # Newton only climbs if H is negative definite. Far from the maximum it may
    # not be, so shift it (Levenberg-Marquardt style) until it is.
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (max(ev) >= -1e-8) H <- H - (max(ev) + 1e-3 + 0.1 * max(abs(ev))) * diag(length(theta))
    step <- tryCatch(solve(H, U), error = function(e) NULL)
    if (is.null(step)) break
    # step halving keeps the log-likelihood increasing and theta in the support
    lam <- 1; l_old <- loglik(theta)
    repeat {
      cand <- theta - lam * step
      l_new <- loglik(cand)
      if (is.finite(l_new) && l_new >= l_old - 1e-10) break
      lam <- lam / 2
      if (lam < 1e-8) { cand <- theta; break }
    }
    theta <- cand
    trace <- rbind(trace, data.frame(iter = i, t(theta), loglik = loglik(theta),
                                     max_abs_score = max(abs(U))))
    if (max(abs(lam * step)) < tol) break
  }
  list(par = theta, iterations = nrow(trace) - 1, trace = trace)
}

# ---------------------------------------------------------------------------
# Distribution registry
# ---------------------------------------------------------------------------
DISTRIBUTIONS <- list(

  # ------------------------------------------------------------- Normal ----
  normal = list(
    label = "Normal", params = c("mu", "sigma"), positive = c(FALSE, TRUE),
    support = function(x) TRUE,
    start = function(x) c(mu = mean(x), sigma = sd(x)),
    loglik = function(par, x) {
      if (par[2] <= 0) return(-Inf)
      sum(dnorm(x, par[1], par[2], log = TRUE))
    },
    score = function(par, x) {
      mu <- par[1]; s <- par[2]; n <- length(x)
      c(mu = sum(x - mu) / s^2, sigma = -n / s + sum((x - mu)^2) / s^3)
    },
    solve_score = function(x) list(
      par = c(mu = mean(x), sigma = sqrt(mean((x - mean(x))^2))),
      method = "Closed form: mu = mean(x), sigma^2 = (1/n) sum (x - mean)^2",
      iterations = 0),
    d = function(x, p) dnorm(x, p[1], p[2]),
    p = function(q, p) pnorm(q, p[1], p[2]),
    q = function(pr, p) qnorm(pr, p[1], p[2]),
    tex = c(
      "\\ell(\\mu,\\sigma) = -\\tfrac{n}{2}\\log(2\\pi) - n\\log\\sigma - \\frac{1}{2\\sigma^2}\\sum_{i=1}^n (x_i-\\mu)^2",
      "U_\\mu = \\frac{1}{\\sigma^2}\\sum (x_i-\\mu) = 0,\\quad U_\\sigma = -\\frac{n}{\\sigma} + \\frac{1}{\\sigma^3}\\sum (x_i-\\mu)^2 = 0",
      "\\Rightarrow\\ \\hat\\mu = \\bar x,\\quad \\hat\\sigma^2 = \\frac{1}{n}\\sum (x_i-\\bar x)^2"
    )
  ),

  # ---------------------------------------------------------- Lognormal ----
  lognormal = list(
    label = "Lognormal", params = c("meanlog", "sdlog"), positive = c(FALSE, TRUE),
    support = function(x) all(x > 0),
    start = function(x) c(meanlog = mean(log(x)), sdlog = sd(log(x))),
    loglik = function(par, x) {
      if (par[2] <= 0) return(-Inf)
      sum(dlnorm(x, par[1], par[2], log = TRUE))
    },
    score = function(par, x) {
      m <- par[1]; s <- par[2]; y <- log(x); n <- length(x)
      c(meanlog = sum(y - m) / s^2, sdlog = -n / s + sum((y - m)^2) / s^3)
    },
    solve_score = function(x) {
      y <- log(x)
      list(par = c(meanlog = mean(y), sdlog = sqrt(mean((y - mean(y))^2))),
           method = "Closed form on log(x): meanlog = mean(log x), sdlog^2 = (1/n) sum (log x - meanlog)^2",
           iterations = 0)
    },
    d = function(x, p) dlnorm(x, p[1], p[2]),
    p = function(q, p) plnorm(q, p[1], p[2]),
    q = function(pr, p) qlnorm(pr, p[1], p[2]),
    tex = c(
      "\\ell(\\mu,\\sigma) = -\\sum\\log x_i - \\tfrac{n}{2}\\log(2\\pi) - n\\log\\sigma - \\frac{1}{2\\sigma^2}\\sum (\\log x_i-\\mu)^2",
      "U_\\mu = \\frac{1}{\\sigma^2}\\sum (\\log x_i-\\mu) = 0,\\quad U_\\sigma = -\\frac{n}{\\sigma} + \\frac{1}{\\sigma^3}\\sum(\\log x_i-\\mu)^2 = 0",
      "\\Rightarrow\\ \\hat\\mu = \\overline{\\log x},\\quad \\hat\\sigma^2 = \\frac{1}{n}\\sum(\\log x_i - \\hat\\mu)^2"
    )
  ),

  # -------------------------------------------------------- Exponential ----
  exponential = list(
    label = "Exponential", params = c("rate"), positive = TRUE,
    support = function(x) all(x > 0),
    start = function(x) c(rate = 1 / mean(x)),
    loglik = function(par, x) {
      if (par[1] <= 0) return(-Inf)
      length(x) * log(par[1]) - par[1] * sum(x)
    },
    score = function(par, x) c(rate = length(x) / par[1] - sum(x)),
    solve_score = function(x) list(par = c(rate = 1 / mean(x)),
                                   method = "Closed form: rate = 1 / mean(x)",
                                   iterations = 0),
    d = function(x, p) dexp(x, p[1]),
    p = function(q, p) pexp(q, p[1]),
    q = function(pr, p) qexp(pr, p[1]),
    tex = c(
      "\\ell(\\lambda) = n\\log\\lambda - \\lambda\\sum x_i",
      "U(\\lambda) = \\frac{n}{\\lambda} - \\sum x_i = 0",
      "\\Rightarrow\\ \\hat\\lambda = 1/\\bar x"
    )
  ),

  # -------------------------------------------------------------- Gamma ----
  gamma = list(
    label = "Gamma", params = c("shape", "rate"), positive = c(TRUE, TRUE),
    support = function(x) all(x > 0),
    start = function(x) {
      a <- mean(x)^2 / var(x)
      c(shape = a, rate = a / mean(x))
    },
    loglik = function(par, x) {
      if (any(par <= 0)) return(-Inf)
      a <- par[1]; b <- par[2]; n <- length(x)
      n * a * log(b) - n * lgamma(a) + (a - 1) * sum(log(x)) - b * sum(x)
    },
    score = function(par, x) {
      a <- par[1]; b <- par[2]; n <- length(x)
      c(shape = n * log(b) - n * digamma(a) + sum(log(x)),
        rate  = n * a / b - sum(x))
    },
    # U_rate = 0 gives rate = shape / mean(x). Substituting into U_shape = 0
    # leaves one equation in shape:  log(a) - digamma(a) = log(mean x) - mean(log x)
    solve_score = function(x) {
      s <- log(mean(x)) - mean(log(x))
      g <- function(a) log(a) - digamma(a) - s
      r <- uniroot(g, c(1e-6, 1e6), tol = 1e-12)
      list(par = c(shape = r$root, rate = r$root / mean(x)),
           method = "uniroot on profiled score: log(a) - digamma(a) = log(mean x) - mean(log x); then rate = a / mean(x)",
           iterations = r$iter,
           profile_eq = g, profile_param = "shape")
    },
    d = function(x, p) dgamma(x, p[1], p[2]),
    p = function(q, p) pgamma(q, p[1], p[2]),
    q = function(pr, p) qgamma(pr, p[1], p[2]),
    tex = c(
      "\\ell(\\alpha,\\beta) = n\\alpha\\log\\beta - n\\log\\Gamma(\\alpha) + (\\alpha-1)\\sum\\log x_i - \\beta\\sum x_i",
      "U_\\alpha = n\\log\\beta - n\\psi(\\alpha) + \\sum\\log x_i = 0,\\quad U_\\beta = \\frac{n\\alpha}{\\beta} - \\sum x_i = 0",
      "\\Rightarrow\\ \\hat\\beta = \\hat\\alpha/\\bar x,\\quad \\log\\hat\\alpha - \\psi(\\hat\\alpha) = \\log\\bar x - \\overline{\\log x}\\ \\text{(solved numerically)}"
    )
  ),

  # ------------------------------------------------------------ Weibull ----
  weibull = list(
    label = "Weibull", params = c("shape", "scale"), positive = c(TRUE, TRUE),
    support = function(x) all(x > 0),
    start = function(x) {
      # moment-type start from the log data: sd(log x) = pi / (k sqrt 6)
      k <- pi / (sqrt(6) * sd(log(x)))
      c(shape = k, scale = exp(mean(log(x)) + 0.5772 / k))
    },
    loglik = function(par, x) {
      if (any(par <= 0)) return(-Inf)
      k <- par[1]; lam <- par[2]; n <- length(x)
      n * log(k) - n * k * log(lam) + (k - 1) * sum(log(x)) - sum((x / lam)^k)
    },
    score = function(par, x) {
      k <- par[1]; lam <- par[2]; n <- length(x); r <- x / lam
      c(shape = n / k - n * log(lam) + sum(log(x)) - sum(r^k * log(r)),
        scale = -n * k / lam + (k / lam) * sum(r^k))
    },
    # U_scale = 0 gives scale^k = mean(x^k). Substituting into U_shape = 0:
    #   1/k + mean(log x) - sum(x^k log x) / sum(x^k) = 0
    solve_score = function(x) {
      y <- x / max(x)                        # rescale: equation is scale-invariant
      ly <- log(y)
      g <- function(k) { w <- y^k; 1 / k + mean(ly) - sum(w * ly) / sum(w) }
      r <- uniroot(g, c(1e-3, 1e3), tol = 1e-12)
      k <- r$root
      list(par = c(shape = k, scale = mean(x^k)^(1 / k)),
           method = "uniroot on profiled score: 1/k + mean(log x) - sum(x^k log x)/sum(x^k) = 0; then scale = (mean x^k)^(1/k)",
           iterations = r$iter,
           profile_eq = function(k) { w <- y^k; 1 / k + mean(ly) - sum(w * ly) / sum(w) },
           profile_param = "shape")
    },
    d = function(x, p) dweibull(x, p[1], p[2]),
    p = function(q, p) pweibull(q, p[1], p[2]),
    q = function(pr, p) qweibull(pr, p[1], p[2]),
    tex = c(
      "\\ell(k,\\lambda) = n\\log k - nk\\log\\lambda + (k-1)\\sum\\log x_i - \\sum (x_i/\\lambda)^k",
      "U_\\lambda = -\\frac{nk}{\\lambda} + \\frac{k}{\\lambda}\\sum (x_i/\\lambda)^k = 0,\\quad U_k = \\frac{n}{k} - n\\log\\lambda + \\sum\\log x_i - \\sum (x_i/\\lambda)^k\\log(x_i/\\lambda) = 0",
      "\\Rightarrow\\ \\hat\\lambda^{k} = \\tfrac{1}{n}\\sum x_i^{k},\\quad \\frac{1}{k} + \\overline{\\log x} - \\frac{\\sum x_i^k\\log x_i}{\\sum x_i^k} = 0\\ \\text{(solved numerically)}"
    )
  ),

  # ---------------------------------------------------------------- GEV ----
  gev = list(
    label = "GEV", params = c("mu", "sigma", "xi"),
    positive = c(FALSE, TRUE, FALSE),
    support = function(x) TRUE,
    # Starting values from L-moments / probability-weighted moments
    # (Hosking, Wallis & Wood 1985), falling back to Gumbel moments.
    start = function(x) {
      xs <- sort(x); n <- length(xs); i <- seq_len(n)
      b0 <- mean(xs); b1 <- sum((i - 1) / (n - 1) * xs) / n
      b2 <- sum((i - 1) * (i - 2) / ((n - 1) * (n - 2)) * xs) / n
      l1 <- b0; l2 <- 2 * b1 - b0; t3 <- (6 * b2 - 6 * b1 + b0) / l2
      cc <- 2 / (3 + t3) - log(2) / log(3)
      k  <- 7.8590 * cc + 2.9554 * cc^2                # Hosking's k = -xi
      s  <- l2 * k / ((1 - 2^(-k)) * gamma(1 + k))
      m  <- l1 - s * (1 - gamma(1 + k)) / k
      st <- c(mu = m, sigma = s, xi = -k)
      if (!all(is.finite(st)) || s <= 0 || !is.finite(gev_loglik(st, x))) {
        s <- sqrt(6) * sd(x) / pi
        st <- c(mu = mean(x) - 0.5772 * s, sigma = s, xi = 0.05)
      }
      st
    },
    loglik = function(par, x) gev_loglik(par, x),
    # The GEV score has no tidy closed form; it is the numerical gradient of l
    score = function(par, x) {
      g <- numDeriv::grad(function(p) gev_loglik(p, x), par)
      setNames(g, c("mu", "sigma", "xi"))
    },
    solve_score = function(x) {
      ll <- function(p) gev_loglik(p, x)
      sc <- function(p) numDeriv::grad(ll, p)
      st <- DISTRIBUTIONS$gev$start(x)
      nr <- newton_raphson(st, ll, sc)
      list(par = setNames(nr$par, c("mu", "sigma", "xi")),
           method = "Damped Newton-Raphson on U(theta) = 0 (no closed form for GEV)",
           iterations = nr$iterations, trace = nr$trace)
    },
    d = function(x, p) dgev_(x, p[1], p[2], p[3]),
    p = function(q, p) pgev_(q, p[1], p[2], p[3]),
    q = function(pr, p) qgev_(pr, p[1], p[2], p[3]),
    tex = c(
      "\\ell(\\mu,\\sigma,\\xi) = -n\\log\\sigma - \\left(1+\\tfrac{1}{\\xi}\\right)\\sum\\log z_i - \\sum z_i^{-1/\\xi},\\quad z_i = 1+\\xi\\frac{x_i-\\mu}{\\sigma} > 0",
      "U(\\theta) = \\nabla_\\theta\\,\\ell(\\mu,\\sigma,\\xi) = \\mathbf{0}\\ \\text{(no closed form; solved by Newton-Raphson)}",
      "\\xi \\to 0:\\ \\text{Gumbel},\\quad \\xi>0:\\ \\text{Fr\\'echet (heavy upper tail)},\\quad \\xi<0:\\ \\text{reversed Weibull (bounded upper tail)}"
    )
  )
)

dist_choices <- setNames(names(DISTRIBUTIONS),
                         vapply(DISTRIBUTIONS, `[[`, "", "label"))

# ---------------------------------------------------------------------------
# Parameter transforms: optim works on an unconstrained scale
# ---------------------------------------------------------------------------
to_unconstrained   <- function(par, positive) { par[positive] <- log(par[positive]); par }
from_unconstrained <- function(th,  positive) { th[positive]  <- exp(th[positive]);  th }

# ---------------------------------------------------------------------------
# fit_mle(): main entry point
# ---------------------------------------------------------------------------
fit_mle <- function(x, dist_key, method = "BFGS") {
  D <- DISTRIBUTIONS[[dist_key]]
  if (is.null(D)) stop("Unknown distribution: ", dist_key)

  x <- x[is.finite(x)]
  if (length(x) < 10) stop("Need at least 10 observations to fit a distribution.")
  if (!D$support(x))
    stop(D$label, " needs strictly positive data. Choose a positive variable/subset ",
         "(e.g. wet-day rainfall) or a different distribution.")

  loglik_fun <- function(par) D$loglik(unname(par), x)
  nll_fun    <- function(par) -loglik_fun(par)

  # --- 1. optim() on the unconstrained scale ---------------------------------
  st  <- D$start(x)
  obj <- function(th) {
    v <- -D$loglik(from_unconstrained(th, D$positive), x)
    if (!is.finite(v)) 1e100 else v
  }
  t0 <- Sys.time()
  opt <- optim(to_unconstrained(st, D$positive), obj, method = method,
               control = list(maxit = 2000, reltol = 1e-12))
  optim_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  est <- setNames(from_unconstrained(opt$par, D$positive), D$params)

  # --- 2. Direct solution of the score equations ------------------------------
  root <- tryCatch(D$solve_score(x), error = function(e)
    list(par = setNames(rep(NA_real_, length(D$params)), D$params),
         method = paste("Score solver failed:", conditionMessage(e)), iterations = NA))
  root$par <- setNames(unname(root$par), D$params)

  # If the score root has a higher log-likelihood, polish optim's answer with it
  if (all(is.finite(root$par)) && loglik_fun(root$par) > loglik_fun(est) + 1e-9) {
    est <- root$par
  }

  # --- 3. Observed information = Hessian of the negative log-likelihood ------
  H <- tryCatch(optimHess(est, nll_fun), error = function(e) NULL)
  if (!is.null(H)) dimnames(H) <- list(D$params, D$params)
  vc <- if (!is.null(H)) tryCatch(solve(H), error = function(e) NULL) else NULL

  ll <- loglik_fun(est); k <- length(est); n <- length(x)
  structure(list(
    dist_key = dist_key, dist = D, label = D$label, params = D$params,
    x = x, n = n,
    estimate = est,
    loglik = ll,
    aic = -2 * ll + 2 * k,
    bic = -2 * ll + k * log(n),
    start = st,
    optim = list(convergence = opt$convergence, message = opt$message,
                 counts = opt$counts, method = method, time_sec = optim_time,
                 estimate = setNames(from_unconstrained(opt$par, D$positive), D$params)),
    score_root = root,
    score_at_mle = setNames(D$score(unname(est), x), D$params),
    hessian = H,                 # observed Fisher information J(theta_hat)
    vcov = vc,                   # inverse observed information
    se = if (!is.null(vc)) setNames(sqrt(pmax(diag(vc), 0)), D$params) else NULL,
    loglik_fun = loglik_fun,     # l(theta) for this sample: use for surfaces/profiles
    nll_fun = nll_fun
  ), class = "mle_fit")
}

print.mle_fit <- function(x, ...) {
  cat("MLE fit:", x$label, " n =", x$n, "\n")
  print(round(rbind(estimate = x$estimate, se = x$se), 5))
  cat("logLik =", round(x$loglik, 3), " AIC =", round(x$aic, 2),
      " BIC =", round(x$bic, 2), "\n")
  invisible(x)
}

# Fit several distributions and rank by AIC (used by the comparison table)
compare_fits <- function(x, keys) {
  rows <- lapply(keys, function(k) {
    f <- tryCatch(fit_mle(x, k), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    data.frame(Distribution = f$label,
               Parameters = paste(sprintf("%s = %.4g", f$params, f$estimate), collapse = ", "),
               logLik = f$loglik, AIC = f$aic, BIC = f$bic)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  out <- out[order(out$AIC), ]
  out$dAIC <- out$AIC - min(out$AIC)
  rownames(out) <- NULL
  out
}
