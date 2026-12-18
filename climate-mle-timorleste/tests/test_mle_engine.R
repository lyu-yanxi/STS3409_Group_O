# Checks that the hand-written MLE engine matches established packages.
# Run from the project root:  Rscript tests/test_mle_engine.R
suppressPackageStartupMessages({ library(fitdistrplus); library(evd) })
source("R/mle_engine.R"); source("R/data_prep.R")
dat <- load_climate_data("data")

check <- function(name, ours, ref, tol = 1e-3) {
  rel <- max(abs(ours - ref) / pmax(abs(ref), 1e-8))
  cat(sprintf("%-45s max rel diff = %.2e  %s\n", name, rel, ifelse(rel < tol, "OK", "MISMATCH")))
  invisible(rel < tol)
}

ok <- c()
x_wet <- get_sample(dat, "prcp", "all")$x
x_tmx <- get_sample(dat, "tmax", "wet")$x
x_wnd <- get_sample(dat, "wind", "all")$x
x_amx <- get_sample(dat, "prcp", "annual_max")$x
x_tam <- get_sample(dat, "tmax", "annual_max")$x

f <- fit_mle(x_wet, "gamma");  r <- fitdist(x_wet, "gamma")$estimate
ok <- c(ok, check("Gamma, wet-day rainfall vs fitdistrplus", f$estimate, r))
ok <- c(ok, check("Gamma: optim vs score root", f$optim$estimate, f$score_root$par))

f <- fit_mle(x_wet, "weibull"); r <- fitdist(x_wet, "weibull")$estimate
ok <- c(ok, check("Weibull, wet-day rainfall vs fitdistrplus", f$estimate, r))

f <- fit_mle(x_wnd, "weibull"); r <- fitdist(x_wnd, "weibull")$estimate
ok <- c(ok, check("Weibull, wind vs fitdistrplus", f$estimate, r))
ok <- c(ok, check("Weibull: optim vs score root", f$optim$estimate, f$score_root$par))

f <- fit_mle(x_wet, "lognormal"); r <- fitdist(x_wet, "lnorm")$estimate
ok <- c(ok, check("Lognormal vs fitdistrplus", f$estimate, r))

f <- fit_mle(x_wet, "exponential"); r <- fitdist(x_wet, "exp")$estimate
ok <- c(ok, check("Exponential vs fitdistrplus", f$estimate, r))

f <- fit_mle(x_tmx, "normal"); r <- fitdist(x_tmx, "norm")$estimate
ok <- c(ok, check("Normal, wet-season Tmax vs fitdistrplus", f$estimate, r))
ok <- c(ok, check("Normal SE vs fitdistrplus", f$se, fitdist(x_tmx, "norm")$sd, 1e-2))

f <- fit_mle(x_amx, "gev"); r <- fgev(x_amx)$estimate
ok <- c(ok, check("GEV, annual max rainfall vs evd::fgev", f$estimate, r, 1e-2))
ok <- c(ok, check("GEV: optim vs Newton-Raphson root", f$optim$estimate, f$score_root$par, 1e-2))
ok <- c(ok, check("GEV SE vs evd::fgev", f$se, fgev(x_amx)$std.err, 5e-2))
print(f)

f <- fit_mle(x_tam, "gev"); r <- fgev(x_tam)$estimate
ok <- c(ok, check("GEV, annual max Tmax vs evd::fgev", f$estimate, r, 1e-2))
print(f)

# score at the MLE should be ~0 for every fit
for (k in c("gamma", "weibull", "lognormal", "exponential")) {
  f <- fit_mle(x_wet, k)
  cat(sprintf("%-12s |score at MLE| / n = %.2e\n", k, max(abs(f$score_at_mle)) / f$n))
}

# error handling
e <- tryCatch(fit_mle(get_sample(dat, "tmax", "all")$x - 40, "gamma"), error = function(e) conditionMessage(e))
cat("Error message for negative data:", e, "\n")

cat(if (all(ok)) "\nALL CHECKS PASSED\n" else "\nSOME CHECKS FAILED\n")
