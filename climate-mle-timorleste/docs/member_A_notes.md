# Member A: Methods, Justification and Q&A Notes

Covers the Data Pipeline, the Data Explorer and the MLE Engine. Member C can lift Sections 1–4 into the report. Section 6 is Q&A preparation.

---

## 1. Data

- **Country:** Timor-Leste. **Location:** ERA5 grid cell nearest Dili (8.50° S, 125.75° E).
- **Source:** ERA5 reanalysis (ECMWF; Hersbach et al., 2020), daily statistics, downloaded through the Open-Meteo Historical Weather API (`models=era5`). ERA5 is the dataset behind the World Bank Climate Change Knowledge Portal's observed-climate pages. The lecturer has confirmed ERA5 is acceptable.
- **Period:** 1 Jan 1960 – 31 Dec 2025, **66 years, n = 24,107 days per variable** (requirement: n ≥ 18,250).
- **Variables (5):** daily maximum temperature (°C), daily minimum temperature (°C), daily precipitation (mm), daily maximum 10 m wind speed (km/h), daily shortwave radiation (MJ/m²).
- **QC** (`scripts/01_clean_data.R`, log in `data/qc_report.txt`): complete calendar, no duplicates, no missing values, no out-of-range values, no days with Tmin > Tmax.
- **Limitation to state in the report:** ERA5 is a ~28 km grid average, not a rain gauge. It smooths local extremes and can misplace convective rainfall, so extreme-rainfall results describe the grid box, not a specific street in Dili.

## 2. Climatological justification for the candidate distributions

| Variable / sample | Distribution | Why it is physically appropriate |
|---|---|---|
| Daily rainfall, **wet days only** (≥ 1 mm) | **Gamma** (main), Lognormal, Weibull, Exponential | Rainfall amounts are positive and strongly right-skewed (skewness ≈ 4.4). The Gamma is the standard model for wet-day rainfall amounts (Wilks, 2011; Husak et al., 2007). Its shape parameter < 1 or close to 1 captures "many light days, few heavy days". The Exponential is the special case shape = 1. Dry days (≈ 54% of days) are a point mass at 0 that no continuous density can represent, so they are excluded using the WMO/ETCCDI 1 mm wet-day threshold (Klein Tank et al., 2009). |
| Daily maximum temperature, **by season** | **Normal** | Daily temperature varies around a stable seasonal mean through many small additive influences, so it is close to symmetric (wet-season skewness ≈ −0.24). Fitting each season separately removes the seasonal shift in the mean. |
| **Annual maxima** of rainfall, temperature and wind | **GEV** | By the Fisher–Tippett–Gnedenko theorem, the maximum of a large block of observations converges to the GEV family regardless of the daily distribution (Coles, 2001). One value per year is also close to independent. The sign of the shape ξ tells the tail type: ξ > 0 heavy tail (rainfall), ξ < 0 bounded tail (temperature has a physical ceiling). |
| Daily maximum wind speed | **Weibull** (main), Gamma, Lognormal | Wind speed is positive and moderately skewed. The Weibull is the standard wind-energy distribution (Justus et al., 1978). |

Timor-Leste has a monsoonal climate: a **wet season December–April** driven by the Australian–West Pacific monsoon, and a **dry season May–November** (World Bank, 2021). The monthly rainfall cycle in the data confirms this: about 8–9 mm/day in Dec–Feb versus under 0.4 mm/day in Jul–Sep.

## 3. Handling temporal dependence (i.i.d. assumption)

Standard MLE treats the observations as independent and identically distributed. Daily climate data breaks both parts of that:

- **Not identically distributed:** strong seasonal cycle. Wet-season rainfall averages 7.7 mm/day versus 1.1 mm/day in the dry season.
- **Not independent:** lag-1 autocorrelation is 0.79 for Tmax, 0.81 for wind and 0.56 for rainfall (Data Explorer → Autocorrelation tab).

The app offers three remedies, selectable in the MLE Engine:

1. **Season-specific fitting** (wet Dec–Apr / dry May–Nov) gives each fit a roughly constant distribution, which fixes "identically distributed".
2. **Thinning** (keep every k-th day): with k = 7 the dependence between kept days is much weaker. The cost is fewer observations.
3. **Annual maxima** (block maxima, n = 66 years) are approximately independent and are what matters for risk (floods, heatwaves). They are modelled with the GEV.

Point estimates from dependent data are still consistent, but **standard errors from the Hessian are too small** when observations are positively correlated, because the effective sample size is smaller than n. That's the reason to prefer annual maxima or thinning for inference. Member B should mention this when presenting confidence intervals.

## 4. MLE method (what the engine does)

For each distribution the code (`R/mle_engine.R`) contains:

1. **The log-likelihood ℓ(θ) written out by hand** (shown in LaTeX in the app). Built-in `d*` functions are only used for checking.
2. **Numerical maximisation with `optim()` (BFGS).** Positive parameters (σ, shape, rate, scale) are optimised on the log scale so the optimiser can never step to an invalid value. Starting values come from the method of moments, or L-moments for the GEV (Hosking et al., 1985).
3. **Direct solution of the score equations U(θ) = 0:**
   - Normal, Lognormal, Exponential: closed form.
   - Gamma: U_β = 0 gives β = α / x̄. Substituting into U_α = 0 leaves a single equation, log α − ψ(α) = log x̄ − mean(log x), solved with `uniroot()`.
   - Weibull: U_λ = 0 gives λᵏ = mean(xᵏ). Substituting leaves 1/k + mean(log x) − Σxᵏ log x / Σxᵏ = 0, solved with `uniroot()`.
   - GEV: no closed form. Damped Newton–Raphson on the score vector, with step-halving and a Hessian shift for stability. The iteration table is shown in the app.
4. **Agreement check:** both methods agree to about 10⁻⁶ relative difference for every fit, and the score at the MLE is ~0.
5. **Observed information:** the Hessian of −ℓ at the MLE (`optimHess`) is returned for Member B. Its inverse is the variance–covariance matrix.
6. **Validation** (`tests/test_mle_engine.R`): estimates match `fitdistrplus::fitdist` and `evd::fgev` to within 0.04%, and the GEV standard errors match `evd::fgev`.

## 5. Key results (from the app; worth mentioning in the report)

| Sample | Best by AIC | Estimates | Note |
|---|---|---|---|
| Wet-season wet-day rainfall (n = 8,247) | Lognormal | meanlog = 1.85, sdlog = 0.90 | Gamma (shape 1.49, rate 0.161) is ΔAIC ≈ 354 behind. ERA5 rainfall has a heavier tail than Gamma allows. Discuss honestly: Gamma is the physical default, but the data prefer Lognormal. B's Q-Q plots will show where Gamma fails (upper tail). |
| Wet-season Tmax (n = 9,983) | Normal | μ = 29.74 °C, σ = 1.09 | Dry season: μ = 30.64, σ = 1.22. |
| Daily max wind, dry season (n = 14,124) | Weibull | k = 4.54, λ = 15.5 km/h | Over **all days** Gamma beats Weibull because the year mixes two wind regimes (monsoon westerlies vs south-east trades). This is another reason to fit by season. |
| Annual max rainfall (n = 66) | GEV | μ = 39.3, σ = 9.90, **ξ = 0.67 (SE 0.15)** | Very heavy upper tail, driven by a few huge years (213.5 mm in 1961, 163.7 mm). ξ > 0.5 means the fitted distribution has infinite variance. The implied 100-year daily rainfall is ≈ 343 mm, but very uncertain. **This is the showcase for profile-likelihood CIs (asymmetric).** |
| Annual max Tmax (n = 66) | GEV | μ = 33.47, σ = 0.60, ξ = −0.12 | ξ < 0 gives a bounded upper tail. The estimated upper limit is μ − σ/ξ ≈ 38.4 °C. |
| Annual max wind (n = 66) | GEV | μ = 24.2, σ = 2.41, ξ = −0.05 | Close to Gumbel (ξ ≈ 0). |

Typical literature values for ξ in daily rainfall extremes are around 0.1 (Papalexiou & Koutsoyiannis, 2013), so 0.67 is unusually large. Present it as uncertain and influenced by a few extreme years, and possibly by ERA5's representation of tropical cyclone or monsoon events.

## 6. Q&A preparation (questions examiners are likely to ask Member A)

**Why ERA5 and not a weather station?** The approved portals do not provide 50+ years of daily station data for Timor-Leste. ERA5 is complete (no gaps), consistent over time, and is the dataset used by the World Bank CCKP. The trade-off is grid-box smoothing of extremes.

**Why drop dry days for rainfall?** About 54% of days have < 1 mm. A continuous density can't put probability mass exactly at zero. The standard approach is a two-part model: P(wet) is Bernoulli (≈ 0.456 here) and the amount given wet is Gamma or Lognormal.

**Why optimise on the log scale?** To enforce σ > 0 and similar constraints without constrained optimisation. By the invariance property of MLEs, the MLE of σ is exp(MLE of log σ), so the answer is unchanged.

**Why both `optim()` and score equations?** The assignment asks for score-function roots. Solving U(θ) = 0 directly verifies that `optim()` found a stationary point, and the plots show the score crossing zero exactly at the MLE.

**How do you know it is a maximum, not a minimum?** The Hessian of −ℓ at the estimate is positive definite (all standard errors are real), and the 1-D log-likelihood slices peak at the estimate.

**Why is the Gamma shape equation solved with `uniroot` and not Newton?** It is one-dimensional, and log α − ψ(α) is strictly decreasing from +∞ to 0, so there is exactly one root and bracketing guarantees convergence.

**Why did Newton–Raphson need damping for GEV?** Far from the maximum the GEV Hessian is not negative definite, so a pure Newton step can go downhill or leave the support (1 + ξ(x − μ)/σ ≤ 0). Step-halving and a Hessian shift keep every step uphill and inside the support. With L-moment starting values it converges in 5–10 iterations.

**What does autocorrelation do to your results?** Estimates remain consistent, but standard errors are underestimated. Annual maxima and thinning address this.

## References

- Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme Values*. Springer.
- Hersbach, H., et al. (2020). The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society*, 146(730), 1999–2049.
- Hosking, J. R. M., Wallis, J. R., & Wood, E. F. (1985). Estimation of the generalized extreme-value distribution by the method of probability-weighted moments. *Technometrics*, 27(3), 251–261.
- Husak, G. J., Michaelsen, J., & Funk, C. (2007). Use of the gamma distribution to represent monthly rainfall in Africa for drought monitoring applications. *International Journal of Climatology*, 27(7), 935–944.
- Justus, C. G., Hargraves, W. R., Mikhail, A., & Graber, D. (1978). Methods for estimating wind speed frequency distributions. *Journal of Applied Meteorology*, 17(3), 350–353.
- Klein Tank, A. M. G., Zwiers, F. W., & Zhang, X. (2009). *Guidelines on Analysis of Extremes in a Changing Climate in Support of Informed Decisions for Adaptation* (WCDMP-No. 72, WMO-TD No. 1500). World Meteorological Organization.
- Papalexiou, S. M., & Koutsoyiannis, D. (2013). Battle of extreme value distributions: A global survey on extreme daily rainfall. *Water Resources Research*, 49(1), 187–201.
- Wilks, D. S. (2011). *Statistical Methods in the Atmospheric Sciences* (3rd ed.). Academic Press.
- World Bank Group & Asian Development Bank (2021). *Climate Risk Country Profile: Timor-Leste*.
