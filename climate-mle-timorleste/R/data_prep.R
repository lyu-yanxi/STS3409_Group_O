# =============================================================================
# data_prep.R  --  Loading data and building the sample that MLE is fitted to
# =============================================================================

load_climate_data <- function(dir = "data") {
  daily <- read.csv(file.path(dir, "dili_daily_clean.csv"), stringsAsFactors = FALSE)
  daily$date <- as.Date(daily$date)
  annual <- read.csv(file.path(dir, "dili_annual_max.csv"))
  list(daily = daily, annual = annual)
}

# Cached loader for the app: the CSV is read once per R session, not per user.
.data_cache <- new.env()
get_app_data <- function(dir = "data") {
  if (is.null(.data_cache$dat)) .data_cache$dat <- load_climate_data(dir)
  .data_cache$dat
}

VARIABLES <- list(
  prcp = list(label = "Precipitation", unit = "mm/day", annual_col = "prcp_max",
              annual_label = "Wettest day of the year"),
  tmax = list(label = "Maximum temperature", unit = "\u00b0C", annual_col = "tmax_max",
              annual_label = "Hottest day of the year"),
  wind = list(label = "Maximum wind speed", unit = "km/h", annual_col = "wind_max",
              annual_label = "Windiest day of the year"),
  tmin = list(label = "Minimum temperature", unit = "\u00b0C", annual_col = NA,
              annual_label = NA),
  srad = list(label = "Solar radiation", unit = "MJ/m\u00b2", annual_col = "srad_max",
              annual_label = "Sunniest day of the year")
)
var_choices <- setNames(names(VARIABLES),
                        vapply(VARIABLES, function(v) paste0(v$label, " (", v$unit, ")"), ""))

SUBSETS <- c("All days" = "all",
             "Wet season (Dec-Apr)" = "wet",
             "Dry season (May-Nov)" = "dry",
             "Yearly maximum (one value per year)" = "annual_max")

# Which distributions make physical sense, shown as guidance in the app.
# First entry = recommended.
recommended_dists <- function(var, subset) {
  if (subset == "annual_max") return("gev")
  switch(var,
         prcp = c("gamma", "weibull", "lognormal", "exponential"),
         tmax = c("normal", "gev"),
         tmin = c("normal"),
         wind = c("weibull", "gamma", "lognormal"),
         srad = c("normal", "weibull"),
         "normal")
}

# Returns list(x = numeric vector, dates = Date or NULL, description = text)
get_sample <- function(dat, var, subset = "all", thin = 1, years = NULL) {
  v <- VARIABLES[[var]]
  if (subset == "annual_max") {
    if (is.na(v$annual_col))
      stop("Annual maxima are not meaningful for ", v$label, ". Choose another subset.")
    a <- dat$annual
    if (!is.null(years)) a <- a[a$year >= years[1] & a$year <= years[2], ]
    return(list(x = a[[v$annual_col]], dates = as.Date(paste0(a$year, "-07-01")),
                description = sprintf("%s, %d-%d (n = %d years)", v$annual_label,
                                      min(a$year), max(a$year), nrow(a))))
  }

  d <- dat$daily
  if (!is.null(years)) d <- d[d$year >= years[1] & d$year <= years[2], ]
  if (subset == "wet") d <- d[d$season == "Wet (Dec-Apr)", ]
  if (subset == "dry") d <- d[d$season == "Dry (May-Nov)", ]
  desc <- names(SUBSETS)[SUBSETS == subset]

  # Rainfall: model only wet days (>= 1 mm). Dry days are a point mass at 0
  # that no continuous distribution can describe.
  if (var == "prcp") {
    d <- d[d$prcp >= 1, ]
    desc <- paste0(desc, ", wet days only (>= 1 mm)")
  }
  if (thin > 1) {
    d <- d[seq(1, nrow(d), by = thin), ]
    desc <- paste0(desc, sprintf(", every %d-th day", thin))
  }
  x <- d[[var]]
  list(x = x[is.finite(x)], dates = d$date,
       description = sprintf("%s: %s (n = %s)", v$label, desc, format(length(x), big.mark = ",")))
}
