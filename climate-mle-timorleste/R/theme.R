# =============================================================================
# theme.R  --  one place for colours, fonts and plot styling
# =============================================================================

COL <- list(
  ink    = "#1F2933",   # text
  muted  = "#5B6770",   # secondary text
  rule   = "#DDE1E5",   # borders and dividers
  panel  = "#F5F6F7",   # sidebar background
  sea    = "#0F5E78",   # data series (Timor Sea blue)
  sea_lt = "#9CC3D1",   # histogram fill
  amber  = "#A86B00",   # the estimate / reference lines
  grid   = "#EEF0F2"
)

app_theme <- function() {
  bs_theme(
    version = 5,
    bg = "#FFFFFF", fg = COL$ink,
    primary = COL$sea, secondary = COL$muted,
    # Public Sans loads from Google Fonts; if offline, falls back to the system sans-serif
    base_font = font_collection(font_google("Public Sans", local = FALSE),
                                "system-ui", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
    heading_font = font_collection(font_google("Public Sans", local = FALSE),
                                   "system-ui", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
    "font-size-base" = "0.94rem",
    "border-radius" = "4px",
    "card-border-color" = COL$rule,
    "card-cap-bg" = "#FFFFFF"
  )
}

# Consistent look for every plotly chart. n_axes > 1 for subplots.
style_plot <- function(p, n_axes = 1) {
  # plotly merges layout() calls recursively, so this only adds styling and
  # keeps axis titles set earlier
  ax <- list(gridcolor = COL$grid, zerolinecolor = COL$rule, linecolor = COL$rule,
             tickfont = list(color = COL$muted))
  lay <- list(p,
              font = list(family = "Public Sans, system-ui, sans-serif", size = 12, color = COL$ink),
              paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
              hoverlabel = list(bgcolor = "#FFFFFF", bordercolor = COL$rule,
                                font = list(color = COL$ink)),
              margin = list(t = 30, r = 10))
  for (i in seq_len(n_axes)) {
    s <- if (i == 1) "" else i
    lay[[paste0("xaxis", s)]] <- ax
    lay[[paste0("yaxis", s)]] <- ax
  }
  do.call(layout, lay) %>%
    config(displaylogo = FALSE,
           modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d", "toggleSpikelines",
                                      "hoverClosestCartesian", "hoverCompareCartesian"))
}

# A row of key numbers separated by thin rules (replaces coloured value boxes)
stat_strip <- function(...) div(class = "stat-strip", ...)
stat_item  <- function(label, value) div(class = "stat", div(class = "stat-label", label),
                                         div(class = "stat-value", value))
