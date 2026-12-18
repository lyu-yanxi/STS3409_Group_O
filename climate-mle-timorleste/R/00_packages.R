# Packages used by the app. Files in R/ are sourced automatically by Shiny
# (alphabetical order), so this one is named 00_ to load first.
suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(plotly)
  library(DT)
})
# numDeriv is called with numDeriv:: (no library() needed)
