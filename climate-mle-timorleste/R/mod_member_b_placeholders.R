# =============================================================================
# mod_member_b_placeholders.R  --  STUBS for Member B
#
# Replace these two modules with the real Likelihood Surfaces and
# Inference & Diagnostics modules. Keep the same function names and the
# `fit` argument, so server.R does not need to change.
#
# `fit` is a reactive returning an "mle_fit" object (see R/mle_engine.R and
# docs/HANDOVER_member_B.md), or NULL before the first fit.
# =============================================================================

mod_surface_ui <- function(id) {
  ns <- NS(id)
  card(card_header("Likelihood surface"),
       p(class = "note", "Placeholder for Member B: 2-D contour and 3-D surface of the log-likelihood."),
       p("Everything needed is in the fitted object below: use ", code("fit()$loglik_fun(par)"),
         " to evaluate the log-likelihood on a grid around ", code("fit()$estimate"), "."),
       verbatimTextOutput(ns("preview")))
}
mod_surface_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    output$preview <- renderPrint({
      f <- fit(); req(f)
      cat("Currently fitted:", f$label, "to", f$sample_description, "\n\n")
      str(f[c("params", "estimate", "loglik", "n")], give.attr = FALSE)
    })
  })
}

mod_inference_ui <- function(id) {
  ns <- NS(id)
  card(card_header("Inference & diagnostics"),
       p(class = "note", "Placeholder for Member B: Fisher information, standard errors, Wald and profile-likelihood intervals, ",
         "density and CDF overlays, Q-Q plots and residuals."),
       p("The observed information matrix is already computed: ", code("fit()$hessian"), "."),
       verbatimTextOutput(ns("preview")))
}
mod_inference_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    output$preview <- renderPrint({
      f <- fit(); req(f)
      cat("Observed information (Hessian of -loglik at the MLE):\n"); print(f$hessian)
      cat("\nStandard errors:\n"); print(f$se)
    })
  })
}
