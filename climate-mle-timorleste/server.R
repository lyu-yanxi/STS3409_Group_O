# server.R -- wires the modules together.
# The MLE Engine returns the current fit; Member B's modules read it.

function(input, output, session) {
  mod_explorer_server("explorer")
  fit <- mod_mle_server("mle")          # reactive "mle_fit" object (or NULL)
  mod_surface_server("surface", fit)
  mod_inference_server("inference", fit)
}
