# The well-endpoint vocabulary: one list of names and labels, used by the
# dataset contract, the scoring functions, the plots and the app. A new
# endpoint is added here and becomes available everywhere.
#
# The names match the CHIME engine, so a table produced here can be scored
# without renaming anything.

.chime_endpoint_labels <- c(
  Growth_AUC               = "Growth AUC",
  Growth_Max_OD            = "Max OD",
  Growth_Delta_OD          = "OD increase",
  Biofilm_Stain_OD         = "Biofilm stain",
  Biofilm_Growth_Adjusted  = "Biofilm, growth-adjusted"
)

# Endpoints [chime_blank_correct()] computes, and so the ones every function
# can use. Biofilm_Growth_Adjusted comes from chime_decouple_biofilm().
.chime_quick_endpoints <- c("Growth_AUC", "Growth_Max_OD", "Growth_Delta_OD", "Biofilm_Stain_OD")

#' Endpoint names, labelled for a UI control: `c("Growth AUC" = "Growth_AUC", ...)`.
#' @noRd
.chime_endpoint_choices <- function(endpoints = .chime_quick_endpoints, extra = NULL) {
  c(stats::setNames(endpoints, unname(.chime_endpoint_labels[endpoints])), extra)
}
