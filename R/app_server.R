#' The application server
#'
#' Shared state lives in one `reactiveValues`: the open dataset, the plates in
#' the selection tray, saved selections and the runs of this session.
#' @noRd
app_server <- function(input, output, session) {
  state <- shiny::reactiveValues(
    ds = NULL, ds_file = NULL,
    tray = character(0), tray_name = "selection 1",
    selections = list(), runs = list(), run_counter = 0L
  )

  mod_dataset_server("dataset", state, initial = shiny::getShinyOption("cgx_dataset"))
  mod_catalogue_server("catalogue", state)
  mod_plate_qc_server("qc", state)
  mod_scoring_server("scoring", state)

  output$nav_status <- shiny::renderText({
    if (is.null(state$ds)) return("No dataset open")
    sprintf("%s \u00b7 %d plates in selection \u00b7 %d run(s)", state$ds$meta$name, length(state$tray), length(state$runs))
  })
  output$about_versions <- shiny::renderUI({
    shiny::tags$small(sprintf("CGExplorer %s \u00b7 limma %s \u00b7 untreated label \"%s\"",
                              utils::packageVersion("CGExplorer"), utils::packageVersion("limma"),
                              chime_options()$control_label))
  })
}

# Small UI helpers -----------------------------------------------------------

.app_notify_error <- function(e, what) {
  shiny::showNotification(paste0(what, ": ", conditionMessage(e)), type = "error", duration = 8)
}

.app_dt <- function(d, selection = "none", page = 15, filter = "none", ...) {
  DT::datatable(d, rownames = FALSE, selection = selection, filter = filter,
                options = list(pageLength = page, scrollX = TRUE, dom = "ftip", ...))
}
