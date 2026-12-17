#' Run the Shiny Application
#'
#' @param control_label,timezone Optional package settings for this session
#'   (see [chime_options()] and [chime_conventions]). `NULL` keeps the
#'   current setting.
#' @param ... arguments to pass to golem_opts.
#' @export
run_cgexplorer_app <- function(control_label = NULL, timezone = NULL, ...) {
  set <- Filter(Negate(is.null), list(control_label = control_label, timezone = timezone))
  if (length(set)) do.call(chime_options, set)
  with_golem_options(
    app = shinyApp(
      ui = app_ui,
      server = app_server
    ),
    golem_opts = list(...)
  )
}
