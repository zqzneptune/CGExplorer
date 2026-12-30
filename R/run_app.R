#' Run the CGExplorer app
#'
#' Opens the app in a browser. Open a dataset file (see [chime_dataset()]) in
#' the sidebar, or pass one here.
#'
#' @param dataset Optional dataset to open at start: a path to a dataset file
#'   or a [chime_dataset()] object.
#' @param control_label,timezone Optional package settings for this session
#'   (see [chime_options()] and [chime_conventions]). `NULL` keeps the
#'   current setting.
#' @param max_upload_mb Largest dataset file that can be uploaded through the
#'   browser (default 2048 MB). Opening a local path has no limit.
#' @param ... Passed to [shiny::shinyApp()] `options` (for example
#'   `launch.browser`, `port`).
#' @return A Shiny app object; printing it runs the app.
#' @examples
#' if (interactive()) {
#'   run_cgexplorer_app(chime_example_dataset())
#' }
#' @export
run_cgexplorer_app <- function(dataset = NULL, control_label = NULL, timezone = NULL,
                               max_upload_mb = 2048, ...) {
  set <- Filter(Negate(is.null), list(control_label = control_label, timezone = timezone))
  if (length(set)) do.call(chime_options, set)
  options(shiny.maxRequestSize = max_upload_mb * 1024^2)
  shiny::shinyOptions(cgx_dataset = dataset)
  shiny::shinyApp(ui = app_ui, server = app_server, options = list(...))
}
