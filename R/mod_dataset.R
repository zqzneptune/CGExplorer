# Open a dataset file (D-20): upload, a local path, or one passed at launch.

mod_dataset_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::fileInput(ns("file"), "Open dataset (.rds)", accept = ".rds"),
    shiny::div(
      class = "d-flex gap-2 align-items-end",
      shiny::textInput(ns("path"), "or a path on this computer", placeholder = "~/data/screen.rds", width = "100%"),
      shiny::actionButton(ns("open_path"), "Open", class = "btn-sm btn-outline-primary mb-3")
    ),
    shiny::uiOutput(ns("summary"))
  )
}

mod_dataset_server <- function(id, state, initial = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    open <- function(file, label = file) {
      tryCatch({
        ds <- chime_read_dataset(file)
        state$ds <- ds
        state$ds_file <- label
        state$tray <- character(0)
        state$selections <- list()
        state$runs <- list()
        shiny::showNotification(sprintf("Opened %s: %d plates", ds$meta$name, nrow(ds$plates)), type = "message")
      }, error = function(e) .app_notify_error(e, "Could not open the dataset"))
    }
    if (!is.null(initial)) {
      if (inherits(initial, "chime_dataset")) {
        state$ds <- initial; state$ds_file <- NULL  # no file: the run code says so
      } else {
        open(path.expand(initial), initial)
      }
    }
    shiny::observeEvent(input$file, open(input$file$datapath, input$file$name))
    shiny::observeEvent(input$open_path, {
      shiny::req(nzchar(input$path))
      open(path.expand(input$path), input$path)
    })
    output$summary <- shiny::renderUI({
      ds <- state$ds
      if (is.null(ds)) return(shiny::p(class = "text-muted small", "No dataset open."))
      p <- ds$plates
      ctrl <- chime_options()$control_label
      shiny::div(
        class = "small",
        shiny::strong(ds$meta$name), shiny::br(),
        sprintf("%d plates \u00b7 %d batches \u00b7 %d media \u00b7 %d treatments", nrow(p), length(unique(p$Batch_ID)),
                length(unique(p$Media)), length(unique(p$Drug))), shiny::br(),
        sprintf("%d untreated (\"%s\") \u00b7 %d failed plate QC \u00b7 %d flagged wells",
                sum(p$Drug %in% ctrl), ctrl, sum(!p$QC_Passed), sum(p$N_Flagged)),
        if (!any(p$Drug %in% ctrl)) shiny::div(class = "text-danger mt-1",
          sprintf("No plate has the untreated label \"%s\". Restart with run_cgexplorer_app(control_label = ...).", ctrl))
      )
    })
  })
}
