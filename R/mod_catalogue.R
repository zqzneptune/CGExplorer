# Catalogue: browse plates, build a selection (a user batch) and check its
# design live. The selection tray in the sidebar shares this module's ns.

mod_selection_tray_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::textInput(ns("tray_name"), "Selection name", value = "selection 1"),
    shiny::uiOutput(ns("tray_status")),
    shiny::div(
      class = "d-flex gap-2 mt-2",
      shiny::actionButton(ns("save"), "Save", class = "btn-sm btn-primary"),
      shiny::actionButton(ns("clear"), "Clear", class = "btn-sm btn-outline-secondary")
    ),
    shiny::selectInput(ns("saved"), "Saved selections", choices = character(0)),
    shiny::actionButton(ns("load"), "Load into tray", class = "btn-sm btn-outline-primary")
  )
}

mod_catalogue_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_header("Filter plates"),
      bslib::layout_columns(
        col_widths = c(3, 3, 3, 3),
        shiny::selectizeInput(ns("f_batch"), "Batch", choices = NULL, multiple = TRUE),
        shiny::selectizeInput(ns("f_media"), "Medium", choices = NULL, multiple = TRUE),
        shiny::selectizeInput(ns("f_drug"), "Treatment", choices = NULL, multiple = TRUE),
        shiny::div(
          shiny::checkboxInput(ns("f_qc"), "Passed plate QC only", value = TRUE),
          shiny::checkboxInput(ns("f_growth"), "With growth reads only", value = TRUE)
        )
      )
    ),
    bslib::card(
      bslib::card_header(
        class = "d-flex justify-content-between align-items-center",
        shiny::span("Plates"),
        shiny::div(
          class = "d-flex gap-2",
          shiny::actionButton(ns("add_rows"), "Add selected rows", class = "btn-sm btn-primary"),
          shiny::actionButton(ns("add_all"), "Add all filtered", class = "btn-sm btn-outline-primary"),
          shiny::actionButton(ns("remove_rows"), "Remove selected rows", class = "btn-sm btn-outline-secondary")
        )
      ),
      DT::DTOutput(ns("table"))
    ),
    bslib::layout_columns(
      col_widths = c(5, 7),
      bslib::card(bslib::card_header("Design of the selection"), DT::DTOutput(ns("design"))),
      bslib::card(bslib::card_header("Checks"), shiny::uiOutput(ns("checks")))
    )
  )
}

mod_catalogue_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(state$ds, {
      p <- state$ds$plates
      shiny::updateSelectizeInput(session, "f_batch", choices = sort(unique(p$Batch_ID)), server = TRUE)
      shiny::updateSelectizeInput(session, "f_media", choices = sort(unique(p$Media)), server = TRUE)
      shiny::updateSelectizeInput(session, "f_drug", choices = sort(unique(p$Drug)), server = TRUE)
      shiny::updateSelectInput(session, "saved", choices = character(0))
    })

    filtered <- shiny::reactive({
      shiny::req(state$ds)
      s <- chime_select(state$ds,
                        batches = if (length(input$f_batch)) input$f_batch,
                        media = if (length(input$f_media)) input$f_media,
                        drugs = if (length(input$f_drug)) input$f_drug,
                        qc_passed = isTRUE(input$f_qc), growth_only = isTRUE(input$f_growth))
      p <- state$ds$plates
      p[p$Plate_ID %in% s$plates, , drop = FALSE]
    })

    table_data <- function(p) {
      data.frame(
        In = ifelse(p$Plate_ID %in% state$tray, "\u2713", ""),
        Plate = p$Plate_ID, Batch = p$Batch_ID, Medium = p$Media, Treatment = p$Drug,
        Rep = p$Bio_Rep, Wells = p$N_Wells, Reads = p$N_Reads, Stain = ifelse(p$Has_Stain, "yes", "no"),
        `Plate QC` = ifelse(p$QC_Passed, "passed", "FAILED"), Flagged = p$N_Flagged,
        check.names = FALSE, stringsAsFactors = FALSE
      )
    }

    output$table <- DT::renderDT({
      .app_dt(table_data(filtered()), selection = "multiple", page = 15)
    })
    proxy <- DT::dataTableProxy("table")
    shiny::observeEvent(state$tray, {
      shiny::req(state$ds)
      DT::replaceData(proxy, table_data(shiny::isolate(filtered())), rownames = FALSE,
                      resetPaging = FALSE, clearSelection = "all")
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$add_rows, {
      rows <- input$table_rows_selected
      if (!length(rows)) return(shiny::showNotification("Select rows in the table first.", type = "warning"))
      state$tray <- union(state$tray, filtered()$Plate_ID[rows])
    })
    shiny::observeEvent(input$add_all, state$tray <- union(state$tray, filtered()$Plate_ID))
    shiny::observeEvent(input$remove_rows, {
      rows <- input$table_rows_selected
      state$tray <- setdiff(state$tray, filtered()$Plate_ID[rows])
    })
    shiny::observeEvent(input$clear, state$tray <- character(0))
    shiny::observeEvent(input$tray_name, state$tray_name <- input$tray_name)

    check <- shiny::reactive({
      shiny::req(state$ds, length(state$tray) > 0)
      chime_check_selection(state$ds, state$tray)
    })

    output$tray_status <- shiny::renderUI({
      n <- length(state$tray)
      if (!n) return(shiny::p(class = "small text-muted", "Empty. Add plates in the Catalogue."))
      ck <- check()
      ne <- sum(ck$checks$Level == "error"); nw <- sum(ck$checks$Level == "warning")
      cls <- if (ne) "text-bg-danger" else if (nw) "text-bg-warning" else "text-bg-success"
      txt <- if (ne) sprintf("\u2716 %d error(s)", ne) else if (nw) sprintf("\u26a0 %d warning(s)", nw) else "\u2714 ready"
      shiny::div(class = "small", sprintf("%d plates  ", n), shiny::span(class = paste("badge", cls), txt))
    })

    output$design <- DT::renderDT({
      d <- check()$design
      d$Control <- ifelse(d$Control, "untreated", "")
      .app_dt(d, page = 10)
    })
    output$checks <- shiny::renderUI({
      if (!length(state$tray)) return(shiny::p(class = "text-muted", "The selection is empty."))
      ck <- check()$checks
      if (!nrow(ck)) return(shiny::p(class = "text-success", "\u2714 No problems found."))
      icon <- c(error = "\u2716", warning = "\u26a0", note = "\u2139")
      cls <- c(error = "text-danger", warning = "text-warning-emphasis", note = "text-secondary")
      shiny::tags$ul(class = "list-unstyled", lapply(seq_len(nrow(ck)), function(i) {
        shiny::tags$li(class = cls[[ck$Level[i]]], shiny::strong(icon[[ck$Level[i]]], ck$Level[i]), " ", ck$Message[i])
      }))
    })

    shiny::observeEvent(input$save, {
      if (!length(state$tray)) return(shiny::showNotification("The selection is empty.", type = "warning"))
      nm <- trimws(input$tray_name)
      if (!nzchar(nm)) return(shiny::showNotification("Give the selection a name.", type = "warning"))
      state$selections[[nm]] <- chime_select(state$ds, plates = state$tray, growth_only = FALSE, name = nm)
      shiny::updateSelectInput(session, "saved", choices = names(state$selections), selected = nm)
      shiny::showNotification(sprintf("Saved \"%s\" (%d plates).", nm, length(state$tray)), type = "message")
    })
    shiny::observeEvent(input$load, {
      s <- state$selections[[input$saved]]
      shiny::req(s)
      state$tray <- s$plates
      shiny::updateTextInput(session, "tray_name", value = s$name)
    })
  })
}
