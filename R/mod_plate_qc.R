# Plate QC: plate maps and growth curves with QC flags highlighted.

mod_plate_qc_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 280,
      shiny::radioButtons(ns("scope"), "Plates", c("In the selection" = "tray", "All plates" = "all")),
      shiny::selectizeInput(ns("plate"), "Plate", choices = NULL),
      shiny::div(
        class = "d-flex gap-2",
        shiny::actionButton(ns("prev"), "\u2190 Previous", class = "btn-sm btn-outline-secondary"),
        shiny::actionButton(ns("nxt"), "Next \u2192", class = "btn-sm btn-outline-secondary")
      ),
      shiny::hr(),
      shiny::selectInput(ns("value"), "Plate map colour",
                         .chime_endpoint_choices(extra = c("Well type" = "Type"))),
      shiny::selectizeInput(ns("genes"), "Highlight strains (up to 3)", choices = NULL, multiple = TRUE,
                            options = list(maxItems = 3)),
      shiny::checkboxInput(ns("raw"), "Raw OD (no blank correction)", FALSE),
      shiny::p(class = "small text-muted", "Click a well in the plate map to highlight its strain.")
    ),
    bslib::layout_columns(
      col_widths = c(6, 6),
      bslib::card(full_screen = TRUE, bslib::card_header("Plate map"), plotly::plotlyOutput(ns("map"), height = "430px")),
      bslib::card(full_screen = TRUE, bslib::card_header("Growth curves"), plotly::plotlyOutput(ns("curves"), height = "430px"))
    ),
    bslib::card(bslib::card_header("Flagged wells on this plate"), DT::DTOutput(ns("flags")))
  )
}

mod_plate_qc_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    choices <- shiny::reactive({
      shiny::req(state$ds)
      p <- state$ds$plates
      if (identical(input$scope, "tray") && length(state$tray)) p <- p[p$Plate_ID %in% state$tray, , drop = FALSE]
      stats::setNames(p$Plate_ID, sprintf("%s (%s, %s)%s", p$Plate_ID, p$Media, p$Drug,
                                          ifelse(p$N_Flagged > 0 | !p$QC_Passed, " \u26a0", "")))
    })
    shiny::observe({
      ch <- choices()
      sel <- shiny::isolate(input$plate)
      shiny::updateSelectizeInput(session, "plate", choices = ch,
                                  selected = if (!is.null(sel) && sel %in% ch) sel else ch[1], server = TRUE)
    })
    step <- function(d) {
      ch <- unname(choices()); i <- match(input$plate, ch)
      if (is.na(i)) return()
      shiny::updateSelectizeInput(session, "plate", selected = ch[(i - 1 + d) %% length(ch) + 1], choices = choices(), server = TRUE)
    }
    shiny::observeEvent(input$prev, step(-1))
    shiny::observeEvent(input$nxt, step(1))

    plate <- shiny::reactive({
      shiny::req(state$ds, input$plate, input$plate %in% state$ds$plates$Plate_ID)
      input$plate
    })
    shiny::observeEvent(plate(), {
      g <- sort(unique(state$ds$wells$Gene[state$ds$wells$Plate_ID == plate() & state$ds$wells$Type %in% c("Mutant", "Reference")]))
      shiny::updateSelectizeInput(session, "genes", choices = g, selected = intersect(input$genes, g), server = TRUE)
    })
    endpoints <- shiny::reactive({
      p <- plate()
      if (!state$ds$plates$Has_Growth[state$ds$plates$Plate_ID == p]) return(NULL)
      chime_endpoints(state$ds, p)
    })

    map_drawn <- shiny::reactiveVal(FALSE)
    output$map <- plotly::renderPlotly({
      g <- plot_chime_plate_map(state$ds, plate(), value = input$value, endpoints = endpoints())
      p <- plotly::ggplotly(g, tooltip = "text", source = session$ns("map")) |>
        plotly::event_register("plotly_click") |>
        plotly::config(displaylogo = FALSE)
      map_drawn(TRUE)
      p
    })
    click_map <- shiny::reactive({
      shiny::req(map_drawn())
      plotly::event_data("plotly_click", source = session$ns("map"))
    })
    shiny::observeEvent(click_map(), {
      ev <- click_map()
      w <- state$ds$wells
      w <- w[w$Plate_ID == plate(), , drop = FALSE]
      rows <- rev(sort(unique(c(LETTERS[seq_len(if (max(w$Col) > 12) 16 else 8)], w$Row))))
      hit <- w[w$Col == round(ev$x) & w$Row == rows[round(ev$y)], , drop = FALSE]
      if (nrow(hit) && hit$Type[1] %in% c("Mutant", "Reference")) {
        shiny::updateSelectizeInput(session, "genes", selected = utils::head(union(hit$Gene[1], input$genes), 3))
      }
    })
    output$curves <- plotly::renderPlotly({
      p <- plate()
      shiny::validate(shiny::need(state$ds$plates$Has_Growth[state$ds$plates$Plate_ID == p], "This plate has no growth reads."))
      g <- plot_chime_growth_curves(state$ds, p, genes = input$genes, blank_corrected = !isTRUE(input$raw))
      plotly::ggplotly(g, tooltip = "text") |> plotly::config(displaylogo = FALSE)
    })
    output$flags <- DT::renderDT({
      wf <- state$ds$well_flags
      wf <- wf[wf$Plate_ID == plate() & !.chime_flag_ok(wf$QC_Flag), , drop = FALSE]
      w <- state$ds$wells
      wf <- merge(wf, w[w$Plate_ID == plate(), c("Well", "Gene", "Type")], by = "Well", all.x = TRUE)
      .app_dt(wf[c("Well", "Gene", "Type", "QC_Flag")], page = 8)
    })
  })
}
