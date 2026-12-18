# Scoring: run a method on the current selection, keep every run of the
# session, and explore one run at a time (volcano, hits, strain profile).

mod_scoring_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 300,
      shiny::radioButtons(ns("method"), "Method", c("CHIME" = "chime", "Quick scoring" = "quick")),
      shiny::selectInput(ns("endpoint"), "Endpoint", .chime_endpoint_choices(names(.chime_endpoint_labels))),
      shiny::numericInput(ns("q_alpha"), "Hit q-value below", 0.05, min = 0.001, max = 0.5, step = 0.001),
      shiny::numericInput(ns("min_score"), "Hit |score| at least (log2)", 0, min = 0, max = 5, step = 0.1),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Advanced",
          shiny::checkboxInput(ns("exclude_flagged"), "Leave out flagged wells", TRUE),
          shiny::checkboxInput(ns("exclude_failed"), "Leave out plates that failed QC", TRUE),
          shiny::conditionalPanel(
            "input.method == 'chime'", ns = ns,
            shiny::selectInput(ns("preset"), "Engine settings",
                               c("Benchmark (default)" = "benchmark",
                                 "Robust to outlying values" = "robust",
                                 "No plate weights or spatial correction" = "none"))
          ),
          shiny::conditionalPanel(
            "input.method == 'quick'", ns = ns,
            shiny::checkboxInput(ns("adjust_batch"), "Adjust for batch where possible", TRUE),
            shiny::numericInput(ns("pseudo"), "Pseudocount (fraction of plate median)", 0.05, min = 0, max = 1, step = 0.01)
          )
        )
      ),
      shiny::uiOutput(ns("run_target")),
      shiny::actionButton(ns("run"), "Run", class = "btn-primary w-100"),
      shiny::hr(),
      shiny::selectInput(ns("run_id"), "Show run", choices = character(0)),
      shiny::downloadButton(ns("dl_scores"), "Download scores (CSV)", class = "btn-sm btn-outline-primary w-100")
    ),
    shiny::uiOutput(ns("summary")),
    bslib::navset_card_underline(
      id = ns("tabs"),
      bslib::nav_panel(
        "Volcano",
        shiny::selectInput(ns("contrast"), NULL, choices = character(0), width = "400px"),
        shiny::p(class = "small text-muted", "Click a point to see that strain's profile."),
        plotly::plotlyOutput(ns("volcano"), height = "520px")
      ),
      bslib::nav_panel("Hits", DT::DTOutput(ns("hits"))),
      bslib::nav_panel("All scores", DT::DTOutput(ns("scores"))),
      bslib::nav_panel(
        "Strain",
        shiny::selectizeInput(ns("gene"), "Strain", choices = NULL, width = "300px"),
        bslib::layout_columns(
          col_widths = c(5, 7),
          plotly::plotlyOutput(ns("profile"), height = "420px"),
          plotly::plotlyOutput(ns("gene_curves"), height = "420px")
        )
      ),
      bslib::nav_panel("Plates", shiny::uiOutput(ns("notes")), DT::DTOutput(ns("plates"))),
      bslib::nav_panel("Compare runs", shiny::uiOutput(ns("compare_ui")), DT::DTOutput(ns("compare"))),
      bslib::nav_panel("R code", shiny::p(class = "small text-muted", "R code that reproduces this run:"),
                       shiny::verbatimTextOutput(ns("code")))
    )
  )
}

mod_scoring_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    output$run_target <- shiny::renderUI({
      n <- length(state$tray)
      shiny::p(class = "small", if (n) sprintf("Runs on the selection \"%s\" (%d plates).", state$tray_name, n)
               else shiny::span(class = "text-danger", "Add plates to the selection first."))
    })

    # The methods differ in the endpoints they take and in their usual cut-off.
    shiny::observeEvent(input$method, {
      quick <- identical(input$method, "quick")
      ends <- .chime_endpoint_choices(if (quick) .chime_quick_endpoints else names(.chime_endpoint_labels))
      keep <- if (input$endpoint %in% ends) input$endpoint else ends[[1]]
      shiny::updateSelectInput(session, "endpoint", choices = ends, selected = keep)
      shiny::updateNumericInput(session, "min_score", value = if (quick) 0.5 else 0)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$run, {
      if (!length(state$tray)) return(shiny::showNotification("The selection is empty.", type = "warning"))
      ck <- chime_check_selection(state$ds, state$tray)
      if (!ck$ok) {
        return(shiny::showNotification(paste("The selection is not ready:",
          paste(ck$checks$Message[ck$checks$Level == "error"], collapse = " ")), type = "error", duration = 10))
      }
      sel <- chime_select(state$ds, plates = state$tray, growth_only = FALSE, name = state$tray_name)
      score <- function() {
        if (identical(input$method, "quick")) {
          chime_score_quick(state$ds, sel, endpoint = input$endpoint, exclude_flagged = input$exclude_flagged,
                            exclude_failed_plates = input$exclude_failed, adjust_batch = input$adjust_batch,
                            pseudo = input$pseudo, q_alpha = input$q_alpha, min_score = input$min_score)
        } else {
          chime_score(state$ds, sel, endpoint = input$endpoint, preset = input$preset,
                      exclude_flagged = input$exclude_flagged, exclude_failed_plates = input$exclude_failed,
                      min_score = input$min_score, fdr_alpha = input$q_alpha)
        }
      }
      res <- shiny::withProgress(message = "Scoring", value = 0.3, tryCatch(
        score(),
        error = function(e) { .app_notify_error(e, "Scoring failed"); NULL }))
      shiny::req(res)
      if (!nrow(res$scores)) {
        return(shiny::showNotification(paste(c("Nothing could be scored.", res$notes), collapse = " "),
                                       type = "error", duration = 10))
      }
      state$run_counter <- state$run_counter + 1L
      rid <- sprintf("Run %d: %s, %s, %s, %s", state$run_counter, sel$name, res$meta$method, res$settings$endpoint, format(Sys.time(), "%H:%M"))
      res$meta$run_id <- rid
      res$meta$dataset_file <- state$ds_file
      state$runs[[rid]] <- res
      shiny::updateSelectInput(session, "run_id", choices = rev(names(state$runs)), selected = rid)
    })
    shiny::observeEvent(state$ds, shiny::updateSelectInput(session, "run_id", choices = character(0)), ignoreInit = TRUE)

    run <- shiny::reactive({
      shiny::req(input$run_id, input$run_id %in% names(state$runs))
      state$runs[[input$run_id]]
    })
    shiny::observeEvent(run(), {
      s <- run()$scores
      ct <- unique(paste(s$Media, s$Drug, sep = " \u00b7 "))
      shiny::updateSelectInput(session, "contrast", choices = ct, selected = ct[1])
      g <- sort(unique(s$Gene))
      top <- chime_hits(run())$Gene
      shiny::updateSelectizeInput(session, "gene", choices = g, selected = if (length(top)) top[1] else g[1], server = TRUE)
    })
    contrast <- shiny::reactive({
      shiny::req(input$contrast)
      parts <- strsplit(input$contrast, " \u00b7 ", fixed = TRUE)[[1]]
      list(media = parts[1], drug = parts[2])
    })

    output$summary <- shiny::renderUI({
      if (!length(state$runs)) return(bslib::card(shiny::p(class = "text-muted",
        "No runs yet. Build a selection in the Catalogue, then press Run.")))
      r <- run(); s <- r$scores
      bslib::layout_columns(
        fill = FALSE,
        bslib::value_box("Plates", sprintf("%d (%d untreated)", nrow(r$plates), sum(r$plates$Role == "control")), theme = "light"),
        bslib::value_box("Treatments scored", length(unique(paste(s$Media, s$Drug))), theme = "light"),
        bslib::value_box("Hits", sprintf("%d (%d sensitive)", sum(s$Hit), sum(s$Hit & s$Score < 0)), theme = "light"),
        bslib::value_box("Method", sprintf("%s \u00b7 %s", r$meta$method, r$settings$endpoint), theme = "light")
      )
    })

    volcano_drawn <- shiny::reactiveVal(FALSE)
    output$volcano <- plotly::renderPlotly({
      ct <- contrast()
      # plotly cannot draw repelled labels; names show on hover
      g <- plot_chime_volcano(run(), ct$media, ct$drug, label_top = 0)
      p <- plotly::ggplotly(g, tooltip = "text", source = session$ns("volcano")) |>
        plotly::event_register("plotly_click") |>
        plotly::config(displaylogo = FALSE)
      volcano_drawn(TRUE)
      p
    })
    click_volcano <- shiny::reactive({
      shiny::req(volcano_drawn())
      plotly::event_data("plotly_click", source = session$ns("volcano"))
    })
    shiny::observeEvent(click_volcano(), {
      ev <- click_volcano()
      if (!is.null(ev$key) && nzchar(ev$key)) {
        shiny::updateSelectizeInput(session, "gene", selected = ev$key,
                                    choices = sort(unique(run()$scores$Gene)), server = TRUE)
        bslib::nav_select("tabs", "Strain")
      }
    })

    fmt_scores <- function(s) {
      num <- intersect(c("Score", "SE", "CI_Low", "CI_High", "t", "Mean_Control", "Mean_Treated",
                         "S2", "S2_Post", "DF_Residual"), names(s))
      s[num] <- lapply(s[num], round, 3)
      s$P_Value <- signif(s$P_Value, 3); s$Q_Value <- signif(s$Q_Value, 3)
      s
    }
    output$hits <- DT::renderDT(.app_dt(fmt_scores(chime_hits(run()))))
    output$scores <- DT::renderDT(.app_dt(fmt_scores(run()$scores), filter = "top"))

    output$notes <- shiny::renderUI({
      n <- run()$notes
      if (length(n)) shiny::tags$ul(class = "small", lapply(n, shiny::tags$li))
    })
    output$plates <- DT::renderDT({
      r <- run()
      p <- r$plates
      if (inherits(r, "chime_result")) {
        # an untreated plate has one weight per treatment it is compared with
        w <- r$plate_weights
        p$Weight <- vapply(p$Plate_ID, function(i) {
          paste(unique(format(round(w$Plate_Weight[w$Plate == i], 2), nsmall = 2)), collapse = ", ")
        }, "")
        p$Spatial <- ifelse(p$Plate_ID %in% r$spatial$Plate, "corrected", "")
      }
      .app_dt(p)
    })

    output$profile <- plotly::renderPlotly({
      shiny::req(input$gene)
      plotly::ggplotly(plot_chime_profile(run(), input$gene), tooltip = "text") |> plotly::config(displaylogo = FALSE)
    })
    output$gene_curves <- plotly::renderPlotly({
      shiny::req(input$gene)
      r <- run(); ct <- contrast()
      pl <- r$plates$Plate_ID[r$plates$Media == ct$media & (r$plates$Drug == ct$drug | r$plates$Role == "control")]
      pl <- utils::head(pl, 12)
      g <- plot_chime_growth_curves(state$ds, pl, genes = input$gene, only_genes = TRUE)
      plotly::ggplotly(g, tooltip = "text") |> plotly::config(displaylogo = FALSE)
    })

    output$compare_ui <- shiny::renderUI({
      if (length(state$runs) < 2) return(shiny::p(class = "text-muted", "Make at least two runs to compare them."))
      shiny::selectInput(session$ns("other"), "Compare the shown run with", choices = setdiff(rev(names(state$runs)), input$run_id))
    })
    output$compare <- DT::renderDT({
      shiny::req(input$other, input$other %in% names(state$runs))
      cmp <- chime_compare_results(run(), state$runs[[input$other]])
      .app_dt(cmp, filter = "top")
    })

    output$code <- shiny::renderText(chime_result_code(run(), dataset_file = run()$meta$dataset_file))

    output$dl_scores <- shiny::downloadHandler(
      filename = function() paste0(gsub("[^A-Za-z0-9_-]+", "_", input$run_id), ".csv"),
      content = function(file) utils::write.csv(run()$scores, file, row.names = FALSE)
    )
  })
}
