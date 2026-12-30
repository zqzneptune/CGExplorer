#' The application user interface
#'
#' A thin layer over the exported functions: every number shown comes from a
#' `chime_*` function.
#' @noRd
app_ui <- function(request) {
  bslib::page_navbar(
    title = "CGExplorer",
    id = "nav",
    theme = bslib::bs_theme(version = 5, primary = "#257de0", "navbar-bg" = "#ffffff"),
    fillable = FALSE,
    sidebar = bslib::sidebar(
      width = 310,
      title = "Dataset & selection",
      mod_dataset_ui("dataset"),
      shiny::hr(),
      mod_selection_tray_ui("catalogue")
    ),
    bslib::nav_panel("Catalogue", mod_catalogue_ui("catalogue")),
    bslib::nav_panel("Plate QC", mod_plate_qc_ui("qc")),
    bslib::nav_panel("Scoring", mod_scoring_ui("scoring")),
    bslib::nav_panel(
      "About",
      bslib::card(
        bslib::card_header("About CGExplorer"),
        shiny::p("CGExplorer explores chemogenomic plate-reader screens. Open a dataset file,",
                 "choose plates in the Catalogue, check them in Plate QC and score them in Scoring."),
        shiny::p("Nothing you do here changes the dataset: selections and runs live only in this",
                 "session. Every run shows the R code that reproduces it in a script."),
        shiny::p("CHIME is the full method: a hierarchical model with empirical-Bayes moderation,",
                 "plate weights and a correction for spatial artifacts. Quick scoring (plate",
                 "normalisation and limma moderated t-tests) is for trying out selections."),
        shiny::uiOutput("about_versions")
      )
    ),
    bslib::nav_spacer(),
    bslib::nav_item(shiny::textOutput("nav_status", inline = TRUE))
  )
}
