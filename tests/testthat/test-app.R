test_that("app opens a dataset, builds a selection and scores it", {
  ds <- chime_example_dataset()
  f <- tempfile(fileext = ".rds")
  chime_write_dataset(ds, f)
  # No browser registers plotly events in testServer; only that warning is muffled.
  muffle_plotly <- function(w) if (grepl("is not registered", conditionMessage(w))) invokeRestart("muffleWarning")
  withCallingHandlers(shiny::testServer(app_server, {
    session$setInputs(`dataset-path` = f)
    session$setInputs(`dataset-open_path` = 1)
    expect_equal(nrow(state$ds$plates), 4)

    session$setInputs(`catalogue-f_qc` = TRUE, `catalogue-f_growth` = TRUE)
    session$setInputs(`catalogue-add_all` = 1)
    expect_setequal(state$tray, ds$plates$Plate_ID)

    session$setInputs(`catalogue-tray_name` = "mine", `catalogue-save` = 1)
    expect_named(state$selections, "mine")

    session$setInputs(`scoring-method` = "quick", `scoring-endpoint` = "Growth_AUC",
                      `scoring-exclude_flagged` = TRUE, `scoring-exclude_failed` = TRUE,
                      `scoring-adjust_batch` = TRUE, `scoring-pseudo` = 0.05,
                      `scoring-q_alpha` = 0.05, `scoring-min_score` = 0.5)
    session$setInputs(`scoring-run` = 1)
    expect_length(state$runs, 1)
    expect_setequal(chime_hits(state$runs[[1]])$Gene, c("g01", "g02"))
    expect_equal(state$runs[[1]]$meta$selection, "mine")

    session$setInputs(`catalogue-clear` = 1)
    expect_length(state$tray, 0)
    session$setInputs(`scoring-run` = 2)
    expect_length(state$runs, 1)
  }), warning = muffle_plotly)
})

test_that("run_cgexplorer_app returns an app", {
  app <- run_cgexplorer_app(chime_example_dataset())
  expect_s3_class(app, "shiny.appobj")
  shiny::shinyOptions(cgx_dataset = NULL)
})

test_that("the app scores with CHIME exactly as the function does", {
  ds <- chime_simulate(format = 96, n_screens = 3, n_reads = 10, seed = 6,
                       artifacts = chime_artifacts(edge = 0.15, evaporation_plates = 1))
  f <- tempfile(fileext = ".rds")
  chime_write_dataset(ds, f)
  muffle_plotly <- function(w) if (grepl("is not registered", conditionMessage(w))) invokeRestart("muffleWarning")
  withCallingHandlers(shiny::testServer(app_server, {
    session$setInputs(`dataset-path` = f)
    session$setInputs(`dataset-open_path` = 1)
    session$setInputs(`catalogue-f_qc` = TRUE, `catalogue-f_growth` = TRUE)
    session$setInputs(`catalogue-add_all` = 1)
    session$setInputs(`scoring-endpoint` = "Biofilm_Growth_Adjusted", `scoring-method` = "chime",
                      `scoring-preset` = "none",
                      `scoring-exclude_flagged` = TRUE, `scoring-exclude_failed` = TRUE,
                      `scoring-q_alpha` = 0.1, `scoring-min_score` = 0.2)
    session$setInputs(`scoring-run` = 1)
    expect_length(state$runs, 1)
    r <- state$runs[[1]]
    expect_s3_class(r, "chime_result")
    want <- chime_score(ds, endpoint = "Biofilm_Growth_Adjusted", preset = "none",
                        fdr_alpha = 0.1, min_score = 0.2)
    expect_equal(r$scores, want$scores)

    # every output of the tab draws for a CHIME run
    session$setInputs(`scoring-run_id` = names(state$runs), `scoring-contrast` = "MediumA \u00b7 DrugA",
                      `scoring-gene` = r$scores$Gene[1])
    for (o in c("summary", "volcano", "hits", "scores", "plates", "profile", "gene_curves", "code")) {
      expect_no_error(output[[paste0("scoring-", o)]])
    }
    expect_match(output[["scoring-code"]], "chime_score(", fixed = TRUE)
  }), warning = muffle_plotly)
})
