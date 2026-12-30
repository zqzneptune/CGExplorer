test_that("the interactive plate map draws with every colour scale", {
  ep <- chime_endpoints(chime_example_dataset(), plates = "P3")
  scales <- names(CGExplorer:::.plate_map_palettes)
  expect_true(all(c("plasma", "magma", "inferno", "cividis") %in% scales))
  for (s in scales) {
    p <- plot_plate_qc_layout(ep, metric = "Growth_AUC", colorscale = s)
    expect_s3_class(p, "plotly")
    expect_silent(built <- plotly::plotly_build(p))     # colours are resolved here
    expect_gte(length(built$x$data), 3)                 # blanks, wild type, strains
  }
  expect_error(plot_plate_qc_layout(ep, metric = "Growth_AUC", colorscale = "nope"), "colorscale")
  expect_error(plot_plate_qc_layout(ep, metric = "nope"), "No column")
  expect_error(plot_plate_qc_layout(chime_endpoints(chime_example_dataset()), "Growth_AUC"), "one plate")
})

test_that("replicate growth curves are drawn", {
  d <- data.frame(Time_Hours = rep(0:2, 2), OD_Raw = c(0.1, 0.2, 0.4, 0.12, 0.22, 0.45),
                  Row = "A", Column = rep(1:2, each = 3), Gene = "g001",
                  Rep_Suffix = rep(c("P1", "P2"), each = 3))
  expect_s3_class(plot_replicate_growth_curves(d, stain_hr = 2), "plotly")
})
