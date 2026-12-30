pdf_dataset <- function(control = "Untreated") {
  wells <- data.frame(Well = c("A01", "A02", "A03", "B01"),
                      Gene = c("Blank", "WT", "strainB", "strainA"),
                      Type = c("Blank", "WT_Control", "Mutant", "Mutant"))
  one <- function(id, drug, rep) {
    k <- merge(wells, data.frame(Cycle = 1:4, Time_Hr = 0:3))
    k$OD <- ifelse(k$Type == "Blank", 0.1,
                   ifelse(k$Gene == "strainB", 0.05, 0.1 + 0.1 * k$Time_Hr))   # strainB reads below the blank
    cbind(Plate_ID = id, Batch_ID = "B1", Media = "MediumA", Drug = drug, Bio_Rep = rep, k)
  }
  chime_dataset(rbind(one("P1", "DrugA", 1L), one("P2", control, 1L), one("P3", control, 2L)))
}

test_that("growth-curve panels: one per plate, untreated first", {
  df <- build_growth_curve_data(pdf_dataset(), c("P1", "P2", "P3"))
  expect_equal(nlevels(df$Panel_Title), 3)
  expect_match(levels(df$Panel_Title)[1:2], "^B1 Untreated R")
  expect_match(levels(df$Panel_Title)[3], "^B1 DrugA R1")
  expect_equal(order_growth_curve_strains(df$Gene, df$Type), c("WT", "Blank", "strainA", "strainB"))
})

test_that("the control label decides which panels come first", {
  on.exit(chime_options(reset = TRUE))
  chime_options(control_label = "Vehicle")
  df <- build_growth_curve_data(pdf_dataset("Vehicle"), c("P1", "P2", "P3"))
  expect_match(levels(df$Panel_Title)[1], "^B1 Vehicle R1")
})

test_that("curves are the readings as they are, or minus the blank with no floor", {
  ds <- pdf_dataset()
  raw <- build_growth_curve_data(ds, "P1", "raw")
  expect_equal(sort(raw$OD_Plot), sort(ds$reads$OD[ds$reads$Plate_ID == "P1"]))
  corr <- build_growth_curve_data(ds, "P1", "corrected")
  expect_equal(unique(round(corr$OD_Plot[corr$Gene == "strainB"], 6)), -0.05)
  expect_equal(unique(round(corr$OD_Plot[corr$Gene == "Blank"], 6)), 0)
  wt <- corr[corr$Gene == "WT", ]
  expect_equal(round(wt$OD_Plot[order(wt$Time_Hr)], 6), c(0, 0.1, 0.2, 0.3))
})

test_that("the PDF has one page per strain", {
  ds <- pdf_dataset()
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f))
  calls <- 0
  n <- export_batch_growth_curves_pdf(ds, f, progress = function(i, n, s) calls <<- calls + 1)
  expect_equal(n, 4)
  expect_equal(calls, 4)
  expect_gt(file.size(f), 0)
  expect_equal(export_batch_growth_curves_pdf(ds, f, "P1", mode = "corrected", strains = "WT"), 1)
  expect_error(export_batch_growth_curves_pdf(ds, f, "nope"), "Unknown plate")
  expect_error(export_batch_growth_curves_pdf(ds, f, strains = "nope"), "No strains")
})
