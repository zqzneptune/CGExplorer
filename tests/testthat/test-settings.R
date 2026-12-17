test_that("chime_options() reads, sets, validates and resets", {
  on.exit(chime_options(reset = TRUE))
  chime_options(reset = TRUE)
  expect_identical(chime_options(), list(control_label = "Untreated", timezone = "UTC"))
  old <- chime_options(control_label = "Vehicle")
  expect_identical(old, list(control_label = "Untreated"))
  expect_identical(chime_options()$control_label, "Vehicle")
  do.call(chime_options, old)
  expect_identical(chime_options()$control_label, "Untreated")
  expect_error(chime_options(control_label = ""), "non-empty")
  expect_error(chime_options(timezone = "Mars/Base"), "Olson")
  expect_error(chime_options(colour = "red"), "Unknown setting")
})

test_that("timezone setting is the default for stored plates", {
  on.exit(chime_options(reset = TRUE))
  chime_options(timezone = "Europe/Berlin")
  lay <- expand.grid(Column = 1:24, Row = LETTERS[1:16], stringsAsFactors = FALSE)
  lay$Gene <- "g"; lay$Type <- "Mutant"
  g <- data.frame(DateTime = "2026-01-15 10:00:00", Row = lay$Row, Column = lay$Column,
                  OD = 0.1, Time_Hours = 0, Read_ID = "P_R001")
  p <- chime_storage_plate("B", "P", "P", "S1", layout = lay, growth = g)
  expect_identical(p@timezone, "Europe/Berlin")
})
