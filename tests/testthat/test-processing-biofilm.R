test_that("compute_relative_biofilm preserves growth wells with missing stain rows", {
  growth_m <- data.frame(
    Row = c("A", "A"),
    Column = c(1L, 2L),
    Well_ID = c("A01", "A02"),
    Type = c("Mutant", "Mutant"),
    Gene = c("g001", "g002"),
    Growth_Endpoint_OD = c(1.0, 0.8),
    stringsAsFactors = FALSE
  )
  biofilm_m <- data.frame(
    Row = "A",
    Column = 1L,
    Well_ID = "A01",
    Type = "Mutant",
    Gene = "g001",
    Biofilm_Mean_OD = 0.5,
    Biofilm_Stain_OD = 0.5,
    Biofilm_SD_OD = 0.05,
    stringsAsFactors = FALSE
  )

  res <- compute_relative_biofilm(growth_m, biofilm_m)

  expect_equal(nrow(res), 2L)
  expect_equal(res$Well_ID, c("A01", "A02"))
  expect_equal(res$Biofilm_Score_RB[1], 0.5)
  expect_true(is.na(res$Biofilm_Stain_OD[2]))
  expect_true(is.na(res$Biofilm_Score_RB[2]))
  expect_equal(res$Growth_Endpoint_OD[2], 0.8)
})

test_that("compute_relative_biofilm returns NULL when biofilm_m is NULL", {
  growth_m <- data.frame(Well_ID = "A01", Growth_Endpoint_OD = 1.0)
  expect_null(compute_relative_biofilm(growth_m, NULL))
})
