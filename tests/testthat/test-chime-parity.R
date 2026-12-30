# The packaged engine against the reference implementation it was ported from.
#
# fixtures/golden_chime.csv holds the reference's answers for five synthetic
# designs, so the comparison runs everywhere. With CHIME_REF_SCRIPT set to the
# reference script, the package is also compared with it directly.

run_pkg <- function(design) {
  do.call(CGExplorer:::.chime_score_table,
          c(list(design[[1]], metric = "Value", control_drug = "Untreated"), design[[2]]))
}

compare_scores <- function(got, want, tolerance) {
  m <- merge(got, want, by = c("Gene", "Drug"), suffixes = c(".got", ".want"))
  expect_equal(nrow(m), nrow(want))
  expect_equal(nrow(m), nrow(got))
  for (v in parity_columns) {
    expect_equal(m[[paste0(v, ".got")]], m[[paste0(v, ".want")]], tolerance = tolerance, info = v)
  }
}

test_that("the engine reproduces the stored reference results", {
  golden <- utils::read.csv(test_path("fixtures", "golden_chime.csv"))
  designs <- parity_designs()
  expect_setequal(unique(golden$Design), names(designs))
  for (n in names(designs)) {
    # the surface fit goes through BLAS, so other platforms differ in the
    # last digits
    compare_scores(run_pkg(designs[[n]])$scores, golden[golden$Design == n, ], tolerance = 1e-6)
  }
})

test_that("the engine matches the reference script to 1e-10", {
  ref_path <- Sys.getenv("CHIME_REF_SCRIPT", unset = "")
  skip_if_not(nzchar(ref_path) && file.exists(ref_path),
              "Set CHIME_REF_SCRIPT to compare with the reference script")
  ref <- load_reference(ref_path)
  designs <- parity_designs()
  for (n in names(designs)) {
    pkg <- run_pkg(designs[[n]])
    want <- run_reference(ref, designs[[n]])
    compare_scores(pkg$scores, want$scores, tolerance = 1e-10)
    expect_identical(pkg$collapse$applied, want$collapse$applied)
    expect_equal(unique(pkg$scores$Spatial_Plates_Detrended), unique(want$scores$Spatial_Plates_Detrended))
  }
})

test_that("the designs cover what they are meant to cover", {
  d <- parity_designs()
  expect_true(run_pkg(d$nested)$collapse$applied)
  expect_false(run_pkg(d$one_plate_per_cell)$collapse$applied)
  flagged <- run_pkg(d$flagged_collapsed)
  expect_true(flagged$collapse$applied)
  expect_true(all(c("S2_DrugA_R1", "S3_DrugA_R2") %in% flagged$spatial$Plate))
})
