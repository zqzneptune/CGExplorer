test_that("quick scoring finds the planted sensitive strains", {
  ds <- chime_example_dataset()
  res <- chime_score_quick(ds)
  expect_s3_class(res, "chime_quick_result")
  h <- chime_hits(res)
  expect_setequal(h$Gene, c("g01", "g02"))
  expect_true(all(h$Score < -1))
  expect_true(all(is.na(res$scores$Q_Value[res$scores$Type != "Mutant"])))
  expect_false(any(res$scores$Hit[res$scores$Type != "Mutant"]))
  expect_true(any(grepl("flagged", res$notes)))
  wt <- res$scores[res$scores$Type == "WT_Control", ]
  expect_lt(abs(wt$Score), 0.5)
  expect_output(print(res), "quick scoring")
})

test_that("quick scoring respects its settings", {
  ds <- chime_example_dataset()
  a <- chime_score_quick(ds, exclude_flagged = FALSE, adjust_batch = FALSE)
  expect_false(any(grepl("flagged", a$notes)))
  expect_false(any(a$scores$Batch_Adjusted))
  b <- chime_score_quick(ds, endpoint = "Biofilm_Stain_OD")
  expect_equal(unique(b$scores$Endpoint), "Biofilm_Stain_OD")
  expect_error(chime_score_quick(ds, endpoint = "nope"))
  # no residual df: one control and one treated plate
  c1 <- chime_score_quick(ds, c("P1", "P3"))
  expect_equal(nrow(c1$scores), 0)
  expect_true(any(grepl("no residual degrees of freedom", c1$notes)))
  # untreated label taken from the settings
  old <- chime_options(control_label = "DrugA")
  on.exit(do.call(chime_options, old))
  d <- chime_score_quick(ds)
  expect_equal(unique(d$scores$Drug), ds$plates$Drug[1])
})

test_that("runs can be compared and reproduced from code", {
  ds <- chime_example_dataset()
  a <- chime_score_quick(ds, chime_select(ds, name = "all"))
  b <- chime_score_quick(ds, endpoint = "Biofilm_Stain_OD")
  cmp <- chime_compare_results(a, b)
  expect_true(all(c("Score_A", "Score_B", "Agreement") %in% names(cmp)))
  expect_equal(sum(cmp$Agreement == "hit in both"), 2)

  f <- tempfile(fileext = ".rds")
  chime_write_dataset(ds, f)
  code <- chime_result_code(a, f)
  env <- new.env()
  utils::capture.output(eval(parse(text = code), envir = env))
  expect_equal(env$res$scores, a$scores)

  # a dataset with no file (passed to the app as an object): the code says
  # where to save it, and runs once it is saved there
  code0 <- chime_result_code(a, NULL)
  expect_match(code0, "chime_write_dataset(<dataset>, \"dataset.rds\")", fixed = TRUE)
  expect_match(code0, "chime_read_dataset(\"dataset.rds\")", fixed = TRUE)
  old <- setwd(tempdir()); on.exit(setwd(old), add = TRUE)
  chime_write_dataset(ds, "dataset.rds")
  env0 <- new.env()
  utils::capture.output(eval(parse(text = code0), envir = env0))
  expect_equal(env0$res$scores, a$scores)
})

test_that("exploration plots build", {
  ds <- chime_example_dataset()
  res <- chime_score_quick(ds)
  for (v in c("Growth_AUC", "Biofilm_Stain_OD", "Type")) expect_s3_class(plot_chime_plate_map(ds, "P3", v), "ggplot")
  expect_s3_class(plot_chime_growth_curves(ds, c("P1", "P3"), genes = "g01"), "ggplot")
  expect_s3_class(plot_chime_volcano(res), "ggplot")
  expect_s3_class(plot_chime_profile(res, "g01"), "ggplot")
  expect_error(plot_chime_profile(res, "nope"), "not in the result")
  expect_error(plot_chime_plate_map(ds, c("P1", "P2")), "exactly one")
})
