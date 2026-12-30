test_that("chime_dataset builds from wide or split tables and round-trips", {
  ds <- chime_example_dataset()
  expect_s3_class(ds, "chime_dataset")
  expect_equal(nrow(ds$plates), 4)
  expect_true(all(ds$plates$Has_Growth & ds$plates$Has_Stain))
  expect_equal(ds$plates$N_Flagged, c(0L, 0L, 1L, 0L))

  wide <- chime_kinetic_df(ds)
  ds2 <- chime_dataset(wide, ds$stain, well_flags = ds$well_flags, name = "wide")
  expect_identical(ds2$reads, ds$reads)
  expect_equal(ds2$wells, ds$wells)

  f <- tempfile(fileext = ".rds")
  chime_write_dataset(ds, f)
  expect_identical(chime_read_dataset(f)$reads, ds$reads)
  expect_error(chime_read_dataset(tempfile()), "not found")
  expect_output(print(ds), "4 plates in 2 batches")
})

test_that("chime_dataset validates its input", {
  ds <- chime_example_dataset()
  k <- chime_kinetic_df(ds)
  expect_error(chime_dataset(k[setdiff(names(k), "OD")]), "missing column")
  expect_error(chime_dataset(k, plates = ds$plates[1:2, c("Plate_ID", "Media", "Drug", "Bio_Rep")]), "no row in `plates`")
  # unpadded wells are padded
  k$Well <- sub("^([A-Z])0", "\\1", k$Well)
  expect_true(all(grepl("^[A-Z][0-9]{2}$", chime_dataset(k)$wells$Well)))
  # plates without reads are kept but not analysable
  p <- rbind(ds$plates[c("Plate_ID", "Media", "Drug", "Bio_Rep")],
             data.frame(Plate_ID = "P9", Media = "MediumA", Drug = "DrugA", Bio_Rep = 3L))
  d3 <- chime_dataset(chime_kinetic_df(ds), plates = p)
  expect_false(d3$plates$Has_Growth[d3$plates$Plate_ID == "P9"])
  expect_false("P9" %in% chime_select(d3)$plates)
  expect_true("P9" %in% chime_select(d3, growth_only = FALSE)$plates)
})

test_that("selections filter and checks report the design", {
  ds <- chime_example_dataset()
  expect_equal(chime_select(ds, drugs = "DrugA")$plates, c("P3", "P4"))
  expect_equal(chime_select(ds, batches = "B1")$plates, c("P1", "P3"))
  ok <- chime_check_selection(ds, chime_select(ds))
  expect_true(ok$ok)
  expect_equal(nrow(ok$design), 2)
  bad <- chime_check_selection(ds, chime_select(ds, drugs = "DrugA"))
  expect_false(bad$ok)
  expect_true("no_controls" %in% bad$checks$Check)
  one <- chime_check_selection(ds, c("P1", "P2", "P3"))
  expect_true("one_replicate" %in% one$checks$Check)
  expect_error(chime_check_selection(ds, "nope"), "Unknown plate")
})
