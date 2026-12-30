lay_file <- function(d) {
  f <- tempfile(fileext = ".csv")
  utils::write.csv(d, f, row.names = FALSE)
  f
}

test_that("a layout is read, checked and ordered", {
  f <- lay_file(data.frame(Well = c("B2", "A01", "A2"), Gene = c("g02", "Blank", "g01"),
                           Type = c("Mutant", "Blank", "Mutant")))
  lay <- chime_read_layout(f)
  expect_equal(lay$Well, c("A01", "A02", "B02"))
  expect_equal(lay$Row, c("A", "A", "B"))
  expect_equal(lay$Col, c(1L, 2L, 2L))
  expect_false(any(lay$Is_Inplate_Control))
  expect_equal(attr(lay, "format"), 6)
  expect_equal(attr(chime_read_layout(f, format = 96), "format"), 96)
})

test_that("a layout that cannot be used is refused", {
  expect_error(chime_read_layout(lay_file(data.frame(Well = "A01", Gene = "g"))), "Type")
  expect_error(chime_read_layout(lay_file(data.frame(Well = c("A01", "A1"), Gene = "g",
                                                     Type = "Mutant"))), "more than once")
  expect_error(chime_read_layout(lay_file(data.frame(Well = "A01", Gene = "g", Type = "Sample"))),
               "Not a well type")
  expect_warning(chime_read_layout(lay_file(data.frame(Well = "A01", Gene = "g", Type = "Mutant"))),
                 "no blank well")
  expect_error(chime_read_layout(lay_file(data.frame(Well = "Q99", Gene = "g", Type = "Blank")),
                                 format = 96), "outside a 96-well plate")
  expect_error(chime_read_layout(tempfile()), "No such file")
})

test_that("a manifest is filled in and checked", {
  m <- chime_manifest(Plate_ID = c("P1", "P2"), Batch_ID = "B1", Media = "MediumA",
                      Drug = c("Untreated", "DrugA"), Bio_Rep = 1,
                      Growth_File = "run1.txt", Growth_Slot = c("S1", "S2"))
  expect_equal(nrow(m), 2)
  expect_true(all(c("Stain_File", "Swap_Cycle", "Tech_Rep") %in% names(m)))
  expect_true(all(is.na(m$Stain_File)))
  expect_type(m$Bio_Rep, "integer")
  expect_equal(m, chime_manifest(as.data.frame(m)))

  expect_error(chime_manifest(Plate_ID = "P1"), "Batch_ID")
  expect_error(chime_manifest(Plate_ID = c("P1", "P1"), Batch_ID = "B", Media = "M", Drug = "D",
                              Bio_Rep = 1, Growth_File = "f", Growth_Slot = "s"),
               "same plate twice")
  expect_warning(chime_manifest(Plate_ID = "P1", Batch_ID = "B", Media = "M", Drug = "DrugA",
                                Bio_Rep = 1, Growth_File = "f", Growth_Slot = "s"),
                 "No untreated control plate")
})

test_that("a manifest and layout read back from files", {
  m <- chime_manifest(Plate_ID = c("P1", "P2"), Batch_ID = "B1", Media = "MediumA",
                      Drug = c("Untreated", "DrugA"), Bio_Rep = 1,
                      Growth_File = "run1.txt", Growth_Slot = c("S1", "S2"))
  f <- tempfile(fileext = ".csv")
  utils::write.csv(m, f, row.names = FALSE)
  expect_equal(chime_manifest(file = f)$Plate_ID, m$Plate_ID)
})

test_that("a result is written out as files anyone can open", {
  res <- chime_score_quick(chime_example_dataset())
  d <- file.path(tempdir(), "export-test")
  unlink(d, recursive = TRUE)
  paths <- chime_export(res, d)
  expect_true(all(file.exists(paths)))
  expect_true(any(grepl("_scores\\.csv$", paths)))
  expect_true(any(grepl("_hits\\.csv$", paths)))
  expect_true(any(grepl("_settings\\.txt$", paths)))
  back <- utils::read.csv(grep("_scores\\.csv$", paths, value = TRUE))
  expect_equal(nrow(back), nrow(res$scores))
  txt <- readLines(grep("_settings\\.txt$", paths, value = TRUE))
  expect_true(any(grepl("endpoint", txt)))
  expect_true(any(grepl("Growth_AUC", txt)))
  expect_s3_class(readRDS(grep("_result\\.rds$", paths, value = TRUE)), "chime_quick_result")
  expect_error(chime_export(list(), d), "Not a scoring result")
})

test_that("a CHIME result exports its weights and its spatial verdict", {
  ds <- chime_simulate(n_screens = 3, n_reads = 10, seed = 6,
                       artifacts = chime_artifacts(edge = 0.15, evaporation_plates = 1))
  paths <- chime_export(chime_score(ds), file.path(tempdir(), "export-chime"), formats = "csv")
  expect_true(any(grepl("_plate_weights\\.csv$", paths)))
  expect_true(any(grepl("_spatial\\.csv$", paths)))
  expect_false(any(grepl("\\.rds$", paths)))
})

test_that("the mock input files go from files to a scored screen", {
  dir <- system.file("extdata", package = "CGExplorer")
  layout <- chime_read_layout(file.path(dir, "layout.txt"))
  expect_equal(attr(layout, "format"), 384)
  manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
  expect_equal(nrow(manifest), 6)
  expect_true(all(file.exists(file.path(dir, manifest$Growth_File))))

  raw <- chime_ingest_plates(manifest, layout, raw_dir = dir)
  ds <- chime_dataset(raw$kinetic_df, raw$stain_df)
  expect_equal(ds$plates$N_Reads, rep(24L, 6))      # the stain read is not growth
  expect_equal(unique(raw$stain_df$Stain_Cycle_Used), 25L)
  expect_true(all(ds$plates$Has_Stain))
  expect_gt(nrow(chime_hits(chime_score(ds))), 0)
})

test_that("layouts read the same from txt, tsv and csv", {
  d <- data.frame(Well = c("A01", "A02"), Gene = c("Blank", "g01"), Type = c("Blank", "Mutant"))
  want <- chime_read_layout(lay_file(d))
  for (ext in c(".txt", ".tsv")) {
    f <- tempfile(fileext = ext)
    utils::write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE)
    expect_equal(chime_read_layout(f), want)
  }
})

grid_file <- function(m, ext = ".tsv", sep = "\t") {
  f <- tempfile(fileext = ext)
  utils::write.table(m, f, sep = sep, quote = FALSE, row.names = FALSE, col.names = FALSE, na = "")
  f
}
plate_96 <- function() {
  g <- matrix(sprintf("g%02d", 1:96), 8, byrow = TRUE)
  g[1, 1:5] <- c("Blank", "WT", "Empty", NA, "g05 (87)")
  g[2, 1:4] <- c("blank_2", "WT_2", "Control", "Marker")
  g
}
with_headings <- function(g, corner = "") {
  rbind(c(corner, seq_len(ncol(g))), cbind(LETTERS[seq_len(nrow(g))], g))
}

test_that("an Excel layout drawn as the plate reads like the list", {
  dir <- system.file("extdata", package = "CGExplorer")
  expect_identical(chime_read_layout(file.path(dir, "layout.xlsx")),
                   chime_read_layout(file.path(dir, "layout.txt")))
})

test_that("a plate-shaped layout takes its well types from the names", {
  lay <- chime_read_layout(grid_file(with_headings(plate_96())))
  type <- function(w) lay$Type[match(w, lay$Well)]
  expect_equal(nrow(lay), 96)
  expect_equal(attr(lay, "format"), 96)
  expect_equal(type(c("A01", "B01")), rep("Blank", 2))
  expect_equal(type(c("A02", "B02", "B03")), rep("WT_Control", 3))
  expect_equal(type(c("A03", "A04")), rep("Empty", 2))
  expect_equal(type(c("B04", "H12")), rep("Mutant", 2))
  expect_equal(lay$Gene[lay$Well == "A05"], "g05")     # "(87)" dropped
  expect_equal(lay$Gene[lay$Well == "H12"], "g96")     # last row, last column
  expect_equal(lay$Gene[lay$Well == "C01"], "g25")
  expect_false(any(lay$Is_Inplate_Control))
})

test_that("a plate is found whatever surrounds it", {
  want <- chime_read_layout(grid_file(with_headings(plate_96())))
  h <- with_headings(plate_96(), corner = "Plate 1")
  expect_equal(chime_read_layout(grid_file(h)), want)
  expect_equal(chime_read_layout(grid_file(h, ".csv", ",")), want)
  expect_equal(chime_read_layout(grid_file(plate_96())), want)             # no headings
  expect_equal(chime_read_layout(grid_file(cbind(NA, h))), want)           # empty column
  titled <- rbind(c("My plate", rep(NA, 12)), NA, h)
  expect_equal(chime_read_layout(grid_file(titled)), want)                 # title above
  expect_equal(chime_read_layout(grid_file(cbind(h, NA, h))), want)        # second plate beside
  expect_equal(chime_read_layout(grid_file(rbind(h, h))), want)            # second plate below
})

test_that("names that do not say their type can be given one", {
  f <- grid_file(with_headings(plate_96()))
  lay <- chime_read_layout(f, types = c(Marker = "Reference"))
  expect_equal(lay$Well[lay$Type == "Reference"], "B04")
  expect_error(chime_read_layout(f, types = c(Nobody = "Reference")), "not in the layout")
  expect_error(chime_read_layout(f, types = "Reference"), "must be named")
  expect_error(chime_read_layout(f, types = c(Marker = "Sample")), "Not a well type")
  marked <- chime_read_layout(f, inplate_controls = "_2$")
  expect_equal(marked$Well[marked$Is_Inplate_Control], c("B01", "B02"))
})

test_that("a file that is neither a list nor a plate is refused", {
  expect_error(chime_read_layout(grid_file(plate_96()[1:5, ])), "No layout found")
})
