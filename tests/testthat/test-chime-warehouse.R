# Synthetic warehouse: no lab data in the repository.
TZ <- "Europe/Berlin"

wh_layout <- function() {
  g <- expand.grid(Column = 1:24, Row = LETTERS[1:16], stringsAsFactors = FALSE)
  n <- nrow(g)
  g$Gene <- paste0("g", seq_len(n))
  g$Type <- "Mutant"
  g$Gene[1:4] <- "Blank"; g$Type[1:4] <- "Blank"
  g$Gene[5:6] <- "WT"; g$Type[5:6] <- "WT_Control"
  g$Gene[7] <- "Ref_1"
  g$Is_Inplate_Control <- FALSE
  g$Is_Inplate_Control[8] <- TRUE
  g[, c("Row", "Column", "Gene", "Type", "Is_Inplate_Control")]
}

wh_reads <- function(lay, times, phase, plate_id, first_index = 1L, od = function(i, k) 0.1 + 0.01 * k) {
  do.call(rbind, lapply(seq_along(times), function(k) data.frame(
    Plate = plate_id, DateTime = times[k], Row = lay$Row, Column = sprintf("%02d", lay$Column),
    OD = od(seq_len(nrow(lay)), k),
    Time_Hours = round((k - 1) * 0.5, 4), Slot = "S1L1",
    Read_ID = sprintf("%s_R%03d", plate_id, first_index + k - 1L), Phase = phase,
    stringsAsFactors = FALSE)))
}

wall <- c("2026-01-15 16:44:26", "2026-01-15 17:14:26", "2026-01-15 17:44:26")
stain_wall <- c("2026-01-16 15:00:00", "2026-01-16 15:30:00")

# A schema-1 object exactly as the first warehouse exporter wrote it: the
# wall-clock string was read as UTC, then relabelled in the plate's zone.
make_v1_plate <- function(batch_id, plate_id) {
  lay <- wh_layout()
  as_v1 <- function(x) as.POSIXct(as.POSIXct(x, tz = "UTC"), tz = TZ)
  g <- wh_reads(lay, as_v1(wall), "growth", plate_id)
  s <- wh_reads(lay, as_v1(stain_wall), "stain", plate_id, first_index = 4L, od = function(i, k) 0.5 * k)
  lay$Column <- sprintf("%02d", lay$Column)
  lay$Well_ID <- paste0(lay$Row, as.integer(lay$Column))
  methods::new("Plate", uuid = "00000000-0000-0000-0000-000000000001", slot_id = "S1L1",
               label = plate_id, treatment = "DrugA", replicate = 1L, media = "MediumA",
               layout = lay, assays = list(growth = g, final = NULL, staining = s),
               staining_hr = 23, staining_confirmed = TRUE,
               t0 = min(g$DateTime), t_end = max(s$DateTime), timezone = TZ,
               metrics = list(), qc_flags = list(),
               provenance = list(batch_id = batch_id, plate_id = plate_id, built = "2026-12-16",
                                 qc_passed = TRUE, qc_reason = "ok", legacy_plate_id = "OLD_1"),
               is_merged = FALSE)
}

make_v2_plate <- function(batch_id, plate_id) {
  lay <- wh_layout()
  chime_storage_plate(
    batch_id = batch_id, plate_id = plate_id, label = plate_id, slot_id = "S1L1",
    treatment = "DrugA", replicate = 1L, media = "MediumA", layout = lay,
    growth = wh_reads(lay, wall, "growth", plate_id),
    staining = wh_reads(lay, stain_wall, "stain", plate_id, first_index = 4L, od = function(i, k) 0.5 * k),
    timezone = TZ, qc_passed = TRUE, qc_reason = "ok",
    well_flags = data.frame(Well_ID = c("A1", "A2"), QC_Flag = c("Blank grew", "")),
    provenance = list(legacy_plate_id = "OLD_1", built = "should be dropped"))
}

test_that("storage UUIDs are deterministic and distinct", {
  expect_identical(chime_storage_uuid("b", "p1"), chime_storage_uuid("b", "p1"))
  expect_false(identical(chime_storage_uuid("b", "p1"), chime_storage_uuid("b", "p2")))
  expect_error(chime_storage_uuid(""))
})

test_that("chime_storage_plate() writes a reproducible schema-2 plate", {
  p1 <- make_v2_plate("B", "B_P01"); p2 <- make_v2_plate("B", "B_P01")
  expect_identical(p1, p2)
  expect_identical(serialize(p1, NULL), serialize(p2, NULL))
  expect_identical(chime_storage_schema(p1), 2L)
  expect_length(chime_validate_storage(p1), 0)
  expect_null(p1@provenance$built)
  expect_true("Is_Inplate_Control" %in% names(p1@layout))
  expect_identical(attr(p1@assays$growth$DateTime, "tzone"), TZ)
  expect_identical(format(p1@t0, "%H:%M:%S"), "16:44:26")
  expect_identical(p1@qc_flags$wells$Well_ID, "A1")
})

test_that("chime_storage_plate() refuses UTC-parsed wall-clock times", {
  lay <- wh_layout()
  g <- wh_reads(lay, as.POSIXct(wall, tz = "UTC"), "growth", "P")
  expect_error(chime_storage_plate("B", "P", "P", "S1L1", layout = lay, growth = g, timezone = TZ),
               "time zone 'UTC'")
  expect_error(chime_storage_plate("B", "P", "P", "S1L1", layout = lay,
                                   growth = wh_reads(lay, wall, "growth", "P"), timezone = "Mars/Base"))
})

test_that("timezone is optional and defaults to instrument clock time", {
  lay <- wh_layout()
  p <- chime_storage_plate("B", "P", "P", "S1L1", layout = lay, growth = wh_reads(lay, wall, "growth", "P"))
  expect_identical(p@timezone, "UTC")
  expect_identical(format(p@t0, "%Y-%m-%d %H:%M:%S", tz = "UTC"), wall[1])
  expect_length(chime_validate_storage(p), 0)
})

test_that("chime_storage_batch() needs an explicit time and derives its UUID", {
  ps <- list(make_v2_plate("B", "B_P01"), make_v2_plate("B", "B_P02"))
  b <- chime_storage_batch("B", ps, created_at = as.POSIXct("2026-01-15 16:44:26", tz = TZ))
  expect_identical(b@uuid, chime_storage_uuid("B"))
  expect_identical(b@plate_uuids, c(ps[[1]]@uuid, ps[[2]]@uuid))
  expect_identical(chime_storage_schema(b), 2L)
  expect_length(chime_validate_storage(b), 0)
  expect_error(chime_storage_batch("B", ps), "created_at")
})

test_that("schema-1 plates are recognised and reported", {
  p <- make_v1_plate("B", "B_P01")
  expect_identical(chime_storage_schema(p), 1L)
  expect_match(chime_validate_storage(p), "schema 1", all = FALSE)
})
