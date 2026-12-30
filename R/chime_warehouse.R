#' @include storage_classes.R
NULL

# Storage contract
#
# A data store keeps each plate and each batch as one `.rds` file, holding the
# record classes in storage_classes.R. Their slots are a frozen format:
# released files must stay readable by every later version of this package.
#
# Schema 1: objects written before the contract had a version (read times
#   shifted by the UTC offset, random UUIDs). No longer read: re-export them.
# Schema 2: written with chime_storage_plate() / chime_storage_batch().
#   * deterministic UUIDs (a rebuild reproduces the file byte for byte)
#   * read times stored in the plate's own time zone
#   * `Is_Inplate_Control` in the layout
#   * per-well and per-plate QC carried in `@qc_flags`
#   * no build timestamp in the object

.chime_storage_ns <- "6f1c2a52-6a1e-5d6b-9b2e-3c8a4f0d7e21"
.chime_storage_tag <- "chime-storage-2"

#' Deterministic UUID for a stored plate or batch
#'
#' @param ... Identifiers, pasted together with `"/"` (e.g. batch ID and plate ID).
#' @return A UUID string (version 5, name-based), identical for identical input.
#' @examples
#' chime_storage_uuid("2026-01-15_ScreenA", "2026-01-15_ScreenA_P01")
#' @export
chime_storage_uuid <- function(...) {
  nm <- paste(..., sep = "/")
  if (length(nm) != 1L || is.na(nm) || !nzchar(nm)) stop("chime_storage_uuid() needs non-empty identifiers")
  uuid::UUIDfromName(.chime_storage_ns, nm)
}

#' Storage schema version of a stored object
#'
#' @param x A stored plate or batch.
#' @return Integer: 2 for objects written by [chime_storage_plate()] or
#'   [chime_storage_batch()], 1 for older objects.
#' @examples
#' wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
#'                     Type = c("Blank", "WT_Control", "Mutant"))
#' reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
#'                     Row = "A", Column = rep(1:3, 2),
#'                     OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
#'                     Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
#' plate <- chime_storage_plate("ScreenA", "ScreenA_P01", label = "Plate 1",
#'                              slot_id = "S1L1", treatment = "DrugA",
#'                              media = "MediumA", layout = wells, growth = reads)
#' chime_storage_schema(plate)
#' @export
chime_storage_schema <- function(x) {
  tag <- if (methods::is(x, "Plate")) x@provenance$schema else if (methods::is(x, "Batch")) x@scoring_params$schema else NULL
  if (identical(tag, .chime_storage_tag)) 2L else 1L
}

# Times: accept wall-clock strings, or POSIXct already in `tz`.
.chime_as_local_time <- function(x, tz, what) {
  if (is.null(x)) return(x)
  if (inherits(x, "POSIXct")) {
    xtz <- attr(x, "tzone")
    if (is.null(xtz) || !identical(xtz, tz)) {
      stop(what, ": DateTime is POSIXct in time zone '", if (is.null(xtz)) "" else xtz,
           "', not '", tz, "'. Pass instrument wall-clock times as character ",
           "(\"%Y-%m-%d %H:%M:%S\") or as POSIXct created with tz = '", tz, "'. ",
           "Converting a wall-clock time that was read as UTC shifts it by the UTC offset.",
           call. = FALSE)
    }
    return(x)
  }
  out <- as.POSIXct(as.character(x), format = "%Y-%m-%d %H:%M:%S", tz = tz)
  bad <- !is.na(x) & is.na(out)
  if (any(bad)) stop(what, ": cannot parse DateTime '", x[which(bad)[1]], "'", call. = FALSE)
  out
}

.chime_check_assay <- function(a, what, tz) {
  if (is.null(a)) return(NULL)
  a <- as.data.frame(a, stringsAsFactors = FALSE)
  need <- c("DateTime", "Row", "Column", "OD", "Time_Hours", "Read_ID")
  miss <- setdiff(need, names(a))
  if (length(miss)) stop(what, " is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  if (!nrow(a)) return(NULL)
  a$DateTime <- .chime_as_local_time(a$DateTime, tz, what)
  a$Column <- sprintf("%02d", as.integer(a$Column))
  a$Well_ID <- paste0(a$Row, as.integer(a$Column))
  a$OD <- as.numeric(a$OD)
  a$Time_Hours <- as.numeric(a$Time_Hours)
  a
}

#' Build a plate record for storage (schema 2)
#'
#' The constructor to use when plates are archived one file at a time, for
#' example with [saveRDS()]. It fixes the format in one place: identifiers,
#' time zone handling, layout columns and QC placement. For analysis use a
#' [chime_dataset()] instead.
#'
#' @param batch_id,plate_id Identifiers of the batch and the plate. The UUID is derived from them.
#' @param label Plate name shown to users.
#' @param slot_id Instrument slot, or the full slot path for a plate that moved
#'   (e.g. `"S3L1>S1L1"`).
#' @param treatment,media Condition labels (`NA` if unknown).
#' @param replicate Integer replicate number.
#' @param layout data.frame with `Row`, `Column`, `Gene`, `Type` and optionally
#'   `Is_Inplate_Control`, `Gene_Raw`.
#'   `Type` is one of `Blank`, `WT_Control`, `Mutant`, `Reference`, `Empty`
#'   (see [chime_conventions]).
#' @param growth,final,staining Read tables with `DateTime`, `Row`, `Column`,
#'   `OD`, `Time_Hours`, `Read_ID` and optionally `Slot`, `Phase`. `growth` is
#'   required; `final` and `staining` may be `NULL`. `DateTime` is the
#'   instrument wall-clock time, as character or as POSIXct in `timezone`.
#' @param timezone Olson name of the instrument's time zone (e.g.
#'   `"Europe/Berlin"`). Defaults to `chime_options()$timezone`, which is
#'   `"UTC"` ("instrument clock time, zone not recorded", the same
#'   convention as [chime_read_tecan()]) unless changed. See [chime_conventions]. CHIME results use only time since the first read,
#'   so the zone never changes them; it only makes stored absolute times exact.
#' @param qc_passed,qc_reason Plate QC verdict.
#' @param well_flags Optional data.frame with `Well_ID` and `QC_Flag`
#'   (non-empty flags only).
#' @param provenance Named list of extra provenance (source paths, layout
#'   basis, slot moves, ...). Do not include build times.
#' @return A plate record, for [saveRDS()] and [chime_storage_batch()].
#' @examples
#' wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
#'                     Type = c("Blank", "WT_Control", "Mutant"))
#' reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
#'                     Row = "A", Column = rep(1:3, 2),
#'                     OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
#'                     Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
#' plate <- chime_storage_plate("ScreenA", "ScreenA_P01", label = "Plate 1",
#'                              slot_id = "S1L1", treatment = "DrugA",
#'                              media = "MediumA", layout = wells, growth = reads)
#' plate
#' chime_validate_storage(plate)
#' @export
chime_storage_plate <- function(batch_id, plate_id, label, slot_id, treatment = NA_character_,
                                replicate = 1L, media = NA_character_, layout, growth,
                                final = NULL, staining = NULL, timezone = chime_options()$timezone,
                                qc_passed = NA, qc_reason = NA_character_,
                                well_flags = NULL, provenance = list()) {
  if (length(timezone) != 1L || is.na(timezone) || !timezone %in% OlsonNames()) {
    stop("timezone must be a valid Olson time zone name", call. = FALSE)
  }
  lay <- as.data.frame(layout, stringsAsFactors = FALSE)
  miss <- setdiff(c("Row", "Column", "Gene", "Type"), names(lay))
  if (length(miss)) stop("layout is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  bad_type <- setdiff(unique(lay$Type), c("Blank", "WT_Control", "Mutant", "Reference", "Empty"))
  if (length(bad_type)) stop("layout Type has unknown value(s): ", paste(bad_type, collapse = ", "), call. = FALSE)
  if (!"Is_Inplate_Control" %in% names(lay)) lay$Is_Inplate_Control <- FALSE
  lay$Is_Inplate_Control <- as.logical(lay$Is_Inplate_Control) %in% TRUE
  lay$Column <- sprintf("%02d", as.integer(lay$Column))
  lay$Well_ID <- paste0(lay$Row, as.integer(lay$Column))
  lay$Is_Edge <- .chime_is_edge(lay$Row, lay$Column)
  if (anyDuplicated(lay$Well_ID)) stop("layout has duplicated wells", call. = FALSE)
  lay <- lay[order(lay$Row, lay$Column), , drop = FALSE]
  rownames(lay) <- NULL

  growth <- .chime_check_assay(growth, "growth", timezone)
  if (is.null(growth)) stop("growth must have at least one read", call. = FALSE)
  final <- .chime_check_assay(final, "final", timezone)
  staining <- .chime_check_assay(staining, "staining", timezone)
  unknown_wells <- setdiff(unique(c(growth$Well_ID, final$Well_ID, staining$Well_ID)), lay$Well_ID)
  if (length(unknown_wells)) stop("reads contain wells not in the layout: ", paste(utils::head(unknown_wells), collapse = ", "), call. = FALSE)

  all_t <- c(growth$DateTime, final$DateTime, staining$DateTime)
  na_time <- as.POSIXct(NA, tz = timezone)
  t0 <- if (any(!is.na(growth$DateTime))) min(growth$DateTime, na.rm = TRUE) else na_time
  t_end <- if (any(!is.na(all_t))) max(all_t, na.rm = TRUE) else na_time

  if (!is.null(well_flags)) {
    well_flags <- as.data.frame(well_flags, stringsAsFactors = FALSE)
    if (!all(c("Well_ID", "QC_Flag") %in% names(well_flags))) stop("well_flags needs Well_ID and QC_Flag", call. = FALSE)
    well_flags <- well_flags[!is.na(well_flags$QC_Flag) & nzchar(well_flags$QC_Flag), c("Well_ID", "QC_Flag"), drop = FALSE]
    rownames(well_flags) <- NULL
  }
  provenance$built <- NULL
  prov <- c(list(schema = .chime_storage_tag, batch_id = batch_id, plate_id = plate_id), provenance)

  p <- methods::new("Plate",
    uuid = chime_storage_uuid(batch_id, plate_id),
    slot_id = as.character(slot_id), label = as.character(label),
    treatment = as.character(treatment), replicate = as.integer(replicate),
    media = as.character(media), layout = lay,
    assays = list(growth = growth, final = final, staining = staining),
    staining_hr = if (!is.null(staining)) min(staining$Time_Hours, na.rm = TRUE) else NA_real_,
    staining_confirmed = !is.null(staining),
    t0 = t0, t_end = t_end, timezone = timezone,
    metrics = list(),
    qc_flags = list(plate = list(passed = as.logical(qc_passed), reason = as.character(qc_reason)),
                    wells = well_flags),
    provenance = prov,
    is_merged = FALSE)
  methods::validObject(p)
  p
}

#' Build a batch record for storage (schema 2)
#'
#' @param batch_id Batch identifier. The UUID is derived from it.
#' @param plates List of plate records from [chime_storage_plate()], in batch order.
#' @param created_at POSIXct: when the batch was run (e.g. its first read).
#'   Required, so that a rebuild reproduces the file.
#' @return A batch record that lists its plates by identifier.
#' @examples
#' wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
#'                     Type = c("Blank", "WT_Control", "Mutant"))
#' reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
#'                     Row = "A", Column = rep(1:3, 2),
#'                     OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
#'                     Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
#' plates <- lapply(c("ScreenA_P01", "ScreenA_P02"), function(id) {
#'   chime_storage_plate("ScreenA", id, label = id, slot_id = "S1L1",
#'                       layout = wells, growth = reads)
#' })
#' batch <- chime_storage_batch("ScreenA", plates,
#'                              created_at = as.POSIXct("2026-01-05 09:00:00", tz = "UTC"))
#' batch
#' @export
chime_storage_batch <- function(batch_id, plates, created_at) {
  if (!length(plates) || !all(vapply(plates, methods::is, logical(1), "Plate"))) {
    stop("plates must be a non-empty list from chime_storage_plate()", call. = FALSE)
  }
  if (missing(created_at) || !inherits(created_at, "POSIXct") || length(created_at) != 1L) {
    stop("created_at must be one POSIXct value", call. = FALSE)
  }
  b <- methods::new("Batch",
    uuid = chime_storage_uuid(batch_id),
    name = batch_id,
    plate_uuids = vapply(plates, function(p) p@uuid, character(1)),
    scores = list(),
    scoring_params = list(schema = .chime_storage_tag,
                          plate_ids = vapply(plates, function(p) p@provenance$plate_id, character(1))),
    created_at = created_at)
  methods::validObject(b)
  b
}

#' Check a stored object against the storage format
#'
#' @param x A plate or batch record.
#' @return Character vector of problems (empty if none).
#' @examples
#' wells <- data.frame(Row = "A", Column = 1:3, Gene = c("Blank", "WT", "g001"),
#'                     Type = c("Blank", "WT_Control", "Mutant"))
#' reads <- data.frame(DateTime = rep(c("2026-01-05 09:00:00", "2026-01-05 10:00:00"), each = 3),
#'                     Row = "A", Column = rep(1:3, 2),
#'                     OD = c(0.10, 0.10, 0.10, 0.10, 0.50, 0.30),
#'                     Time_Hours = rep(0:1, each = 3), Read_ID = rep(1:2, each = 3))
#' plate <- chime_storage_plate("ScreenA", "ScreenA_P01", label = "Plate 1",
#'                              slot_id = "S1L1", treatment = "DrugA",
#'                              media = "MediumA", layout = wells, growth = reads)
#' chime_validate_storage(plate)   # no problems
#'
#' # anything else is reported
#' chime_validate_storage(wells)
#' @export
chime_validate_storage <- function(x) {
  probs <- character()
  ok <- tryCatch(isTRUE(methods::validObject(x, test = TRUE)), error = function(e) FALSE)
  if (!ok) probs <- c(probs, "validObject() fails")
  if (methods::is(x, "Plate")) {
    v <- chime_storage_schema(x)
    if (v == 1L) probs <- c(probs, "storage schema 1: re-export with chime_storage_plate()")
    lay_need <- c("Row", "Column", "Gene", "Type", "Well_ID", "Is_Inplate_Control")
    miss <- setdiff(lay_need, names(x@layout))
    if (length(miss)) probs <- c(probs, paste("layout lacks", paste(miss, collapse = ", ")))
    for (a in c("growth", "final", "staining")) {
      d <- x@assays[[a]]
      if (is.null(d)) next
      m <- setdiff(c("DateTime", "Row", "Column", "OD", "Time_Hours", "Read_ID"), names(d))
      if (length(m)) probs <- c(probs, sprintf("assay %s lacks %s", a, paste(m, collapse = ", ")))
    }
    if (v == 2L) {
      if (!identical(x@uuid, chime_storage_uuid(x@provenance$batch_id, x@provenance$plate_id))) {
        probs <- c(probs, "uuid is not derived from batch_id/plate_id")
      }
      if (!is.null(x@provenance$built)) probs <- c(probs, "provenance carries a build time")
      tz_ok <- vapply(Filter(Negate(is.null), x@assays), function(d) identical(attr(d$DateTime, "tzone"), x@timezone), logical(1))
      if (!all(tz_ok)) probs <- c(probs, "assay DateTime is not in @timezone")
    }
  } else if (methods::is(x, "Batch")) {
    if (chime_storage_schema(x) == 1L) probs <- c(probs, "storage schema 1: re-export with chime_storage_batch()")
    if (chime_storage_schema(x) == 2L && !identical(x@uuid, chime_storage_uuid(x@name))) {
      probs <- c(probs, "uuid is not derived from the batch name")
    }
  } else {
    probs <- "not a Plate or Batch object"
  }
  probs
}
