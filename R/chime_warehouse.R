# Warehouse storage contract and reader
#
# A chemogenomics data warehouse stores each plate as a `Plate` object and
# each batch as a `Batch` object (`.rds`). The slot layout of those classes is
# a frozen storage format: released files must stay readable by every later
# version of this package.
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

#' Storage schema version of a warehouse object
#'
#' @param x A `Plate` or `Batch` object read from storage.
#' @return Integer: 2 for objects written by [chime_storage_plate()] or
#'   [chime_storage_batch()], 1 for older objects.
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

#' Build a storage `Plate` (schema 2)
#'
#' The constructor a data warehouse should use to write plates. It fixes the
#' contract in one place: identifiers, time zone handling, layout columns and
#' QC placement.
#'
#' @param batch_id,plate_id Warehouse identifiers. The UUID is derived from them.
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
#' @return A valid `Plate` object.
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
  n_rows <- length(unique(lay$Row)); n_cols <- max(as.integer(lay$Column))
  lay$Is_Edge <- lay$Row %in% c(LETTERS[1], LETTERS[n_rows]) | as.integer(lay$Column) %in% c(1L, n_cols)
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

#' Build a storage `Batch` (schema 2)
#'
#' @param batch_id Warehouse batch identifier. The UUID is derived from it.
#' @param plates List of `Plate` objects from [chime_storage_plate()], in batch order.
#' @param created_at POSIXct: when the batch was run (e.g. its first read).
#'   Required, so that a rebuild reproduces the file exactly.
#' @return A valid `Batch` object.
#' @export
chime_storage_batch <- function(batch_id, plates, created_at) {
  if (!length(plates) || !all(vapply(plates, methods::is, logical(1), "Plate"))) {
    stop("plates must be a non-empty list of Plate objects", call. = FALSE)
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

#' Check a storage object against the warehouse contract
#'
#' @param x A `Plate` or `Batch` object.
#' @return Character vector of problems (empty if none).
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

# One Plate -> rows in the shape of chime_ingest_plates() output.
.chime_plate_tables <- function(p, batch_id, plate_id, platform, reference_pattern) {
  lay <- p@layout
  lay$Well <- paste0(lay$Row, sprintf("%02d", as.integer(lay$Column)))
  if (!is.null(reference_pattern)) {
    lay$Type[lay$Type == "Mutant" & grepl(reference_pattern, lay$Gene, ignore.case = TRUE)] <- "Reference"
  }
  lay <- lay[, c("Well", "Gene", "Type", "Is_Inplate_Control"), drop = FALSE]

  tidy_reads <- function(d) {
    if (is.null(d) || !nrow(d)) return(NULL)
    dt <- d$DateTime
    # CHIME's raw-file reader keeps instrument wall-clock time labelled UTC
    wall <- as.POSIXct(format(dt, "%Y-%m-%d %H:%M:%S", tz = attr(dt, "tzone")), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
    data.frame(
      Slot = if ("Slot" %in% names(d)) d$Slot else p@slot_id,
      Cycle = as.integer(sub(".*_R0*([0-9]+)$", "\\1", d$Read_ID)),
      DateTime = wall,
      Well = paste0(d$Row, sprintf("%02d", as.integer(d$Column))),
      Row = d$Row,
      Col = as.integer(d$Column),
      OD = as.numeric(d$OD),
      Time_Hours = as.numeric(d$Time_Hours),
      stringsAsFactors = FALSE
    )
  }
  g <- tidy_reads(p@assays$growth)
  # Time axis from the read times (second resolution, as in the raw files);
  # the stored Time_Hours is rounded, so it is used only when times are missing.
  has_dt <- any(!is.na(g$DateTime))
  has_time <- has_dt || any(is.finite(g$Time_Hours))
  t_hr <- if (has_dt) {
    as.numeric(difftime(g$DateTime, min(g$DateTime, na.rm = TRUE), units = "hours"))
  } else if (has_time) {
    g$Time_Hours - min(g$Time_Hours, na.rm = TRUE)
  } else {
    rep(NA_real_, nrow(g))
  }
  start <- if (all(is.na(g$DateTime))) NA_character_ else format(min(g$DateTime, na.rm = TRUE), "%Y-%m-%d", tz = "UTC")
  qc_pass <- p@qc_flags$plate$passed
  qc_reason <- p@qc_flags$plate$reason
  drug <- p@treatment
  kin <- data.frame(
    g[, c("Slot", "Cycle", "DateTime", "Well", "Row", "Col", "OD")],
    Batch_ID = batch_id, Start_Date = start, Platform = platform,
    Media = p@media, Drug = drug, Bio_Rep = as.integer(p@replicate), Tech_Rep = NA_integer_,
    Plate_ID = plate_id, Status_Flags = NA_character_,
    Time_Hr = t_hr,
    stringsAsFactors = FALSE
  )
  kin <- dplyr::left_join(kin, lay, by = "Well")

  s <- tidy_reads(p@assays$staining)
  stain <- if (!is.null(s)) {
    last <- max(s$Cycle, na.rm = TRUE)
    s <- s[s$Cycle == last, , drop = FALSE]
    data.frame(Plate_ID = plate_id, Well = s$Well, Biofilm_Stain_OD_Raw = s$OD,
               Stain_Cycle_Used = last, stringsAsFactors = FALSE)
  } else NULL

  if (!has_time) kin <- kin[0, , drop = FALSE]
  wf <- p@qc_flags$wells
  wf <- if (!is.null(wf) && nrow(wf)) data.frame(Plate_ID = plate_id, Well_ID = wf$Well_ID, QC_Flag = wf$QC_Flag, stringsAsFactors = FALSE) else NULL

  plate_row <- data.frame(
    Batch_ID = batch_id, Plate_ID = plate_id, Label = p@label, Platform = platform,
    Media = p@media, Drug = drug, Bio_Rep = as.integer(p@replicate),
    Slot_Path = p@slot_id, N_Wells = nrow(p@layout),
    N_Growth_Reads = length(unique(kin$Cycle)), Has_Stain = !is.null(stain),
    Has_Time_Axis = has_time,
    Timezone = p@timezone, QC_Passed = as.logical(qc_pass %||% NA),
    QC_Reason = as.character(qc_reason %||% NA_character_),
    Legacy_Plate_ID = as.character(p@provenance$legacy_plate_id %||% NA_character_),
    Layout_File = as.character(p@provenance$layout_file %||% NA_character_),
    Layout_Basis = as.character(p@provenance$layout_basis %||% NA_character_),
    UUID = p@uuid, stringsAsFactors = FALSE
  )
  list(kinetic = kin, stain = stain, plate = plate_row, wells = wf)
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

.chime_check_md5 <- function(dir, files) {
  ck <- file.path(dir, "CHECKSUMS.md5")
  if (!file.exists(ck)) return(NA)
  l <- readLines(ck, warn = FALSE)
  sums <- stats::setNames(sub("^([0-9a-f]{32}) [ *](.*)$", "\\1", l), sub("^([0-9a-f]{32}) [ *](.*)$", "\\2", l))
  rel <- file.path("cgexplorer", basename(files))
  want <- sums[rel]
  if (anyNA(want)) return(FALSE)
  all(unname(tools::md5sum(files)) == unname(want))
}

#' Read plates from a chemogenomics data warehouse
#'
#' Loads the stored `Plate` objects (`raw/<operator>/<batch>/cgexplorer/*.rds`)
#' and returns them in the same shape as [chime_ingest_plates()], so that
#' [chime_blank_correct()] and the rest of the CHIME pipeline run on them
#' unchanged. The warehouse has already applied gene-name corrections, slot
#' moves and stain labelling, so none of that is redone here.
#'
#' @param root Warehouse root (the folder holding `meta/` and `raw/`).
#' @param batches Optional batch IDs (exact) to read. Default: all exported batches.
#' @param ops Optional operator codes (the `operator` column of `meta/batch_index.csv`) to read.
#' @param verify If `TRUE`, check each file against the batch's
#'   `CHECKSUMS.md5` (frozen batches only) and stop on a mismatch.
#' @param reference_pattern Optional regular expression on `Gene` for
#'   reference strains stored as `Mutant` (for example `"^Ref_"`). Matching
#'   wells get `Type = "Reference"`, so they never set a wild-type baseline or
#'   count as mutants. `NULL` (default) leaves `Type` as stored.
#' @details
#' Only storage schema 2 is read (objects written by [chime_storage_plate()]);
#' older objects stop with a message to re-export them.
#'
#' `Time_Hr` is computed from the read times, which have second resolution as
#' in the raw instrument files, so results match reading those files directly.
#'
#' In-plate untreated controls (`Is_Inplate_Control`) are carried through as
#' stored; they are only used if the downstream steps are asked to use them.
#' @return A list with
#'   * `kinetic_df`: one row per well and growth read (see [chime_ingest_plates()])
#'   * `stain_df`: the final stain read of each plate
#'   * `plates`: one row per plate (identifiers, conditions, QC verdict). Plates without read times (`Has_Time_Axis = FALSE`, e.g. an
#'     undated endpoint export) are listed here but left out of `kinetic_df`.
#'   * `well_flags`: per-well QC flags
#' @examples
#' \dontrun{
#' wh <- chime_read_warehouse("path/to/warehouse", ops = "OP1")
#' bc <- chime_blank_correct(wh$kinetic_df, wh$stain_df)
#' }
#' @seealso [chime_conventions], [chime_storage_plate()], [chime_validate_storage()]
#' @export
chime_read_warehouse <- function(root, batches = NULL, ops = NULL, verify = FALSE,
                                 reference_pattern = NULL) {
  root <- normalizePath(path.expand(root), mustWork = TRUE)
  idx_f <- file.path(root, "meta", "batch_index.csv")
  obj_f <- file.path(root, "meta", "cgexplorer_objects.csv")
  if (!file.exists(idx_f) || !file.exists(obj_f)) {
    stop("Not a warehouse root (needs meta/batch_index.csv and meta/cgexplorer_objects.csv): ", root, call. = FALSE)
  }
  bi <- utils::read.csv(idx_f, stringsAsFactors = FALSE)
  ob <- utils::read.csv(obj_f, stringsAsFactors = FALSE)
  ob <- ob[ob$batch_id %in% bi$batch_id, , drop = FALSE]
  if (!is.null(batches)) {
    unknown <- setdiff(batches, unique(ob$batch_id))
    if (length(unknown)) stop("Batch(es) not exported in this warehouse: ", paste(unknown, collapse = ", "), call. = FALSE)
    ob <- ob[ob$batch_id %in% batches, , drop = FALSE]
  }
  if (!is.null(ops)) ob <- ob[ob$batch_id %in% bi$batch_id[bi$operator %in% ops], , drop = FALSE]
  if (!nrow(ob)) stop("No plates match the selection", call. = FALSE)

  out <- list()
  for (b in unique(ob$batch_id)) {
    row_b <- bi[bi$batch_id == b, , drop = FALSE][1, ]
    dir <- file.path(root, row_b$dir)
    files <- file.path(dir, "cgexplorer", ob$file[ob$batch_id == b])
    if (isTRUE(verify) && isTRUE(as.logical(row_b$frozen))) {
      ok <- .chime_check_md5(dir, files)
      if (!isTRUE(ok)) stop("Checksum check failed for frozen batch ", b, call. = FALSE)
    }
    pids <- ob$plate_id[ob$batch_id == b]
    for (i in seq_along(files)) {
      p <- readRDS(files[i])
      if (!methods::is(p, "Plate")) stop("Not a Plate object: ", files[i], call. = FALSE)
      if (chime_storage_schema(p) != 2L) {
        stop("Storage schema 1 object: ", files[i], ". Re-export the warehouse with ",
             "chime_storage_plate() (its read times are shifted by the UTC offset).", call. = FALSE)
      }
      out[[length(out) + 1L]] <- .chime_plate_tables(p, b, pids[i], row_b$operator, reference_pattern)
    }
  }
  pick <- function(k) dplyr::bind_rows(lapply(out, `[[`, k))
  plates <- pick("plate")
  if (any(!plates$Has_Time_Axis)) {
    message("Left out of kinetic_df (no read times, so no growth curve): ",
            paste(plates$Plate_ID[!plates$Has_Time_Axis], collapse = ", "),
            ". They stay listed in `plates` with Has_Time_Axis = FALSE.")
  }
  stain <- pick("stain")
  if (!nrow(stain)) stain <- data.frame(Plate_ID = character(0), Well = character(0), Biofilm_Stain_OD_Raw = numeric(0), Stain_Cycle_Used = integer(0))
  wells <- pick("wells")
  if (!nrow(wells)) wells <- data.frame(Plate_ID = character(0), Well_ID = character(0), QC_Flag = character(0))
  list(kinetic_df = pick("kinetic"), stain_df = stain, plates = plates, well_flags = wells)
}
