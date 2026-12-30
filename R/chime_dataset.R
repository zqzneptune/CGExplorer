# Generic dataset contract (D-20): one object, saved as one .rds file, that the
# console API and the app both open. It is independent of where the data came
# from (a Tecan ingest, a SummarizedExperiment, another lab's pipeline).
#
# Storage is compact: growth reads hold only the per-read columns; well and
# plate annotations live in their own tables and are joined back on demand by
# chime_kinetic_df().

.chime_dataset_format <- "chime-dataset-1"

.chime_plate_defaults <- list(
  Batch_ID = NA_character_, Label = NA_character_, Platform = NA_character_,
  Start_Date = NA_character_, Tech_Rep = NA_integer_, Status_Flags = NA_character_,
  QC_Passed = TRUE, QC_Reason = NA_character_
)

.chime_need <- function(d, cols, what) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) {
    stop(what, " is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  }
}

.chime_pad_well <- function(w) {
  w <- as.character(w)
  ok <- grepl("^[A-Za-z]+[0-9]+$", w)
  w[ok] <- sprintf("%s%02d", toupper(sub("[0-9]+$", "", w[ok])), as.integer(sub("^[A-Za-z]+", "", w[ok])))
  w
}

#' Build a CHIME dataset
#'
#' A CHIME dataset holds the plates of one or more screens in one object: the
#' growth reads, the optional final stain reads, plate metadata and per-well
#' QC flags. Every exploration function ([chime_select()],
#' [chime_check_selection()], [chime_score_quick()], the plots) and the app
#' take a dataset, so data prepared once can be used anywhere. Save it with
#' [chime_write_dataset()] and open it with [chime_read_dataset()] or in the
#' app.
#'
#' @param kinetic_df Growth reads, one row per plate, well and read, with
#'   columns `Plate_ID`, `Well`, `Cycle`, `Time_Hr` (hours since the plate's
#'   first read) and `OD`. Well annotations (`Gene`, `Type`, optional
#'   `Is_Inplate_Control`) and plate metadata (`Batch_ID`, `Media`, `Drug`,
#'   `Bio_Rep`, ...) may be included here or given in `wells` and `plates`.
#'   The output of [chime_ingest_plates()] can be passed as is.
#' @param stain_df Optional final stain reads: `Plate_ID`, `Well`,
#'   `Biofilm_Stain_OD_Raw` (and optionally `Stain_Cycle_Used`).
#' @param plates Optional plate table, one row per plate: `Plate_ID`, `Media`,
#'   `Drug`, `Bio_Rep` and optionally `Batch_ID`, `Label`, `Platform`,
#'   `Start_Date`, `Tech_Rep`, `Status_Flags`, `QC_Passed`, `QC_Reason`. Plates
#'   listed here without growth reads are kept (they show in the catalogue but
#'   cannot be analysed). If `NULL`, it is taken from `kinetic_df`.
#' @param well_flags Optional per-well QC flags: `Plate_ID`, `Well`, `QC_Flag`.
#'   `"OK"` (or `NA`) means no problem; any other text is a flag shown in QC
#'   plots and, by default, excluded from scoring.
#' @param wells Optional well annotation, one row per plate and well:
#'   `Plate_ID`, `Well`, `Gene`, `Type`, optional `Is_Inplate_Control`. If
#'   `NULL`, it is taken from `kinetic_df`.
#' @param name A short name for the dataset.
#' @details Wells are stored zero-padded (`"A01"`). `Row` and `Col` are derived
#'   from the well name. Treatment labels are free text; the untreated control
#'   plates are those whose `Drug` equals `chime_options()$control_label`
#'   (see [chime_conventions]).
#'
#'   **Why a class of its own.** Growth reads are three-way data: well by
#'   plate by time. Plates differ in the number of reads and in when each was
#'   taken, so the reads fit neither one matrix per screen nor an assay with
#'   one column per sample. This class keeps them as they were measured, with
#'   the layout, the plates and the QC decisions beside them. Once a well has
#'   been reduced to its endpoints the data are a wells-by-plates matrix, and
#'   [chime_to_se()] and [chime_from_se()] convert that to and from a
#'   `SummarizedExperiment`.
#' @return An object of class `chime_dataset`: a list with `reads`, `stain`,
#'   `wells`, `plates`, `well_flags` and `meta`.
#' @seealso [chime_read_dataset()], [chime_select()], [chime_kinetic_df()],
#'   [chime_to_se()]
#' @examples
#' ds <- chime_example_dataset()
#' ds
#' @export
chime_dataset <- function(kinetic_df, stain_df = NULL, plates = NULL, well_flags = NULL,
                          wells = NULL, name = "dataset") {
  k <- as.data.frame(kinetic_df, stringsAsFactors = FALSE)
  .chime_need(k, c("Plate_ID", "Well", "Cycle", "Time_Hr", "OD"), "kinetic_df")
  k$Plate_ID <- as.character(k$Plate_ID)
  k$Well <- .chime_pad_well(k$Well)

  # wells
  if (is.null(wells)) {
    .chime_need(k, c("Gene", "Type"), "kinetic_df (or give `wells`)")
    wc <- intersect(c("Plate_ID", "Well", "Gene", "Type", "Is_Inplate_Control"), names(k))
    wells <- k[!duplicated(k[c("Plate_ID", "Well")]), wc, drop = FALSE]
  }
  wells <- as.data.frame(wells, stringsAsFactors = FALSE)
  .chime_need(wells, c("Plate_ID", "Well", "Gene", "Type"), "wells")
  wells$Plate_ID <- as.character(wells$Plate_ID)
  wells$Well <- .chime_pad_well(wells$Well)
  if (!"Is_Inplate_Control" %in% names(wells)) wells$Is_Inplate_Control <- FALSE
  wells$Is_Inplate_Control <- wells$Is_Inplate_Control %in% TRUE
  wells$Row <- sub("[0-9]+$", "", wells$Well)
  wells$Col <- as.integer(sub("^[A-Z]+", "", wells$Well))
  wells <- wells[c("Plate_ID", "Well", "Row", "Col", "Gene", "Type", "Is_Inplate_Control")]
  rownames(wells) <- NULL
  if (anyDuplicated(wells[c("Plate_ID", "Well")])) stop("wells has duplicated Plate_ID/Well rows", call. = FALSE)

  # plates
  if (is.null(plates)) {
    .chime_need(k, c("Media", "Drug", "Bio_Rep"), "kinetic_df (or give `plates`)")
    pc <- intersect(c("Plate_ID", "Media", "Drug", "Bio_Rep", names(.chime_plate_defaults)), names(k))
    plates <- k[!duplicated(k$Plate_ID), pc, drop = FALSE]
  }
  plates <- as.data.frame(plates, stringsAsFactors = FALSE)
  .chime_need(plates, c("Plate_ID", "Media", "Drug", "Bio_Rep"), "plates")
  plates$Plate_ID <- as.character(plates$Plate_ID)
  if (anyDuplicated(plates$Plate_ID)) stop("plates has duplicated Plate_ID", call. = FALSE)
  for (n in names(.chime_plate_defaults)) {
    if (!n %in% names(plates)) plates[[n]] <- .chime_plate_defaults[[n]]
  }
  plates$Media <- as.character(plates$Media)
  plates$Drug <- as.character(plates$Drug)
  plates$Bio_Rep <- as.integer(plates$Bio_Rep)
  plates$Tech_Rep <- as.integer(plates$Tech_Rep)
  plates$QC_Passed <- !(plates$QC_Passed %in% FALSE)
  plates$Batch_ID <- ifelse(is.na(plates$Batch_ID), plates$Plate_ID, as.character(plates$Batch_ID))
  plates$Label <- ifelse(is.na(plates$Label), plates$Plate_ID, as.character(plates$Label))

  unknown <- setdiff(unique(c(k$Plate_ID, wells$Plate_ID)), plates$Plate_ID)
  if (length(unknown)) {
    stop("Plate(s) with reads or wells but no row in `plates`: ", paste(utils::head(unknown, 5), collapse = ", "), call. = FALSE)
  }

  reads <- k[c("Plate_ID", "Well", "Cycle", "Time_Hr", "OD")]
  reads$Cycle <- as.integer(reads$Cycle)
  reads$Time_Hr <- as.numeric(reads$Time_Hr)
  reads$OD <- as.numeric(reads$OD)
  rownames(reads) <- NULL
  miss_w <- !paste(reads$Plate_ID, reads$Well) %in% paste(wells$Plate_ID, wells$Well)
  if (any(miss_w)) stop(sum(miss_w), " read(s) have no well annotation in `wells`", call. = FALSE)

  # derived plate facts
  rp <- unique(reads$Plate_ID)
  plates$Has_Growth <- plates$Plate_ID %in% rp
  plates$N_Wells <- as.integer(table(factor(wells$Plate_ID, levels = plates$Plate_ID)))
  plates$N_Reads <- as.integer(tapply(reads$Cycle, factor(reads$Plate_ID, levels = plates$Plate_ID),
                                      function(x) length(unique(x))))
  plates$N_Reads[is.na(plates$N_Reads)] <- 0L

  # stain
  if (is.null(stain_df)) {
    stain <- data.frame(Plate_ID = character(0), Well = character(0), Biofilm_Stain_OD_Raw = numeric(0),
                        Stain_Cycle_Used = integer(0), stringsAsFactors = FALSE)
  } else {
    stain <- as.data.frame(stain_df, stringsAsFactors = FALSE)
    .chime_need(stain, c("Plate_ID", "Well", "Biofilm_Stain_OD_Raw"), "stain_df")
    if (!"Stain_Cycle_Used" %in% names(stain)) stain$Stain_Cycle_Used <- NA_integer_
    stain <- stain[c("Plate_ID", "Well", "Biofilm_Stain_OD_Raw", "Stain_Cycle_Used")]
    stain$Plate_ID <- as.character(stain$Plate_ID)
    stain$Well <- .chime_pad_well(stain$Well)
  }
  plates$Has_Stain <- plates$Plate_ID %in% stain$Plate_ID

  # well flags
  if (is.null(well_flags)) {
    wf <- data.frame(Plate_ID = character(0), Well = character(0), QC_Flag = character(0), stringsAsFactors = FALSE)
  } else {
    wf <- as.data.frame(well_flags, stringsAsFactors = FALSE)
    .chime_need(wf, c("Plate_ID", "Well", "QC_Flag"), "well_flags")
    wf <- wf[c("Plate_ID", "Well", "QC_Flag")]
    wf$Plate_ID <- as.character(wf$Plate_ID)
    wf$Well <- .chime_pad_well(wf$Well)
    wf$QC_Flag <- as.character(wf$QC_Flag)
  }
  plates$N_Flagged <- as.integer(table(factor(wf$Plate_ID[!.chime_flag_ok(wf$QC_Flag)], levels = plates$Plate_ID)))

  first <- c("Plate_ID", "Batch_ID", "Label", "Platform", "Start_Date", "Media", "Drug", "Bio_Rep", "Tech_Rep")
  plates <- plates[c(first, setdiff(names(plates), first))]
  rownames(plates) <- NULL

  structure(list(
    reads = reads, stain = stain, wells = wells, plates = plates, well_flags = wf,
    meta = list(name = as.character(name), format = .chime_dataset_format,
                created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                package_version = as.character(utils::packageVersion("CGExplorer")))
  ), class = "chime_dataset")
}

.chime_flag_ok <- function(x) is.na(x) | x %in% c("OK", "")

.chime_check_dataset <- function(ds) {
  if (!inherits(ds, "chime_dataset")) stop("Expected a chime_dataset (see chime_dataset())", call. = FALSE)
  if (!identical(ds$meta$format, .chime_dataset_format)) {
    stop("Unsupported dataset format: ", ds$meta$format, call. = FALSE)
  }
  invisible(ds)
}

#' @export
print.chime_dataset <- function(x, ...) {
  p <- x$plates
  tab <- function(v, n = 6) {
    t <- sort(table(v, useNA = "ifany"), decreasing = TRUE)
    s <- paste0(names(t), " (", t, ")")
    if (length(s) > n) s <- c(s[seq_len(n)], sprintf("... %d more", length(s) - n))
    paste(s, collapse = ", ")
  }
  cat(sprintf("<chime_dataset> %s: %d plates in %d batches, %s growth reads\n",
              x$meta$name, nrow(p), length(unique(p$Batch_ID)), format(nrow(x$reads), big.mark = ",")))
  cat("  media:     ", tab(p$Media), "\n", sep = "")
  cat("  treatments:", tab(p$Drug), "\n", sep = " ")
  cat(sprintf("  with growth reads: %d; with stain read: %d; failed plate QC: %d; flagged wells: %d\n",
              sum(p$Has_Growth), sum(p$Has_Stain), sum(!p$QC_Passed), sum(p$N_Flagged)))
  cat(sprintf("  untreated label (control_label): \"%s\" on %d plates\n",
              .chime_opt("control_label"), sum(p$Drug %in% .chime_opt("control_label"))))
  invisible(x)
}

#' Save and open a CHIME dataset file
#'
#' @param ds A [chime_dataset()].
#' @param file Path of the `.rds` file.
#' @return `chime_write_dataset()` returns `file` invisibly;
#'   `chime_read_dataset()` returns the dataset.
#' @examples
#' f <- tempfile(fileext = ".rds")
#' chime_write_dataset(chime_example_dataset(), f)
#' chime_read_dataset(f)
#' @export
chime_write_dataset <- function(ds, file) {
  .chime_check_dataset(ds)
  saveRDS(ds, file, compress = "xz")
  invisible(file)
}

#' @rdname chime_write_dataset
#' @export
chime_read_dataset <- function(file) {
  if (!file.exists(file)) stop("File not found: ", file, call. = FALSE)
  ds <- readRDS(file)
  .chime_check_dataset(ds)
}

#' Growth reads with well and plate annotations
#'
#' Joins the compact growth reads of a dataset back to the wide table that
#' [chime_blank_correct()] and the CHIME functions expect.
#'
#' @param ds A [chime_dataset()].
#' @param plates Plate IDs to include, or a [chime_selection][chime_select()].
#'   `NULL` means all plates.
#' @return A data.frame with one row per plate, well and read.
#' @examples
#' kin <- chime_kinetic_df(chime_example_dataset(), plates = "P1")
#' head(kin[c("Plate_ID", "Well", "Gene", "Drug", "Time_Hr", "OD")])
#' @export
chime_kinetic_df <- function(ds, plates = NULL) {
  .chime_check_dataset(ds)
  if (!is.null(ds$endpoints)) {
    stop("This dataset came from a SummarizedExperiment: it has endpoints but no growth reads",
         call. = FALSE)
  }
  pid <- .chime_plate_ids(ds, plates)
  r <- ds$reads[ds$reads$Plate_ID %in% pid, , drop = FALSE]
  w <- ds$wells[ds$wells$Plate_ID %in% pid, , drop = FALSE]
  p <- ds$plates[ds$plates$Plate_ID %in% pid,
                 c("Plate_ID", "Batch_ID", "Start_Date", "Platform", "Media", "Drug", "Bio_Rep",
                   "Tech_Rep", "Status_Flags"), drop = FALSE]
  wi <- match(paste(r$Plate_ID, r$Well), paste(w$Plate_ID, w$Well))
  pi <- match(r$Plate_ID, p$Plate_ID)
  out <- data.frame(
    Cycle = r$Cycle, Well = r$Well, Row = w$Row[wi], Col = w$Col[wi], OD = r$OD,
    Batch_ID = p$Batch_ID[pi], Start_Date = p$Start_Date[pi], Platform = p$Platform[pi],
    Media = p$Media[pi], Drug = p$Drug[pi], Bio_Rep = p$Bio_Rep[pi], Tech_Rep = p$Tech_Rep[pi],
    Plate_ID = r$Plate_ID, Status_Flags = p$Status_Flags[pi], Time_Hr = r$Time_Hr,
    Gene = w$Gene[wi], Type = w$Type[wi], Is_Inplate_Control = w$Is_Inplate_Control[wi],
    stringsAsFactors = FALSE
  )
  out
}

.chime_plate_ids <- function(ds, plates) {
  if (is.null(plates)) return(ds$plates$Plate_ID)
  if (inherits(plates, "chime_selection")) plates <- plates$plates
  unknown <- setdiff(plates, ds$plates$Plate_ID)
  if (length(unknown)) stop("Unknown plate(s): ", paste(utils::head(unknown, 5), collapse = ", "), call. = FALSE)
  as.character(plates)
}

#' Select plates for an analysis
#'
#' A selection is a named set of plates from a dataset: a batch built by the
#' user. It holds only plate IDs, so it is cheap to keep many and it never
#' changes the dataset. Filters combine with AND; `NULL` means "any".
#'
#' @param ds A [chime_dataset()].
#' @param plates Plate IDs.
#' @param batches Batch IDs.
#' @param media,drugs Media and treatment labels.
#' @param qc_passed If `TRUE`, only plates that passed plate QC.
#' @param growth_only If `TRUE` (default), only plates with growth reads.
#' @param name Name of the selection.
#' @return An object of class `chime_selection`: a list with `name`, `plates`
#'   and `created`.
#' @examples
#' ds <- chime_example_dataset()
#' s <- chime_select(ds, media = "MediumA", name = "first look")
#' s
#' @export
chime_select <- function(ds, plates = NULL, batches = NULL, media = NULL, drugs = NULL,
                         qc_passed = NULL, growth_only = TRUE, name = "selection") {
  .chime_check_dataset(ds)
  p <- ds$plates
  keep <- rep(TRUE, nrow(p))
  if (!is.null(plates)) keep <- keep & p$Plate_ID %in% plates
  if (!is.null(batches)) keep <- keep & p$Batch_ID %in% batches
  if (!is.null(media)) keep <- keep & p$Media %in% media
  if (!is.null(drugs)) keep <- keep & p$Drug %in% drugs
  if (isTRUE(qc_passed)) keep <- keep & p$QC_Passed
  if (isTRUE(growth_only)) keep <- keep & p$Has_Growth
  structure(list(name = as.character(name), plates = p$Plate_ID[keep],
                 created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            class = "chime_selection")
}

#' @export
print.chime_selection <- function(x, ...) {
  cat(sprintf("<chime_selection> %s: %d plates\n", x$name, length(x$plates)))
  if (length(x$plates)) cat("  ", paste(utils::head(x$plates, 6), collapse = ", "),
                            if (length(x$plates) > 6) ", ..." else "", "\n", sep = "")
  invisible(x)
}

#' Check that a selection can be analysed
#'
#' Checks the experimental design of a selection before anything is run: every
#' medium with treated plates needs untreated control plates, each treatment
#' should have at least two replicate plates, plates should share one layout,
#' and so on. The app shows these checks live while plates are being chosen.
#'
#' @param ds A [chime_dataset()].
#' @param selection A [chime_selection][chime_select()] or plate IDs.
#' @param control_label Label of the untreated control plates.
#' @return An object of class `chime_selection_check`: a list with `checks`
#'   (data.frame: `Level` = `"error"`, `"warning"` or `"note"`, `Check`,
#'   `Message`), `design` (plates per medium and treatment, with the number of
#'   replicate plates) and `ok` (`TRUE` when there is no error).
#' @examples
#' ds <- chime_example_dataset()
#' chime_check_selection(ds, chime_select(ds))
#' @export
chime_check_selection <- function(ds, selection, control_label = chime_options()$control_label) {
  .chime_check_dataset(ds)
  pid <- .chime_plate_ids(ds, selection)
  p <- ds$plates[ds$plates$Plate_ID %in% pid, , drop = FALSE]
  out <- list()
  add <- function(level, check, msg) out[[length(out) + 1L]] <<- data.frame(Level = level, Check = check, Message = msg, stringsAsFactors = FALSE)

  if (!nrow(p)) {
    add("error", "empty", "No plates selected.")
  } else {
    ng <- p$Plate_ID[!p$Has_Growth]
    if (length(ng)) add("warning", "no_growth_reads", sprintf("%d plate(s) have no growth reads and will be left out: %s", length(ng), paste(ng, collapse = ", ")))
    fq <- p$Plate_ID[!p$QC_Passed]
    if (length(fq)) add("warning", "plate_qc_failed", sprintf("%d plate(s) failed plate QC: %s", length(fq), paste(fq, collapse = ", ")))
    if (any(is.na(p$Media) | tolower(p$Media) %in% c("unknown", "")) || any(is.na(p$Drug) | tolower(p$Drug) %in% c("unknown", ""))) {
      add("warning", "unknown_metadata", "Some plates have an unknown medium or treatment; they are analysed as their own group.")
    }
    a <- p[p$Has_Growth, , drop = FALSE]
    if (!any(a$Drug %in% control_label)) {
      add("error", "no_controls", sprintf("No untreated control plates (treatment \"%s\"). Set chime_options(control_label = ...) if your label differs.", control_label))
    }
    for (m in unique(a$Media)) {
      am <- a[a$Media %in% m, , drop = FALSE]
      trt <- setdiff(unique(am$Drug), control_label)
      nc <- sum(am$Drug %in% control_label)
      if (length(trt) && nc == 0) add("error", "no_controls_in_medium", sprintf("Medium %s: treated plates but no untreated control plates.", m))
      if (nc == 1) add("warning", "one_control", sprintf("Medium %s: only one untreated control plate; scores rely on the variance of the treated plates.", m))
      for (d in trt) {
        n <- sum(am$Drug %in% d)
        if (n < 2) add("warning", "one_replicate", sprintf("Medium %s, %s: only one plate; its score cannot be tested on its own replicates.", m, d))
      }
      if (!length(trt)) add("note", "controls_only", sprintf("Medium %s: control plates only; nothing to score, but QC and plots are available.", m))
    }
    if (length(unique(a$N_Wells)) > 1) add("warning", "mixed_format", sprintf("Plate formats differ (%s wells).", paste(sort(unique(a$N_Wells)), collapse = "/")))
    w <- ds$wells[ds$wells$Plate_ID %in% a$Plate_ID & ds$wells$Type == "Mutant", c("Plate_ID", "Gene")]
    if (nrow(w)) {
      cov <- tapply(w$Plate_ID, w$Gene, function(x) length(unique(x)))
      part <- sum(cov < nrow(a))
      if (part) add("warning", "mixed_layout", sprintf("%d of %d library strains are missing from some plates (plates use different layouts).", part, length(cov)))
    }
    nostain <- sum(!a$Has_Stain)
    if (nostain) add("note", "no_stain", sprintf("%d plate(s) have no stain read; the biofilm endpoint uses the others only.", nostain))
    nf <- sum(a$N_Flagged)
    if (nf) add("note", "flagged_wells", sprintf("%d flagged well(s) in the selection; they are left out of scoring by default.", nf))
  }
  checks <- if (length(out)) do.call(rbind, out) else data.frame(Level = character(0), Check = character(0), Message = character(0))
  design <- if (nrow(p)) {
    d <- stats::aggregate(Plate_ID ~ Media + Drug, data = p[p$Has_Growth, , drop = FALSE], FUN = length)
    names(d)[3] <- "N_Plates"
    d$Control <- d$Drug %in% control_label
    d[order(d$Media, !d$Control, d$Drug), , drop = FALSE]
  } else data.frame()
  rownames(design) <- NULL
  structure(list(checks = checks, design = design, ok = !any(checks$Level == "error"),
                 n_plates = nrow(p)), class = "chime_selection_check")
}

#' @export
print.chime_selection_check <- function(x, ...) {
  cat(sprintf("<chime_selection_check> %d plates: %s\n", x$n_plates, if (x$ok) "ready" else "not ready"))
  if (nrow(x$design)) print(x$design, row.names = FALSE)
  if (nrow(x$checks)) {
    for (i in seq_len(nrow(x$checks))) cat(sprintf("  [%s] %s\n", x$checks$Level[i], x$checks$Message[i]))
  }
  invisible(x)
}

#' A small synthetic dataset
#'
#' Four 96-well plates of one medium (two untreated, two treated with
#' `"DrugA"`) with eight blanks, eight wild-type wells and 80 library strains, two of
#' which (`g01`, `g02`) grow poorly under the treatment. All names are made up.
#'
#' This is a **fixture**: small, fast and always the same, with two strains
#' whose names are known in advance, which is what examples and tests need.
#' For a screen that behaves like a real one, with several screens, plate
#' artifacts and a ground truth to score a method against, use
#' [chime_simulate()].
#'
#' @param seed Random seed.
#' @return A [chime_dataset()].
#' @seealso [chime_simulate()]
#' @examples
#' chime_example_dataset()
#' @export
chime_example_dataset <- function(seed = 1) {
  .chime_local_seed(seed)
  wells <- as.vector(t(outer(LETTERS[1:8], 1:12, function(r, c) sprintf("%s%02d", r, c))))
  type <- c(rep("Blank", 8), rep("WT_Control", 8), rep("Mutant", 80))
  gene <- c(rep("Blank", 8), rep("WT", 8), sprintf("g%02d", 1:80))
  ctrl <- chime_options()$control_label
  plates <- data.frame(Plate_ID = sprintf("P%d", 1:4), Batch_ID = rep(c("B1", "B2"), 2),
                       Media = "MediumA", Drug = rep(c(ctrl, "DrugA"), each = 2), Bio_Rep = rep(1:2, 2),
                       stringsAsFactors = FALSE)
  t_hr <- seq(0, 24, by = 1)
  reads <- list(); stain <- list()
  for (i in seq_len(nrow(plates))) {
    treated <- plates$Drug[i] != ctrl
    cap <- ifelse(type == "Blank", 0, stats::rnorm(96, 0.8, 0.05))
    if (treated) cap <- cap * 0.85
    if (treated) cap[gene %in% c("g01", "g02")] <- cap[gene %in% c("g01", "g02")] * 0.3
    od <- outer(t_hr, cap, function(t, k) 0.05 + k / (1 + exp(-(t - 8) / 1.5)))
    od <- od + stats::rnorm(length(od), 0, 0.005)
    reads[[i]] <- data.frame(Plate_ID = plates$Plate_ID[i], Well = rep(wells, each = length(t_hr)),
                             Cycle = rep(seq_along(t_hr), 96), Time_Hr = rep(t_hr, 96), OD = as.vector(od),
                             stringsAsFactors = FALSE)
    stain[[i]] <- data.frame(Plate_ID = plates$Plate_ID[i], Well = wells,
                             Biofilm_Stain_OD_Raw = 0.1 + pmax(cap, 0) * stats::runif(96, 0.8, 1.2),
                             stringsAsFactors = FALSE)
  }
  w <- do.call(rbind, lapply(plates$Plate_ID, function(p) data.frame(Plate_ID = p, Well = wells, Gene = gene, Type = type, stringsAsFactors = FALSE)))
  flags <- data.frame(Plate_ID = "P3", Well = "C05", QC_Flag = "Suspect contamination", stringsAsFactors = FALSE)
  chime_dataset(do.call(rbind, reads), do.call(rbind, stain), plates = plates, well_flags = flags,
                wells = w, name = "example")
}
