.chime_option_defaults <- list(
  control_label = "Untreated",
  timezone = "UTC"
)

#' Package settings
#'
#' Read or change the settings that every CGExplorer function and the Shiny
#' app share. There are only two, and each one has a single meaning across the
#' package. See [chime_conventions] for the data conventions they belong to.
#'
#' @param ... Settings to change, as `name = value`. Call with no arguments to
#'   see the current values.
#' @param reset If `TRUE`, restore every setting to its default first.
#'
#' @section Settings:
#'
#' \describe{
#'   \item{`control_label` (default `"Untreated"`)}{The treatment label that
#'     marks **untreated control plates**, the plates every treated plate is
#'     compared against. Set it to the label your plate metadata uses (for
#'     example `"Vehicle"`, `"DMSO"` or `"Control"`). It must match each
#'     plate's treatment label in full, including upper and lower case. It
#'     decides which plates the scoring functions compare against, and the
#'     order of panels in growth-curve PDFs (untreated plates first).}
#'   \item{`timezone` (default `"UTC"`)}{The Olson time zone in which your
#'     plate reader's clock runs (for example `"Europe/Berlin"`). It is used
#'     only to label absolute read times when plates are created or stored. The
#'     default `"UTC"` means "instrument clock time, zone not recorded", which is
#'     what [chime_read_tecan()] returns. **Analysis results never depend on
#'     it**: growth curves and metrics use time since each plate's first read.}
#' }
#'
#' Settings last for the R session. To make them permanent, put a call in
#' your `.Rprofile`, for example
#' `CGExplorer::chime_options(control_label = "Vehicle")`. The app takes the
#' same settings as arguments: `run_cgexplorer_app(control_label = "Vehicle")`.
#'
#' @return The settings as a named list. When settings are changed, the
#'   previous values, invisibly (so they can be restored with
#'   `do.call(chime_options, old)`).
#' @examples
#' chime_options()                                # current settings
#' old <- chime_options(control_label = "Vehicle")
#' chime_options()$control_label
#' do.call(chime_options, old)                    # restore
#' @export
chime_options <- function(..., reset = FALSE) {
  if (isTRUE(reset)) {
    options(stats::setNames(rep(list(NULL), length(.chime_option_defaults)),
                            paste0("CGExplorer.", names(.chime_option_defaults))))
  }
  current <- function() {
    stats::setNames(lapply(names(.chime_option_defaults), function(n) {
      getOption(paste0("CGExplorer.", n), .chime_option_defaults[[n]])
    }), names(.chime_option_defaults))
  }
  new <- list(...)
  if (!length(new)) return(current())
  unknown <- setdiff(names(new), names(.chime_option_defaults))
  if (is.null(names(new)) || any(!nzchar(names(new))) || length(unknown)) {
    stop("Unknown setting(s): ", paste(unknown, collapse = ", "),
         ". Available: ", paste(names(.chime_option_defaults), collapse = ", "), call. = FALSE)
  }
  if (!is.null(new$control_label)) {
    v <- new$control_label
    if (!is.character(v) || length(v) != 1L || is.na(v) || !nzchar(trimws(v))) {
      stop("control_label must be one non-empty character string", call. = FALSE)
    }
  }
  if (!is.null(new$timezone)) {
    v <- new$timezone
    if (!is.character(v) || length(v) != 1L || !v %in% OlsonNames()) {
      stop("timezone must be one valid Olson time zone name (see OlsonNames())", call. = FALSE)
    }
  }
  old <- current()
  options(stats::setNames(new, paste0("CGExplorer.", names(new))))
  invisible(old[names(new)])
}

.chime_opt <- function(name) chime_options()[[name]]

#' Data conventions and settings
#'
#' The conventions CGExplorer expects in plate layouts, plate metadata and
#' read tables, and how the package settings ([chime_options()]) relate to
#' them. Every function in the package follows these rules, so data prepared
#' once can be used everywhere.
#'
#' @section Untreated control plates (control_label):
#'
#' Each plate carries a treatment label (`Drug` in the plate table). Plates whose label equals `chime_options()$control_label`
#' (default `"Untreated"`) are the **untreated controls**; every other label
#' is a treatment and is free text (for example `"DrugA"`, `"DrugA_10uM"`).
#' A missing treatment is shown as "Unspecified". It is never assumed to be
#' untreated.
#'
#' If your metadata uses another word for untreated plates, either set
#' `chime_options(control_label = "...")` once, or rename the label in your
#' metadata. Use the same label in every batch you want to analyse together.
#'
#' @section Well types in a layout (Type):
#'
#' Every well of a layout has one `Type`:
#' \describe{
#'   \item{`Blank`}{Medium without cells. Blank wells are used for blank
#'     correction (the per-plate, per-read median of clean blanks is subtracted).}
#'   \item{`WT_Control`}{The wild-type (parent) strain. It is the growth
#'     reference of a plate.}
#'   \item{`Mutant`}{A library strain to be scored. The help pages say
#'     *strain* for these; `Mutant` is only the name of the well type.}
#'   \item{`Reference`}{A reference strain that is neither wild type nor a
#'     library strain (for example a complemented or marker strain). It never
#'     sets a wild-type baseline and is never scored.
#'     Set it in the layout; no well is a reference unless the layout says so.}
#'   \item{`Empty`}{No sample. Ignored.}
#' }
#' A layout also gives each well a `Gene`, which holds the **strain name** (a
#' deletion library names its strains after the deleted gene), `Row` (letter) and
#' `Column` (number).
#'
#' @section In-plate untreated control wells (Is_Inplate_Control, optional):
#'
#' Some layouts place untreated wells inside each treated plate. Most screens
#' do not, and **nothing requires them**. Where a layout has them, mark them
#' with a logical column `Is_Inplate_Control = TRUE`; when the column is
#' absent every well is treated as `FALSE`. Marked wells are carried through
#' but left out of blank correction and of scoring. They feed only an
#' optional quality-control audit. Untreated control *plates* (see above) are
#' the comparison CHIME uses.
#'
#' @section Wells and plates:
#'
#' Wells are named in two equivalent ways: `Well` is zero-padded (`"A01"`)
#' and `Well_ID` is not (`"A1"`). 96- and 384-well plates are supported.
#' Plates are identified by `Plate_ID` in tables and by `uuid` in stored
#' objects.
#'
#' A plate's **format** is derived from its own wells: the smallest standard
#' format (up to 1536) that holds every well in the layout. `Is_Edge` marks
#' the outer ring of that format, so the same table may hold 96- and 384-well
#' plates and each gets the right edge wells. A layout with rows or columns
#' missing is still measured against the full format it belongs to.
#'
#' @section Well endpoints:
#'
#' Each well of a plate is summarised by the same endpoint names everywhere,
#' in tables, scores and plots:
#' \describe{
#'   \item{`Growth_AUC`}{Area under the blank-corrected growth curve.}
#'   \item{`Growth_Max_OD`}{Highest blank-corrected OD.}
#'   \item{`Growth_Delta_OD`}{Highest OD minus the first one: how much the
#'     well grew.}
#'   \item{`Biofilm_Stain_OD`}{Blank-corrected final stain read.}
#'   \item{`Biofilm_Growth_Adjusted`}{Stain with the plate's biofilm-growth
#'     relation divided out, from [chime_decouple_biofilm()].}
#' }
#' [chime_blank_correct()] computes them, [chime_endpoints()] returns them for
#' a dataset, and they are the `endpoint` argument of the scoring functions.
#'
#' @section Time (timezone):
#'
#' Read times are the plate reader's clock time. [chime_read_tecan()] returns
#' them labelled `"UTC"`, meaning the zone was not recorded. Set
#' `chime_options(timezone = ...)` if you want stored absolute times in the
#' instrument's zone. All analysis uses time since each plate's first read
#' (`Time_Hr`), so the time zone never changes a result.
#'
#' @section Stored plates (storage schema 2):
#'
#' Plates and batches can be archived one `.rds` file each, built with
#' [chime_storage_plate()] and [chime_storage_batch()]. Identifiers are derived from the batch and plate
#' IDs ([chime_storage_uuid()]), so an unchanged batch always re-exports to
#' identical files; read times are stored in the plate's `timezone`; the QC
#' verdict and per-well QC flags are stored with the plate; the layout uses
#' `Is_Inplate_Control`. [chime_validate_storage()] checks an object against
#' these rules.
#'
#' @return None: this page describes data conventions and is not a function.
#' @examples
#' # the shared settings
#' chime_options()
#'
#' # plate metadata, layout and well endpoints that follow the conventions
#' ds <- chime_example_dataset()
#' ds$plates[c("Plate_ID", "Media", "Drug", "Bio_Rep")]
#' table(ds$wells$Type)
#' names(chime_endpoints(ds))
#' @seealso [chime_options()], [chime_read_tecan()], [chime_ingest_plates()],
#'   [chime_blank_correct()], [chime_storage_plate()]
#' @name chime_conventions
#' @aliases CGExplorer-conventions
NULL
