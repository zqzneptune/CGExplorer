# To and from SummarizedExperiment.
#
# A screen has two shapes. The growth reads are three-way data (well x plate x
# time), with a different number of reads and different clock times on each
# plate, so they do not fit a matrix with one column per sample; they live in
# a chime_dataset. The well endpoints are a plain wells x plates matrix, and
# that is what goes into a SummarizedExperiment.

# Endpoint columns that become assays, in this order. Growth_Max_OD_Raw is
# carried along because the detector-range check reads it.
.chime_se_assays <- c("Growth_AUC", "Growth_Max_OD", "Growth_Delta_OD",
                      "Biofilm_Stain_OD", "Biofilm_Growth_Adjusted", "Growth_Max_OD_Raw")
.chime_se_stain <- c("Biofilm_Stain_OD", "Biofilm_Growth_Adjusted")

#' Well endpoints as a SummarizedExperiment
#'
#' `chime_to_se()` turns the well endpoints of a dataset into a
#' [SummarizedExperiment][SummarizedExperiment::SummarizedExperiment-class],
#' with wells in rows and plates in columns. `chime_from_se()` goes the other
#' way: it takes endpoints computed anywhere and gives a dataset that the
#' scoring functions accept.
#'
#' @details
#' The object holds:
#'
#' | Part | Content |
#' |---|---|
#' | `assays` | one numeric matrix per endpoint (`Growth_AUC`, `Growth_Max_OD`, ...), and `QC_Flag`, a character matrix of well flags (`"OK"` when not flagged) |
#' | `rowData` | the layout: `Well`, `Row`, `Col`, `Gene`, `Type`, `Is_Inplate_Control` |
#' | `colData` | the plate table: `Plate_ID`, `Batch_ID`, `Media`, `Drug`, `Bio_Rep`, plate QC, ... |
#'
#' A row is a well position, so every plate must have the same strain in the
#' same well. Plates with different layouts are refused with an error that
#' names them; convert each layout on its own.
#'
#' **What is not in the object.** Growth reads are three-way data (well by
#' plate by time), and plates differ in how many reads they have and when.
#' They stay in the [chime_dataset()], which is the reason that class exists.
#' A dataset made by `chime_from_se()` therefore has endpoints but no reads:
#' it can be scored, flagged and mapped, but has no growth curves to draw.
#'
#' [chime_score()], [chime_score_quick()] and [chime_score_zscore()] also take
#' a `SummarizedExperiment` directly, when it uses the column names above.
#'
#' @param ds A [chime_dataset()].
#' @param plates Plate IDs or a [chime_selection][chime_select()]; `NULL` for
#'   every plate. Plates without growth reads have no endpoints and are left
#'   out.
#' @return `chime_to_se()` returns a `SummarizedExperiment`; `chime_from_se()`
#'   returns a [chime_dataset()].
#' @seealso [chime_profiles_se()] for the strain-by-plate values behind a
#'   scoring result.
#' @examples
#' ds <- chime_example_dataset()
#' se <- chime_to_se(ds)
#' se
#' SummarizedExperiment::assay(se, "Growth_AUC")[1:3, ]
#'
#' # subset it like any other SummarizedExperiment, then score it
#' library_wells <- SummarizedExperiment::rowData(se)$Type == "Mutant"
#' chime_score(se[library_wells, ])
#'
#' # and back
#' chime_from_se(se)
#' @export
chime_to_se <- function(ds, plates = NULL) {
  .chime_check_dataset(ds)
  ep <- chime_endpoints(ds, plates)
  pid <- ds$plates$Plate_ID[ds$plates$Plate_ID %in% ep$Plate_ID]
  note <- c("Gene", "Type", "Is_Inplate_Control")
  lay <- ds$wells[ds$wells$Plate_ID %in% pid, , drop = FALSE]
  ref <- lay[lay$Plate_ID == pid[1], , drop = FALSE]
  ref <- ref[order(.chime_row_index(ref$Row), ref$Col), , drop = FALSE]
  same <- vapply(pid, function(p) {
    x <- lay[lay$Plate_ID == p, , drop = FALSE]
    i <- match(ref$Well, x$Well)
    nrow(x) == nrow(ref) && !anyNA(i) &&
      all(vapply(note, function(k) identical(as.character(x[[k]][i]), as.character(ref[[k]])), logical(1)))
  }, logical(1))
  if (!all(same)) {
    stop("Plates have different layouts, so their wells cannot share rows. ",
         "Not the layout of ", pid[1], ": ", paste(utils::head(pid[!same], 5), collapse = ", "),
         if (sum(!same) > 5) sprintf(" and %d more", sum(!same) - 5L),
         ". Convert one layout at a time with `plates`.", call. = FALSE)
  }

  at <- cbind(match(ep$Well, ref$Well), match(ep$Plate_ID, pid))
  as_matrix <- function(v, empty) {
    m <- matrix(empty, nrow(ref), length(pid), dimnames = list(ref$Well, pid))
    m[at] <- v
    m
  }
  use <- intersect(.chime_se_assays, names(ep))
  assays <- lapply(stats::setNames(use, use), function(n) as_matrix(as.numeric(ep[[n]]), NA_real_))
  assays$QC_Flag <- as_matrix(ep$QC_Flag, "OK")

  rd <- ref[c("Well", "Row", "Col", note)]
  cd <- ds$plates[match(pid, ds$plates$Plate_ID), setdiff(names(ds$plates), "N_Reads"), drop = FALSE]
  SummarizedExperiment::SummarizedExperiment(
    assays = assays,
    rowData = S4Vectors::DataFrame(rd, row.names = ref$Well),
    colData = S4Vectors::DataFrame(cd, row.names = pid),
    metadata = list(name = ds$meta$name, source = "CGExplorer")
  )
}

#' @rdname chime_to_se
#' @param se A `SummarizedExperiment` with wells in rows and plates in
#'   columns. Row names (or a `Well` column in `rowData`) are well names such
#'   as `"A01"`; column names are plate IDs.
#' @param endpoints Which assays to use, as a vector named by the package's
#'   endpoint names: `c(Growth_AUC = "auc")`. `NULL` takes every assay that
#'   already carries an endpoint name (see [chime_conventions]).
#' @param gene,type Columns of `rowData` with the strain and the well type.
#' @param media,drug,batch,replicate Columns of `colData` with the medium, the
#'   treatment, the batch and the biological replicate number.
#' @param name Name of the dataset; taken from the object when `NULL`.
#' @export
chime_from_se <- function(se, endpoints = NULL, gene = "Gene", type = "Type",
                          media = "Media", drug = "Drug", batch = "Batch_ID",
                          replicate = "Bio_Rep", name = NULL) {
  if (!methods::is(se, "SummarizedExperiment")) {
    stop("Expected a SummarizedExperiment", call. = FALSE)
  }
  have <- SummarizedExperiment::assayNames(se)
  if (is.null(endpoints)) {
    endpoints <- intersect(.chime_se_assays, have)
    names(endpoints) <- endpoints
    if (!length(endpoints)) {
      stop("No assay is named after an endpoint. Say which one to use, for example ",
           "endpoints = c(Growth_AUC = \"", if (length(have)) have[1] else "my_assay", "\")", call. = FALSE)
    }
  }
  unknown <- setdiff(names(endpoints), .chime_se_assays)
  if (is.null(names(endpoints)) || length(unknown)) {
    stop("`endpoints` must be named by endpoint: ", paste(.chime_se_assays, collapse = ", "), call. = FALSE)
  }
  absent <- setdiff(endpoints, have)
  if (length(absent)) stop("No such assay: ", paste(absent, collapse = ", "), call. = FALSE)

  rd <- as.data.frame(SummarizedExperiment::rowData(se), optional = TRUE)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  .chime_need(rd, c(gene, type), "rowData")
  .chime_need(cd, c(media, drug, batch, replicate), "colData")
  well <- .chime_pad_well(if ("Well" %in% names(rd)) rd$Well else rownames(se))
  if (length(well) != nrow(se) || !all(grepl("^[A-Z]+[0-9]+$", well)) || anyDuplicated(well)) {
    stop("Rows must be wells, each named once like \"A01\", in the row names or a `Well` column",
         call. = FALSE)
  }
  pid <- colnames(se)
  if (is.null(pid) || anyDuplicated(pid)) stop("Columns must be named with unique plate IDs", call. = FALSE)

  inplate <- if ("Is_Inplate_Control" %in% names(rd)) rd$Is_Inplate_Control %in% TRUE else FALSE
  wells <- data.frame(Plate_ID = rep(pid, each = nrow(se)), Well = rep(well, ncol(se)),
                      Gene = as.character(rd[[gene]]), Type = as.character(rd[[type]]),
                      Is_Inplate_Control = inplate, stringsAsFactors = FALSE)
  cd$Plate_ID <- pid
  cd$Media <- cd[[media]]; cd$Drug <- cd[[drug]]
  cd$Batch_ID <- cd[[batch]]; cd$Bio_Rep <- cd[[replicate]]
  cd <- cd[setdiff(names(cd), c("Has_Growth", "Has_Stain", "N_Wells", "N_Reads", "N_Flagged"))]

  flags <- NULL
  if ("QC_Flag" %in% have) {
    f <- as.vector(SummarizedExperiment::assay(se, "QC_Flag"))
    flags <- data.frame(wells[c("Plate_ID", "Well")], QC_Flag = f, stringsAsFactors = FALSE)
    flags <- flags[!.chime_flag_ok(f), , drop = FALSE]
  }
  if (is.null(name)) {
    name <- S4Vectors::metadata(se)$name
    if (is.null(name)) name <- "from SummarizedExperiment"
  }
  no_reads <- data.frame(Plate_ID = character(0), Well = character(0), Cycle = integer(0),
                         Time_Hr = numeric(0), OD = numeric(0))
  ds <- chime_dataset(no_reads, plates = cd, wells = wells, well_flags = flags, name = name)

  ep <- cbind(ds$wells, ds$plates[match(ds$wells$Plate_ID, ds$plates$Plate_ID),
                                  c("Batch_ID", "Start_Date", "Platform", "Media", "Drug",
                                    "Bio_Rep", "Tech_Rep", "Status_Flags")])
  for (n in setdiff(.chime_se_assays, "Biofilm_Growth_Adjusted")) ep[[n]] <- NA_real_
  for (n in names(endpoints)) {
    ep[[n]] <- as.numeric(as.matrix(SummarizedExperiment::assay(se, endpoints[[n]])))
  }
  ep$Is_Edge <- .chime_edge_flag(ep$Plate_ID, ep$Row, ep$Col)
  rownames(ep) <- NULL
  ds$endpoints <- ep
  measured <- function(cols) {
    cols <- intersect(cols, names(endpoints))
    ok <- Reduce(`|`, lapply(ep[cols], is.finite), rep(FALSE, nrow(ep)))
    ds$plates$Plate_ID %in% ep$Plate_ID[ok]
  }
  ds$plates$Has_Stain <- measured(.chime_se_stain)
  ds$plates$Has_Growth <- measured(setdiff(.chime_se_assays, .chime_se_stain)) | ds$plates$Has_Stain
  ds
}

# A dataset, from a dataset or a SummarizedExperiment.
.chime_as_dataset <- function(x) {
  if (methods::is(x, "SummarizedExperiment")) chime_from_se(x) else .chime_check_dataset(x)
}

#' Strain profiles of a result as a SummarizedExperiment
#'
#' The values a scoring result was fitted to, with strains in rows and plates
#' in columns. Use it to hand the normalised screen to other Bioconductor
#' packages: clustering, heatmaps, or a design of your own in limma.
#'
#' @param result A result from [chime_score()], [chime_score_quick()] or
#'   [chime_score_zscore()].
#' @return A
#'   [SummarizedExperiment][SummarizedExperiment::SummarizedExperiment-class].
#'   Its first assay is the normalised value (`Norm`, relative to the plate's
#'   library median, or `Z` for plate z-scores); a CHIME result also has
#'   `Raw_Log2`, the value before centring. `rowData` holds the strain,
#'   `colData` the plate, batch, medium, treatment and role (`"control"` or
#'   `"treated"`), and `metadata` the `scores` and `settings` of the run. A
#'   strain missing from a plate is `NA`.
#' @details
#' When [chime_score()] averaged technical replicate plates before fitting, a
#' column is one batch and treatment (`"Screen_1|DrugA"`) and not one physical
#' plate, because that is the unit the model saw.
#' @seealso [chime_to_se()] for the well endpoints
#' @examples
#' res <- chime_score(chime_simulate(n_screens = 3, n_reads = 10, seed = 1))
#' se <- chime_profiles_se(res)
#' se
#' SummarizedExperiment::colData(se)[c("Batch_ID", "Drug", "Role")]
#' @export
chime_profiles_se <- function(result) {
  if (!inherits(result, "chime_quick_result")) {
    stop("Expected a result from one of the scoring functions", call. = FALSE)
  }
  pr <- result$profiles
  if (!nrow(pr)) stop("The result has no strain profiles", call. = FALSE)
  # an averaged column is named after its batch and treatment, which two media
  # may share
  id <- unique(pr[c("Media", "Plate_ID")])
  key <- if (anyDuplicated(id$Plate_ID)) paste(pr$Media, pr$Plate_ID, sep = "|") else pr$Plate_ID
  first <- !duplicated(key)
  cd <- pr[first, c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep")]
  cd$Role <- ifelse(cd$Drug %in% result$settings$control_label, "control", "treated")
  cols <- key[first]
  ord <- order(cd$Media, cd$Batch_ID, cd$Role, cd$Drug, cols)
  cd <- cd[ord, , drop = FALSE]
  cols <- cols[ord]
  genes <- sort(unique(pr$Gene))
  at <- cbind(match(pr$Gene, genes), match(key, cols))
  use <- intersect(c("Norm", "Z", "Raw_Log2"), names(pr))
  assays <- lapply(stats::setNames(use, use), function(n) {
    m <- matrix(NA_real_, length(genes), length(cols), dimnames = list(genes, cols))
    m[at] <- pr[[n]]
    m
  })
  SummarizedExperiment::SummarizedExperiment(
    assays = assays,
    rowData = S4Vectors::DataFrame(Gene = genes, row.names = genes),
    colData = S4Vectors::DataFrame(cd, row.names = cols),
    metadata = list(scores = result$scores, settings = result$settings)
  )
}
