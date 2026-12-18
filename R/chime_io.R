# Getting a screen in, and getting the results out.

.chime_read_table <- function(file, what, sheet = 1) {
  if (!file.exists(file)) stop("No such file: ", file, call. = FALSE)
  ext <- tolower(tools::file_ext(file))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(readxl::read_excel(file, sheet = sheet), stringsAsFactors = FALSE)
  } else if (ext %in% c("txt", "tsv")) {
    utils::read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  }
}

# A file as bare text cells, with no row taken as a header.
.chime_read_cells <- function(file, sheet = 1) {
  ext <- tolower(tools::file_ext(file))
  if (ext %in% c("xlsx", "xls")) {
    d <- suppressMessages(readxl::read_excel(file, sheet = sheet, col_names = FALSE,
                                             col_types = "text", .name_repair = "minimal"))
  } else {
    sep <- if (ext %in% c("txt", "tsv")) "\t" else ","
    n <- max(utils::count.fields(file, sep = sep, quote = "\"", comment.char = ""), 1L, na.rm = TRUE)
    d <- utils::read.table(file, sep = sep, quote = "\"", comment.char = "", header = FALSE,
                           colClasses = "character", fill = TRUE, col.names = paste0("V", seq_len(n)))
  }
  m <- trimws(as.matrix(d))
  dimnames(m) <- NULL
  m[!is.na(m) & !nzchar(m)] <- NA
  m
}

# A layout drawn as the plate: find the column numbers and the row letters,
# and return one row per well. NULL when the cells are not a plate.
.chime_grid_wells <- function(m) {
  if (!length(m)) return(NULL)
  is_num <- matrix(grepl("^[0-9]+([.]0+)?$", m), nrow(m))
  num <- matrix(NA_integer_, nrow(m), ncol(m))
  num[is_num] <- as.integer(as.numeric(m[is_num]))
  for (i in seq_len(nrow(m) - 1L)) {
    for (j in which(num[i, ] %in% 1L)) {
      # the column numbers run 1, 2, 3, ...; the letters stand left of the 1
      run <- num[i, j:ncol(m)]
      n_col <- sum(cumprod(run %in% seq_along(run) & run == seq_along(run)), na.rm = TRUE)
      if (n_col < 2L || j < 2L) next
      below <- toupper(m[(i + 1L):nrow(m), j - 1L])
      want <- .chime_row_letters(52L)[seq_along(below)]
      n_row <- sum(cumprod(!is.na(below) & !is.na(want) & below == want), na.rm = TRUE)
      if (n_row < 2L) next
      body <- m[i + seq_len(n_row), j - 1L + seq_len(n_col), drop = FALSE]
      return(.chime_grid_long(body))
    }
  }
  # no headings: only a block that is exactly a plate can be placed
  if (any(vapply(.chime_plate_formats[5:7], function(f) all(dim(m) == f), logical(1)))) {
    return(.chime_grid_long(m))
  }
  NULL
}

.chime_grid_long <- function(body) {
  data.frame(
    Well = sprintf("%s%02d", rep(.chime_row_letters(nrow(body)), times = ncol(body)),
                   rep(seq_len(ncol(body)), each = nrow(body))),
    Gene = as.vector(body), stringsAsFactors = FALSE)
}

# Well types from the names in a plate-shaped layout.
.chime_type_from_name <- function(gene, types = NULL) {
  g <- tolower(gene)
  out <- rep("Mutant", length(gene))
  out[grepl("^(wt|wild[ -]?type|control)($|[^a-z0-9])", g)] <- "WT_Control"
  out[grepl("^blank", g)] <- "Blank"
  out[grepl("^empty", g)] <- "Empty"
  if (length(types)) {
    if (is.null(names(types)) || any(!nzchar(names(types)))) {
      stop("`types` must be named, like c(MyStrain = \"Reference\")", call. = FALSE)
    }
    unknown <- setdiff(names(types), gene)
    if (length(unknown)) {
      stop("`types` names something that is not in the layout: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
    hit <- gene %in% names(types)
    out[hit] <- unname(types[gene[hit]])
  }
  out
}

#' Read a plate layout
#'
#' A layout says what is in each well: which strain, and whether the well is
#' a library member, a control or a blank. One layout describes every plate
#' that was filled from the same source plate. It can be an Excel sheet drawn
#' like the plate, or a list with one line per well.
#'
#' @param file An Excel file (`.xlsx`, `.xls`), a tab-delimited `.txt` or
#'   `.tsv` file, or a `.csv` file, in either shape described below.
#' @param format Plate format (6, 12, 24, 48, 96, 384 or 1536) the layout
#'   must fit. `NULL` (default) takes the smallest standard format that holds
#'   every well in the file.
#' @param sheet Sheet of an Excel file, by number or name.
#' @param types For a plate-shaped layout, the type of wells whose name does
#'   not say it, as a named vector: `c(MyMarker = "Reference")`.
#' @param inplate_controls Optional regular expression. Wells whose name
#'   matches it are marked `Is_Inplate_Control` (see [chime_conventions]).
#'   `NULL` (default) marks none; most screens have no such wells.
#' @return A data frame with `Well` (zero-padded), `Row`, `Col`, `Gene`,
#'   `Type` and `Is_Inplate_Control`, with the plate format in the `"format"`
#'   attribute.
#' @section Shape 1, the plate:
#' Row letters down the side, column numbers across the top, and the name of
#' the strain in each cell:
#'
#' ```
#'       1      2     3     4
#' A  Blank    WT  g001  g002
#' B   g023  g024  g025  g026
#' ```
#'
#' The corner cell may hold anything, and empty rows or columns around the
#' plate do not matter. A sheet with no letters and numbers is accepted if it
#' is exactly 8 x 12, 16 x 24 or 32 x 48 cells. If a sheet holds several
#' plates, the first is read.
#'
#' The well type comes from the name, in upper or lower case: `Blank...` is
#' `"Blank"`; `WT`, `Wild type` or `Control`, alone or followed by a
#' separator (`WT_2`), is `"WT_Control"`; `Empty` or an empty cell is
#' `"Empty"`; anything else is `"Mutant"`. Use `types` where that is wrong. A
#' number in brackets after a name, as in `g001 (87)`, is dropped.
#'
#' @section Shape 2, the list:
#' Columns `Well`, `Gene` and `Type`, and optionally `Is_Inplate_Control`:
#'
#' ```
#' Well	Gene	Type
#' A01	Blank	Blank
#' A02	WT	WT_Control
#' A03	g001	Mutant
#' ```
#'
#' `Type` must be one of the well types in [chime_conventions]: `"Mutant"`,
#' `"WT_Control"`, `"Reference"`, `"Blank"` or `"Empty"`.
#'
#' @details
#' A layout with no blank well is accepted with a warning, because blank
#' correction then has nothing to subtract.
#' @seealso [chime_manifest()], [chime_ingest_plates()]
#' @examples
#' # the Excel layout that comes with the package, drawn like the plate
#' f <- system.file("extdata", "layout.xlsx", package = "CGExplorer")
#' layout <- chime_read_layout(f)
#' head(layout)
#' table(layout$Type)
#'
#' # the same layout as a list, in a text file
#' f <- system.file("extdata", "layout.txt", package = "CGExplorer")
#' cat(readLines(f, n = 5), sep = "\n")
#' identical(chime_read_layout(f), layout)
#' @export
chime_read_layout <- function(file, format = NULL, sheet = 1, types = NULL,
                              inplate_controls = NULL) {
  if (!file.exists(file)) stop("No such file: ", file, call. = FALSE)
  cells <- .chime_read_cells(file, sheet)
  is_list <- nrow(cells) > 0L && any(c("Well", "Gene", "Type") %in% cells[1L, ])
  if (is_list) {
    if (length(types)) {
      stop("`types` is for plate-shaped layouts; this file has its own Type column", call. = FALSE)
    }
    lay <- .chime_read_table(file, "a layout", sheet = sheet)
    .chime_need(lay, c("Well", "Gene", "Type"), "the layout")
  } else {
    lay <- .chime_grid_wells(cells)
    if (is.null(lay)) {
      stop("No layout found in ", basename(file), ". It needs either the columns Well, Gene and ",
           "Type, or the plate itself with row letters and column numbers.", call. = FALSE)
    }
    lay$Gene <- trimws(sub("\\s*\\([0-9]+\\)$", "", lay$Gene))
    lay$Gene[is.na(lay$Gene)] <- "Empty"
    lay$Type <- .chime_type_from_name(lay$Gene, types)
  }
  if (!is.null(inplate_controls)) {
    lay$Is_Inplate_Control <- grepl(inplate_controls, lay$Gene)
  }
  lay$Well <- .chime_pad_well(lay$Well)
  if (anyDuplicated(lay$Well)) {
    dup <- unique(lay$Well[duplicated(lay$Well)])
    stop("The layout names the same well more than once: ",
         paste(utils::head(dup, 5), collapse = ", "), call. = FALSE)
  }
  lay$Row <- sub("[0-9]+$", "", lay$Well)
  lay$Col <- as.integer(sub("^[A-Z]+", "", lay$Well))
  if (any(is.na(lay$Col)) || any(!nzchar(lay$Row))) {
    stop("Some wells are not named like A01: ",
         paste(utils::head(lay$Well[is.na(lay$Col)], 5), collapse = ", "), call. = FALSE)
  }
  ok_types <- c("Mutant", "WT_Control", "Reference", "Blank", "Empty")
  bad <- setdiff(unique(lay$Type), ok_types)
  if (length(bad)) {
    stop("Not a well type: ", paste(bad, collapse = ", "), ". Use one of ",
         paste(ok_types, collapse = ", "), call. = FALSE)
  }
  if (!"Is_Inplate_Control" %in% names(lay)) lay$Is_Inplate_Control <- FALSE
  lay$Is_Inplate_Control <- lay$Is_Inplate_Control %in% TRUE
  if (!any(lay$Type == "Blank")) {
    warning("The layout has no blank well, so there is nothing to blank-correct against.",
            call. = FALSE)
  }
  dims <- .chime_plate_dims(lay$Row, lay$Col)
  n_format <- unname(dims[["n_rows"]] * dims[["n_cols"]])
  if (!is.null(format)) {
    format <- as.integer(format)
    if (!format %in% vapply(.chime_plate_formats, prod, numeric(1))) {
      stop("Not a plate format: ", format, call. = FALSE)
    }
    if (n_format > format) {
      stop("The layout names wells outside a ", format, "-well plate", call. = FALSE)
    }
    n_format <- format
  }
  lay <- lay[order(lay$Col), ][order(lay$Row[order(lay$Col)]), , drop = FALSE]
  lay <- lay[c("Well", "Row", "Col", "Gene", "Type", "Is_Inplate_Control")]
  rownames(lay) <- NULL
  attr(lay, "format") <- n_format
  lay
}

#' Describe the plates of a run
#'
#' A manifest is the bridge between the files a plate reader wrote and the
#' experiment they came from: one row per plate, saying where its readings
#' are and what the plate was.
#'
#' @param ... Columns, each as long as the number of plates, or a single data
#'   frame holding them.
#' @param file A tab-delimited `.txt` or `.tsv` file, a `.csv` file or an
#'   `.xlsx` file to read the manifest from, instead of `...`.
#' @return A validated manifest data frame, ready for
#'   [chime_ingest_plates()].
#' @details
#' The file has one line per plate. As tab-delimited text, with the required
#' columns only:
#'
#' ```
#' Plate_ID	Batch_ID	Media	Drug	Bio_Rep	Growth_File	Growth_Slot
#' Ctrl_1	Rep1	MediumA	Untreated	1	reads_rep1.txt	S1L1
#' DrugA_1	Rep1	MediumA	DrugA	1	reads_rep1.txt	S1L2
#' ```
#'
#' `Growth_File` is the plate reader's export and `Growth_Slot` the plate's
#' name inside it (see [chime_read_tecan()]).
#'
#' Required: `Plate_ID`, `Batch_ID`, `Media`, `Drug`, `Bio_Rep`,
#' `Growth_File` and `Growth_Slot`. Optional, and filled with `NA` when
#' absent: `Start_Date`, `Tech_Rep`, `Status_Flags`, `PostSwap_Slot`,
#' `Swap_Cycle`, `Stain_File` and `Stain_Slot`.
#'
#' Every medium needs at least one plate whose `Drug` is the control label
#' (see [chime_options()]), because a treatment is only ever measured against
#' an untreated plate of the same medium; a manifest without one is accepted
#' with a warning, since the missing plates may be in another batch.
#' @seealso [chime_read_layout()], [chime_ingest_plates()]
#' @examples
#' # the manifest file that comes with the package
#' f <- system.file("extdata", "manifest.txt", package = "CGExplorer")
#' cat(readLines(f), sep = "\n")
#' chime_manifest(file = f)
#'
#' # or from columns
#' chime_manifest(Plate_ID = c("P1", "P2"), Batch_ID = "B1",
#'                Media = "MediumA", Drug = c("Untreated", "DrugA"), Bio_Rep = 1,
#'                Growth_File = "run1.txt", Growth_Slot = c("S1L1", "S1L2"))
#' @export
chime_manifest <- function(..., file = NULL) {
  if (!is.null(file)) {
    m <- .chime_read_table(file, "a manifest")
  } else {
    args <- list(...)
    if (length(args) == 1L && is.data.frame(args[[1L]])) {
      m <- as.data.frame(args[[1L]], stringsAsFactors = FALSE)
    } else {
      if (!length(args)) stop("Give the manifest's columns, a data frame, or a file", call. = FALSE)
      m <- as.data.frame(args, stringsAsFactors = FALSE)
    }
  }
  req <- c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep", "Growth_File", "Growth_Slot")
  .chime_need(m, req, "the manifest")
  opt <- c(Start_Date = NA_character_, Tech_Rep = NA_integer_, Status_Flags = NA_character_,
           PostSwap_Slot = NA_character_, Swap_Cycle = NA_integer_,
           Stain_File = NA_character_, Stain_Slot = NA_character_)
  for (n in names(opt)) if (!n %in% names(m)) m[[n]] <- opt[[n]]
  m$Plate_ID <- as.character(m$Plate_ID)
  if (anyDuplicated(m$Plate_ID)) {
    stop("The manifest names the same plate twice: ",
         paste(unique(m$Plate_ID[duplicated(m$Plate_ID)]), collapse = ", "), call. = FALSE)
  }
  # a date cell in a spreadsheet arrives as a date-time
  if (inherits(m$Start_Date, c("POSIXt", "Date"))) m$Start_Date <- format(m$Start_Date, "%Y-%m-%d")
  m$Bio_Rep <- as.integer(m$Bio_Rep)
  m$Tech_Rep <- as.integer(m$Tech_Rep)
  ctrl <- chime_options()$control_label
  no_ctrl <- setdiff(unique(m$Media), unique(m$Media[m$Drug %in% ctrl]))
  if (length(no_ctrl)) {
    warning("No untreated control plate for: ", paste(no_ctrl, collapse = ", "),
            ". Nothing in that medium can be scored until one is there.", call. = FALSE)
  }
  m <- m[c(req, names(opt))]
  rownames(m) <- NULL
  m
}

#' Write a result to files
#'
#' Writes what a scoring run produced, as plain files a colleague can open
#' without R: the scores, the hits, the plates used, the settings the run
#' used and its notes.
#'
#' @param result A result from [chime_score()], [chime_score_quick()] or
#'   [chime_score_zscore()].
#' @param dir Directory to write into; created if it is not there.
#' @param prefix Start of every file name. Defaults to the method and the
#'   endpoint.
#' @param formats Which files to write: any of `"csv"` and `"rds"`.
#' @return The paths written, invisibly.
#' @details
#' `settings.txt` records the engine's settings, the package version and when
#' the run happened, so a result found later can be traced back to the run
#' that made it. [chime_result_code()] turns the same settings back into the
#' R code that reproduces it.
#' @seealso [chime_result_code()], [chime_compare_results()]
#' @examples
#' res <- chime_score_quick(chime_example_dataset())
#' chime_export(res, tempfile("run"))
#' @export
chime_export <- function(result, dir, prefix = NULL, formats = c("csv", "rds")) {
  if (!inherits(result, c("chime_result", "chime_quick_result", "chime_zscore_result"))) {
    stop("Not a scoring result", call. = FALSE)
  }
  formats <- match.arg(formats, c("csv", "rds"), several.ok = TRUE)
  if (is.null(prefix)) {
    method <- gsub("[^A-Za-z0-9]+", "_", tolower(result$settings$method %||% "chime"))
    prefix <- paste0(method, "_", tolower(result$settings$endpoint))
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  written <- character()
  put <- function(x, name) {
    if ("csv" %in% formats && is.data.frame(x)) {
      p <- file.path(dir, paste0(prefix, "_", name, ".csv"))
      utils::write.csv(x, p, row.names = FALSE)
      written <<- c(written, p)
    }
  }
  put(result$scores, "scores")
  put(chime_hits(result), "hits")
  put(result$plates, "plates")
  if (!is.null(result$plate_weights) && nrow(result$plate_weights)) {
    put(result$plate_weights, "plate_weights")
  }
  if (is.data.frame(result$spatial) && nrow(result$spatial)) put(result$spatial, "spatial")

  p <- file.path(dir, paste0(prefix, "_settings.txt"))
  writeLines(c(
    sprintf("method        %s", result$settings$method %||% "CHIME"),
    sprintf("endpoint      %s", result$settings$endpoint),
    sprintf("run at        %s", format(result$meta$run_at)),
    sprintf("plates        %d", result$meta$n_plates %||% nrow(result$plates)),
    sprintf("CGExplorer    %s", result$meta$package_version %||% NA),
    "",
    "settings",
    vapply(names(result$settings), function(n) {
      v <- result$settings[[n]]
      sprintf("  %-22s %s", n, paste(format(v), collapse = ", "))
    }, character(1)),
    if (length(result$notes)) c("", "notes", paste("  -", result$notes))
  ), p)
  written <- c(written, p)

  if ("rds" %in% formats) {
    p <- file.path(dir, paste0(prefix, "_result.rds"))
    saveRDS(result, p)
    written <- c(written, p)
  }
  invisible(written)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
