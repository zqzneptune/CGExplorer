# CHIME ingest layer: Tecan 384-well parsing, manifest-driven plate assembly
# (slot remapping across a mid-run plate swap, final staining-cycle selection)
# and blank correction with endpoint extraction.
#
# Algorithm bodies are ported verbatim from the CHIME reference pipeline.
# Allowed differences: function names, an explicit `raw_dir` instead of a
# project-global root, a per-call parse cache, and the optional in-plate
# control column `Is_Inplate_Control` (off by default).

.chime_wells_384 <- function() {
  as.vector(t(outer(LETTERS[1:16], 1:24, function(r, c) sprintf("%s%02d", r, c))))
}

#' Read a Tecan 384-well absorbance export
#'
#' Parses every `Plate:` block of a Tecan plain-text export into long format.
#' Cycles are numbered per plate slot in file order, so appended staining reads
#' get the highest cycle numbers of their slot.
#'
#' @details
#' The export is plain text. Every read of every plate is one block: a title
#' line, a header with the plate's slot and the clock time, and the plate as
#' 16 lines of 24 tab-separated ODs, row A first (shortened here):
#'
#' ```
#' Results of Photometric1
#'
#' 	Plate: S1L1; Date: 2026/01/05; Time: 09:00:00 - Wavelength: 594
#'
#' 	0.107	0.100	0.117	...
#' 	0.106	0.103	0.101	...
#' 	...
#' ```
#'
#' @param path Path to the Tecan `.txt` export.
#' @return A data.frame with columns `Slot`, `Cycle`, `DateTime` (POSIXct, UTC),
#'   `Well` (e.g. `"A01"`), `Row`, `Col` and `OD`: one row per well and read.
#' @examples
#' f <- system.file("extdata", "reads_rep1.txt", package = "CGExplorer")
#' substr(readLines(f, n = 8), 1, 60)
#' od <- chime_read_tecan(f)
#' head(od)
#' table(od$Slot, od$Cycle)[, 1:4]
#' @export
chime_read_tecan <- function(path) {
  if (!file.exists(path)) stop("Raw file not found: ", path)
  .wells_rm <- .chime_wells_384()
  .rows_rm  <- rep(LETTERS[1:16], each = 24L)
  .cols_rm  <- rep(1:24, times = 16L)

  lines <- readLines(path, warn = FALSE)
  hdr_idx <- grep("Plate:", lines)
  n_blk <- length(hdr_idx)
  out_list <- vector("list", n_blk)
  slot_counts <- integer(0)

  for (k in seq_len(n_blk)) {
    i <- hdr_idx[k]
    h <- lines[i]
    sl <- sub(".*Plate:[[:space:]]*([^;]+);.*", "\\1", h)
    dt_str <- sub(".*Date:[[:space:]]*([^;]+);[[:space:]]*Time:[[:space:]]*([0-9:]+).*", "\\1 \\2", h)
    dt <- as.POSIXct(dt_str, format = "%Y/%m/%d %H:%M:%S", tz = "UTC")
    if (is.na(dt)) dt <- as.POSIXct(dt_str, format = "%m/%d/%Y %H:%M:%S", tz = "UTC")

    if (is.na(slot_counts[sl])) slot_counts[sl] <- 0L
    slot_counts[sl] <- slot_counts[sl] + 1L

    block <- lines[(i + 1L):min(i + 28L, length(lines))]
    block <- block[nzchar(trimws(block))]
    block <- block[seq_len(16L)]
    vals <- as.numeric(unlist(strsplit(trimws(block), "[[:space:]]+")))
    if (length(vals) != 384L) {
      stop(sprintf("Expected 384 values in %s block %d (slot %s), got %d", basename(path), k, sl, length(vals)))
    }
    out_list[[k]] <- data.frame(
      Slot = rep(sl, 384L),
      Cycle = rep(slot_counts[sl], 384L),
      DateTime = rep(dt, 384L),
      Well = .wells_rm,
      Row = .rows_rm,
      Col = .cols_rm,
      OD = vals,
      stringsAsFactors = FALSE
    )
  }
  dplyr::bind_rows(out_list)
}

#' Find the last growth cycle in a combined growth + staining export
#'
#' When staining reads are appended to the growth run in the same file, they
#' follow a pause of at least 3 h after cycle 20. The last such pause marks the
#' end of growth if no more than 6 reads follow it; otherwise (for example a
#' mid-run logging gap) all cycles are growth.
#'
#' @param slot_df Reads of one plate slot (from [chime_read_tecan()]) with
#'   columns `Cycle` and `DateTime`.
#' @return Integer: the last growth cycle.
#' @examples
#' # 24 hourly growth reads, then two stain reads after a pause of five hours
#' start <- as.POSIXct("2026-01-05 09:00:00", tz = "UTC")
#' reads <- data.frame(Cycle = 1:26, DateTime = start + 3600 * c(0:23, 28, 29))
#' chime_growth_cutoff_cycle(reads)
#' @export
chime_growth_cutoff_cycle <- function(slot_df) {
  cyc_dt <- slot_df %>%
    dplyr::distinct(Cycle, DateTime) %>%
    dplyr::arrange(Cycle)
  if (nrow(cyc_dt) <= 2L) return(max(cyc_dt$Cycle))
  dt_hr <- as.numeric(difftime(cyc_dt$DateTime[-1], cyc_dt$DateTime[-nrow(cyc_dt)], units = "hours"))
  # Staining cycles are appended at the end after a >= 3h gap past Cycle 20
  late_gaps <- which(dt_hr >= 3.0 & cyc_dt$Cycle[-1] >= 20L)
  if (length(late_gaps) > 0L) {
    # Take the LAST late gap (distinguishes mid-run logging glitch from final stain)
    last_gap <- utils::tail(late_gaps, 1L)
    # Only treat as staining cutoff if remaining cycles <= 6
    if ((nrow(cyc_dt) - last_gap) <= 6L) {
      return(cyc_dt$Cycle[last_gap])
    }
  }
  max(cyc_dt$Cycle)
}

#' Trapezoidal area under a growth curve
#'
#' @param t_hr Time in hours.
#' @param y Signal (e.g. blank-corrected OD).
#' @return The trapezoidal AUC over finite points sorted by time, or `NA` if
#'   fewer than two finite points remain.
#' @examples
#' chime_trapz_auc(c(0, 1, 2), c(0, 1, 1))
#' @export
chime_trapz_auc <- function(t_hr, y) {
  ok <- is.finite(t_hr) & is.finite(y)
  t_hr <- t_hr[ok]; y <- y[ok]
  if (length(t_hr) < 2L) return(NA_real_)
  ord <- order(t_hr)
  t_hr <- t_hr[ord]; y <- y[ord]
  sum(diff(t_hr) * (y[-1] + y[-length(y)]) / 2)
}

#' Assemble plates from Tecan exports using a plate manifest
#'
#' For each manifest row, reads the growth slot, stitches a mid-run plate swap
#' (reads before `Swap_Cycle` come from `Growth_Slot`, later reads from
#' `PostSwap_Slot`), trims appended staining reads from combined files with
#' [chime_growth_cutoff_cycle()], and takes the **final** staining cycle of
#' `Stain_Slot` as the biofilm stain read.
#'
#' @param manifest data.frame, one row per plate, with columns `Plate_ID`,
#'   `Batch_ID`, `Start_Date`, `Media`, `Drug`, `Bio_Rep`, `Tech_Rep`,
#'   `Status_Flags`, `Growth_File`, `Growth_Slot`, `PostSwap_Slot`,
#'   `Swap_Cycle`, `Stain_File` and `Stain_Slot`. File paths are relative to
#'   `raw_dir`. `Swap_Cycle`, `Stain_File` and `Stain_Slot` may be `NA`.
#' @param layout data.frame with `Well`, `Gene`, `Type` and, optionally,
#'   `Is_Inplate_Control` (see Details).
#' @param raw_dir Directory that the manifest file paths are relative to.
#' @param platform Value stored in the `Platform` column (e.g. reader name).
#' @details
#' **In-plate untreated controls are optional and off by default.** Some
#' layouts carry untreated control wells inside every plate; most screens do
#' not. If `layout` has a logical `Is_Inplate_Control` column, those wells are
#' carried through and later excluded from blank correction by
#' [chime_blank_correct()]. Without it, the column is added as `FALSE`.
#' @return A list with `kinetic_df` (one row per well and growth read, with
#'   `Time_Hr` from the plate's first read) and `stain_df` (`Plate_ID`, `Well`,
#'   `Biofilm_Stain_OD_Raw`, `Stain_Cycle_Used`).
#' @seealso [chime_conventions] for well types, in-plate controls and treatment labels.
#' @examples
#' dir <- system.file("extdata", package = "CGExplorer")
#' layout <- chime_read_layout(file.path(dir, "layout.xlsx"))
#' manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
#' raw <- chime_ingest_plates(manifest[1:2, ], layout, raw_dir = dir)
#' chime_dataset(raw$kinetic_df, raw$stain_df)
#' @export
chime_ingest_plates <- function(manifest, layout, raw_dir, platform = NA_character_) {
  pm <- as.data.frame(manifest, stringsAsFactors = FALSE)
  plat <- platform
  lay <- as.data.frame(layout, stringsAsFactors = FALSE)
  if (!"Is_Inplate_Control" %in% names(lay)) lay$Is_Inplate_Control <- FALSE
  lay <- lay[, c("Well", "Gene", "Type", "Is_Inplate_Control")]

  .cache <- new.env(parent = emptyenv())
  parse_tecan_384 <- function(rel_path) {
    if (is.na(rel_path) || !nzchar(rel_path)) return(NULL)
    if (exists(rel_path, envir = .cache, inherits = FALSE)) return(get(rel_path, envir = .cache, inherits = FALSE))
    df <- chime_read_tecan(file.path(raw_dir, rel_path))
    assign(rel_path, df, envir = .cache)
    df
  }
  detect_growth_cutoff_cycle <- chime_growth_cutoff_cycle

  kin_list <- vector("list", nrow(pm))
  st_list  <- vector("list", nrow(pm))

  for (r in seq_len(nrow(pm))) {
    row_m <- pm[r, ]
    g_raw <- parse_tecan_384(row_m$Growth_File)
    same_file <- !is.na(row_m$Stain_File) && nzchar(row_m$Stain_File) && (row_m$Stain_File == row_m$Growth_File)
    has_swap  <- !is.na(row_m$Swap_Cycle) && is.finite(as.numeric(row_m$Swap_Cycle))

    if (has_swap) {
      sw_c <- as.integer(row_m$Swap_Cycle)
      post_raw <- g_raw %>% dplyr::filter(Slot == row_m$PostSwap_Slot)
      max_g_c <- if (same_file) detect_growth_cutoff_cycle(post_raw) else max(post_raw$Cycle)
      g_pre  <- g_raw %>% dplyr::filter(Slot == row_m$Growth_Slot, Cycle < sw_c)
      g_post <- post_raw %>% dplyr::filter(Cycle >= sw_c, Cycle <= max_g_c)
      g_plate <- dplyr::bind_rows(g_pre, g_post)
    } else {
      g_slot <- g_raw %>% dplyr::filter(Slot == row_m$Growth_Slot)
      max_g_c <- if (same_file) detect_growth_cutoff_cycle(g_slot) else max(g_slot$Cycle)
      g_plate <- g_slot %>% dplyr::filter(Cycle <= max_g_c)
    }

    t0 <- min(g_plate$DateTime, na.rm = TRUE)
    g_plate <- g_plate %>%
      dplyr::mutate(
        Batch_ID = row_m$Batch_ID,
        Start_Date = row_m$Start_Date,
        Platform = plat,
        Media = row_m$Media,
        Drug = row_m$Drug,
        Bio_Rep = as.integer(row_m$Bio_Rep),
        Tech_Rep = as.integer(row_m$Tech_Rep),
        Plate_ID = row_m$Plate_ID,
        Status_Flags = row_m$Status_Flags,
        Time_Hr = as.numeric(difftime(DateTime, t0, units = "hours"))
      ) %>%
      dplyr::left_join(lay, by = "Well")
    kin_list[[r]] <- g_plate

    # Staining read (ALWAYS use final staining cycle: max Cycle / max DateTime)
    if (!is.na(row_m$Stain_File) && nzchar(row_m$Stain_File) && !is.na(row_m$Stain_Slot) && nzchar(row_m$Stain_Slot)) {
      s_raw <- parse_tecan_384(row_m$Stain_File) %>%
        dplyr::filter(Slot == row_m$Stain_Slot)
      final_c <- max(s_raw$Cycle, na.rm = TRUE)
      s_plate <- s_raw %>%
        dplyr::filter(Cycle == final_c) %>%
        dplyr::transmute(
          Plate_ID = row_m$Plate_ID,
          Well = Well,
          Biofilm_Stain_OD_Raw = OD,
          Stain_Cycle_Used = final_c
        )
      st_list[[r]] <- s_plate
    }
  }

  kinetic_df <- dplyr::bind_rows(kin_list)
  stain_df   <- if (length(Filter(Negate(is.null), st_list)) > 0L) {
    dplyr::bind_rows(st_list)
  } else {
    data.frame(Plate_ID = character(0), Well = character(0), Biofilm_Stain_OD_Raw = numeric(0), Stain_Cycle_Used = integer(0))
  }
  list(kinetic_df = kinetic_df, stain_df = stain_df)
}

# max(), min() and "the value at the first or last time" over readings that
# may all be missing: NA rather than -Inf and an empty-set warning.
.chime_max <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
.chime_min <- function(x) if (any(is.finite(x))) min(x, na.rm = TRUE) else NA_real_
.chime_at <- function(v, t, first = TRUE) {
  ok <- is.finite(t) & is.finite(v)
  if (!any(ok)) return(NA_real_)
  i <- which(ok)
  i[[if (first) which.min(t[ok]) else which.max(t[ok])]] -> j
  v[[j]]
}

#' Blank-correct growth and stain reads and extract well endpoints
#'
#' Subtracts the per-plate, per-cycle median of the clean `Blank` wells from
#' every growth read (floored at 0), subtracts the per-plate clean blank median
#' from the final stain read, and collapses each well to its endpoints
#' (`Growth_AUC`, `Growth_Max_OD`, `Growth_Delta_OD`, `Biofilm_Stain_OD`, ...).
#' Blank wells flagged `BLANK_CONTAM` by contamination QC are left out of the
#' blank medians.
#'
#' @param kinetic_df,stain_df Output of [chime_ingest_plates()].
#' @param phage_qc Optional contamination QC bundle with a `well_table` holding
#'   `Plate_ID`, `Well` and `Phage_QC_Status`. `NULL` uses every blank well.
#' @details In-plate untreated control wells (`Is_Inplate_Control == TRUE`,
#'   optional and off by default) are never used as blanks.
#' @return A list with `kinetic_df` (adds `Blank_Med_OD`, `OD_BlankSub`) and
#'   `endpoint_df` (one row per plate and well).
#' @seealso [chime_conventions]
#' @examples
#' dir <- system.file("extdata", package = "CGExplorer")
#' layout <- chime_read_layout(file.path(dir, "layout.xlsx"))
#' manifest <- chime_manifest(file = file.path(dir, "manifest.txt"))
#' raw <- chime_ingest_plates(manifest[1:2, ], layout, raw_dir = dir)
#' corrected <- chime_blank_correct(raw$kinetic_df, raw$stain_df)
#' head(corrected$endpoint_df[c("Plate_ID", "Well", "Gene", "Growth_AUC", "Biofilm_Stain_OD")])
#' @export
chime_blank_correct <- function(kinetic_df, stain_df, phage_qc = NULL) {
  if (!"Is_Inplate_Control" %in% names(kinetic_df)) kinetic_df$Is_Inplate_Control <- FALSE
  # Identify contaminated Blank wells to exclude from blank subtraction
  bad_blanks <- if (!is.null(phage_qc)) {
    phage_qc$well_table %>%
      dplyr::filter(Phage_QC_Status == "BLANK_CONTAM") %>%
      dplyr::select(Plate_ID, Well) %>%
      dplyr::mutate(.bad_blank = TRUE)
  } else {
    data.frame(Plate_ID = character(0), Well = character(0), .bad_blank = logical(0))
  }

  # Compute per-plate, per-cycle clean blank medians
  kin_blank <- kinetic_df %>%
    dplyr::filter(Type == "Blank", !Is_Inplate_Control) %>%
    dplyr::left_join(bad_blanks, by = c("Plate_ID", "Well")) %>%
    dplyr::filter(is.na(.bad_blank)) %>%
    dplyr::group_by(Plate_ID, Cycle) %>%
    dplyr::summarise(Blank_Med_OD = stats::median(OD, na.rm = TRUE), .groups = "drop")

  kinetic_df <- kinetic_df %>%
    dplyr::left_join(kin_blank, by = c("Plate_ID", "Cycle")) %>%
    dplyr::mutate(OD_BlankSub = pmax(OD - Blank_Med_OD, 0))

  # Compute clean stain blank medians per plate
  stain_blank <- kinetic_df %>%
    dplyr::distinct(Plate_ID, Well, Type, Is_Inplate_Control) %>%
    dplyr::inner_join(stain_df, by = c("Plate_ID", "Well")) %>%
    dplyr::filter(Type == "Blank", !Is_Inplate_Control) %>%
    dplyr::left_join(bad_blanks, by = c("Plate_ID", "Well")) %>%
    dplyr::filter(is.na(.bad_blank)) %>%
    dplyr::group_by(Plate_ID) %>%
    dplyr::summarise(Blank_Med_Stain = stats::median(Biofilm_Stain_OD_Raw, na.rm = TRUE), .groups = "drop")

  # Collapse to Plate_ID x Well endpoint table
  endpoint_df <- kinetic_df %>%
    dplyr::group_by(
      Batch_ID, Start_Date, Platform, Media, Drug, Bio_Rep, Tech_Rep,
      Plate_ID, Status_Flags, Well, Row, Col, Gene, Type, Is_Inplate_Control
    ) %>%
    dplyr::summarise(
      N_Growth_Cycles = dplyr::n(),
      # A well with no usable reading has no endpoints: say so with NA rather
      # than letting max() of nothing return -Inf.
      Growth_Duration_Hr = .chime_max(Time_Hr) - .chime_min(Time_Hr),
      Growth_Start_OD = .chime_at(OD_BlankSub, Time_Hr, first = TRUE),
      Growth_Max_OD = .chime_max(OD_BlankSub),
      Growth_Max_OD_Raw = .chime_max(OD),
      Growth_End_OD = .chime_at(OD_BlankSub, Time_Hr, first = FALSE),
      Growth_Delta_OD = .chime_max(OD_BlankSub) - .chime_at(OD_BlankSub, Time_Hr, first = TRUE),
      Growth_AUC = chime_trapz_auc(Time_Hr, OD_BlankSub),
      .groups = "drop"
    ) %>%
    dplyr::left_join(stain_df, by = c("Plate_ID", "Well")) %>%
    dplyr::left_join(stain_blank, by = "Plate_ID") %>%
    dplyr::mutate(
      Biofilm_Stain_OD = ifelse(is.finite(Biofilm_Stain_OD_Raw), pmax(Biofilm_Stain_OD_Raw - Blank_Med_Stain, 0), NA_real_),
      Is_Edge = .chime_edge_flag(Plate_ID, Row, Col),
      Is_Not_Growing = ifelse(Growth_Delta_OD < 0.02, "Y", "N"),
      # Compatibility aliases used by the downstream CHIME modules
      Batch = Batch_ID,
      Screen = Batch_ID,
      Plate = Plate_ID,
      Replicate = Tech_Rep
    )
  list(kinetic_df = kinetic_df, endpoint_df = endpoint_df)
}

utils::globalVariables(c(
  "Slot", "Cycle", "DateTime", "Well", "OD", "Plate_ID", "Type", "Is_Inplate_Control",
  ".bad_blank", "Blank_Med_OD", "OD_BlankSub", "Biofilm_Stain_OD_Raw", "Blank_Med_Stain",
  "Time_Hr", "Growth_Delta_OD", "Batch_ID", "Start_Date", "Platform", "Media", "Drug",
  "Bio_Rep", "Tech_Rep", "Status_Flags", "Row", "Col", "Gene", "Phage_QC_Status"
))
