# Quality control: look at the wells, flag the ones that
# cannot be believed, then judge the plate.

#' Flag wells that cannot be believed
#'
#' Looks at every well's growth and reports the ones whose behaviour
#' contradicts what the well is supposed to be: a blank that grew, a
#' wild-type control that did not, a library well with no growth at all.
#'
#' Flagging does not delete anything. The flags travel with the dataset, the
#' scoring verbs leave flagged wells out by default, and
#' [plot_chime_plate_map()] marks them, so a decision made here stays visible
#' and can be undone.
#'
#' @param ds A [chime_dataset()].
#' @param blank_growth A blank well that gains more than this much OD is
#'   flagged as contaminated (default 0.05).
#' @param min_growth A control or library well that gains less than this much
#'   OD is flagged as not growing (default 0.02).
#' @param max_od A well whose highest raw reading is at least this is flagged
#'   as off the top of the detector's range. `NULL` (default) does not check.
#' @param flag_library Flag library wells that did not grow (default `TRUE`).
#'   A mutant that cannot grow in a medium is a result, not a fault, so turn
#'   this off when the screen is about such strains.
#' @return A data frame with `Plate_ID`, `Well`, `Gene`, `Type`,
#'   `Growth_Delta_OD`, `Growth_Max_OD_Raw` and `QC_Flag`, one row per well.
#'   Wells that pass are flagged `"OK"`.
#' @seealso [chime_apply_flags()] to put the flags on the dataset,
#'   [chime_plate_qc()] for the plate's verdict
#' @examples
#' ds <- chime_simulate(n_screens = 1, n_reads = 10, seed = 3,
#'                      artifacts = chime_artifacts(blank_contamination = 0.4))
#' fl <- chime_flag_wells(ds)
#' table(fl$QC_Flag)
#' @export
chime_flag_wells <- function(ds, blank_growth = 0.05, min_growth = 0.02, max_od = NULL,
                             flag_library = TRUE) {
  .chime_check_dataset(ds)
  ep <- chime_endpoints(ds)
  flag <- rep("OK", nrow(ep))
  blank <- ep$Type == "Blank"
  wt <- ep$Type %in% c("WT_Control", "Reference")
  mut <- ep$Type == "Mutant" & !ep$Is_Inplate_Control
  flag[blank & ep$Growth_Delta_OD > blank_growth] <- "Blank well grew"
  flag[wt & ep$Growth_Delta_OD < min_growth] <- "Control did not grow"
  if (isTRUE(flag_library)) flag[mut & ep$Growth_Delta_OD < min_growth] <- "No growth"
  if (!is.null(max_od)) {
    over <- is.finite(ep$Growth_Max_OD_Raw) & ep$Growth_Max_OD_Raw >= max_od
    flag[over] <- "Above the detector range"
  }
  out <- data.frame(Plate_ID = ep$Plate_ID, Well = ep$Well, Gene = ep$Gene, Type = ep$Type,
                    Growth_Delta_OD = ep$Growth_Delta_OD,
                    Growth_Max_OD_Raw = ep$Growth_Max_OD_Raw,
                    QC_Flag = flag, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' Put well flags on a dataset
#'
#' @param ds A [chime_dataset()].
#' @param flags A data frame with `Plate_ID`, `Well` and `QC_Flag`, as
#'   [chime_flag_wells()] returns, or `NULL` to compute them with the
#'   defaults.
#' @param keep_existing Keep flags the dataset already carries for wells the
#'   new table calls `"OK"` (default `FALSE`, so the new table decides).
#' @return The dataset, with `well_flags` replaced and each plate's
#'   `N_Flagged` brought up to date.
#' @examples
#' ds <- chime_apply_flags(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
#' sum(ds$plates$N_Flagged)
#' @export
chime_apply_flags <- function(ds, flags = NULL, keep_existing = FALSE) {
  .chime_check_dataset(ds)
  if (is.null(flags)) flags <- chime_flag_wells(ds)
  f <- as.data.frame(flags, stringsAsFactors = FALSE)
  .chime_need(f, c("Plate_ID", "Well", "QC_Flag"), "flags")
  f <- f[c("Plate_ID", "Well", "QC_Flag")]
  f$Well <- .chime_pad_well(f$Well)
  if (isTRUE(keep_existing) && nrow(ds$well_flags)) {
    old <- ds$well_flags[!.chime_flag_ok(ds$well_flags$QC_Flag), , drop = FALSE]
    key_new <- paste(f$Plate_ID, f$Well)
    ok_new <- .chime_flag_ok(f$QC_Flag)
    keep <- old[paste(old$Plate_ID, old$Well) %in% key_new[ok_new], , drop = FALSE]
    if (nrow(keep)) {
      f <- f[!paste(f$Plate_ID, f$Well) %in% paste(keep$Plate_ID, keep$Well), , drop = FALSE]
      f <- rbind(f, keep[c("Plate_ID", "Well", "QC_Flag")])
    }
  }
  unknown <- !paste(f$Plate_ID, f$Well) %in% paste(ds$wells$Plate_ID, ds$wells$Well)
  if (any(unknown)) {
    stop(sum(unknown), " flagged well(s) are not in the dataset", call. = FALSE)
  }
  ds$well_flags <- f[order(f$Plate_ID, f$Well), , drop = FALSE]
  rownames(ds$well_flags) <- NULL
  ds$plates$N_Flagged <- as.integer(table(factor(
    ds$well_flags$Plate_ID[!.chime_flag_ok(ds$well_flags$QC_Flag)],
    levels = ds$plates$Plate_ID)))
  ds
}

#' Judge each plate
#'
#' A plate fails when its controls say the plate itself cannot be trusted:
#' every blank well grew, which means the medium was contaminated, or no
#' wild-type control grew, which means nothing on the plate grew for a reason
#' that has nothing to do with the strains.
#'
#' Individual bad wells do not fail a plate; they are flagged instead, by
#' [chime_flag_wells()]. The verdict is deliberately this blunt: it is about
#' whether the plate can be read at all.
#'
#' @param ds A [chime_dataset()].
#' @param blank_growth,min_growth Thresholds, as in [chime_flag_wells()].
#' @return A data frame with one row per plate: `Plate_ID`, `Batch_ID`,
#'   `Media`, `Drug`, the number of wells of each control type and how many
#'   misbehaved, `N_Flagged`, `QC_Passed` and `QC_Reason`.
#' @seealso [chime_apply_plate_qc()] to put the verdicts on the dataset
#' @examples
#' chime_plate_qc(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
#' @export
chime_plate_qc <- function(ds, blank_growth = 0.05, min_growth = 0.02) {
  .chime_check_dataset(ds)
  ep <- chime_endpoints(ds)
  ep <- ep[!ep$Is_Inplate_Control, , drop = FALSE]
  rows <- lapply(ds$plates$Plate_ID, function(pid) {
    e <- ep[ep$Plate_ID == pid, , drop = FALSE]
    bl <- e[e$Type == "Blank", , drop = FALSE]
    wt <- e[e$Type %in% c("WT_Control", "Reference"), , drop = FALSE]
    bl_grew <- sum(bl$Growth_Delta_OD > blank_growth, na.rm = TRUE)
    wt_flat <- sum(wt$Growth_Delta_OD < min_growth, na.rm = TRUE)
    all_bl <- nrow(bl) > 0 && bl_grew == nrow(bl)
    all_wt <- nrow(wt) > 0 && wt_flat == nrow(wt)
    reasons <- c(if (all_bl) "every blank well grew", if (all_wt) "no control well grew")
    p <- ds$plates[ds$plates$Plate_ID == pid, ]
    data.frame(Plate_ID = pid, Batch_ID = p$Batch_ID, Media = p$Media, Drug = p$Drug,
               N_Blank = nrow(bl), N_Blank_Grew = bl_grew,
               N_Control = nrow(wt), N_Control_Flat = wt_flat,
               N_Flagged = p$N_Flagged,
               QC_Passed = !(all_bl || all_wt),
               QC_Reason = if (length(reasons)) paste(reasons, collapse = "; ") else "met the automated criteria",
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Put plate verdicts on a dataset
#'
#' @param ds A [chime_dataset()].
#' @param verdicts A data frame from [chime_plate_qc()], or `NULL` to compute
#'   it with the defaults.
#' @return The dataset, with `QC_Passed` and `QC_Reason` set on every plate.
#' @examples
#' ds <- chime_apply_plate_qc(chime_simulate(n_screens = 1, n_reads = 8, seed = 3))
#' table(ds$plates$QC_Passed)
#' @export
chime_apply_plate_qc <- function(ds, verdicts = NULL) {
  .chime_check_dataset(ds)
  if (is.null(verdicts)) verdicts <- chime_plate_qc(ds)
  v <- as.data.frame(verdicts, stringsAsFactors = FALSE)
  .chime_need(v, c("Plate_ID", "QC_Passed"), "verdicts")
  i <- match(ds$plates$Plate_ID, v$Plate_ID)
  ds$plates$QC_Passed <- ifelse(is.na(i), ds$plates$QC_Passed, v$QC_Passed[i])
  if ("QC_Reason" %in% names(v)) {
    ds$plates$QC_Reason <- ifelse(is.na(i), ds$plates$QC_Reason, v$QC_Reason[i])
  }
  ds
}

.chime_running_median <- function(x, window) {
  h <- window %/% 2L
  vapply(seq_along(x), function(i) stats::median(x[max(1L, i - h):min(length(x), i + h)]), numeric(1))
}

#' Detector-range diagnostic
#'
#' Reports whether a strain's readings sit in the range where a treatment
#' effect can be measured at all. A strain that already reads near the top of
#' the detector's range cannot show that a treatment made it grow more, and a
#' strain that barely reads cannot show that one made it grow less; in both
#' cases the contrast is compressed by the instrument rather than by biology.
#'
#' This changes no score, p-value or ranking. It answers a question the
#' scoring cannot: whether a flat result means no effect or no room to see
#' one.
#'
#' The baseline-matched contrast subtracts a running median of the contrast
#' taken over strains of similar untreated reading, measured in the *other*
#' screens, so the correction cannot use the same wells it corrects.
#'
#' @param data A long data frame, one row per well.
#' @param value_col Column driving the treatment contrast.
#' @param read_col Column holding the raw reading checked against the
#'   detector's range; defaults to `value_col`.
#' @param strain_col,plate_col,screen_col,drug_col Column names.
#' @param untreated Label of the untreated plates.
#' @param ceiling_od,floor_od Top and bottom of the range worth believing.
#' @param window Number of strains in the running median.
#' @return A list of three data frames: `strain` (one row per treatment and
#'   strain), `dependence` (how strongly the contrast tracks the untreated
#'   reading, in sample and out of fold) and `plate`.
#' @examples
#' ds <- chime_simulate(n_screens = 2, n_reads = 8, seed = 5)
#' e <- chime_endpoints(ds)
#' e <- e[e$Type == "Mutant", ]
#' qc <- chime_detector_qc(e, value_col = "Growth_AUC", read_col = "Growth_Max_OD_Raw",
#'                         plate_col = "Plate_ID", screen_col = "Batch_ID",
#'                         untreated = chime_options()$control_label, ceiling_od = 1.2)
#' table(qc$strain$Diagnostic_Status)
#' @export
chime_detector_qc <- function(data, value_col, read_col = value_col, strain_col = "Gene",
                              plate_col = "Plate", screen_col = "Screen", drug_col = "Drug",
                              untreated = chime_options()$control_label,
                              ceiling_od = 3.0, floor_od = 0.1, window = 41L) {
  need <- c(value_col, read_col, strain_col, plate_col, screen_col, drug_col)
  missing <- setdiff(need, names(data))
  if (length(missing)) stop("Missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  wells <- data.frame(strain = as.character(data[[strain_col]]),
                      plate = as.character(data[[plate_col]]),
                      screen = as.character(data[[screen_col]]),
                      drug = as.character(data[[drug_col]]),
                      value = as.numeric(data[[value_col]]),
                      read = as.numeric(data[[read_col]]), stringsAsFactors = FALSE)
  wells <- wells[is.finite(wells$value) & is.finite(wells$read), ]
  if (!untreated %in% wells$drug) {
    stop("No untreated rows labelled ", untreated, call. = FALSE)
  }

  plate <- do.call(rbind, lapply(split(wells, wells$plate), function(p) {
    data.frame(Plate = p$plate[1], Screen = p$screen[1], Drug = p$drug[1], N_Reads = nrow(p),
               Median_Read_OD = stats::median(p$read),
               Fraction_Above_Ceiling = mean(p$read > ceiling_od),
               Fraction_Below_Floor = mean(p$read < floor_od),
               Ceiling_OD = ceiling_od, Floor_OD = floor_od)
  }))
  rownames(plate) <- NULL

  # One value per strain and plate, then plate-median centring on log2.
  key <- paste(wells$strain, wells$plate, sep = "\r")
  cells <- wells[!duplicated(key), c("strain", "plate", "screen", "drug")]
  cells$value <- as.numeric(tapply(wells$value, key, stats::median)[key[!duplicated(key)]])
  cells$y <- log2(pmax(cells$value, 1e-3))
  cells$y <- cells$y - stats::ave(cells$y, cells$plate, FUN = stats::median)

  base_wells <- wells[wells$drug == untreated, ]
  baseline_of <- function(w) tapply(w$read, w$strain, stats::median)
  base_all <- baseline_of(base_wells)
  pct <- 100 * (rank(base_all, ties.method = "min") - 1) / max(1, length(base_all) - 1)
  frac_above <- tapply(base_wells$read > ceiling_od, base_wells$strain, mean)
  frac_below <- tapply(base_wells$read < floor_od, base_wells$strain, mean)

  strain_rows <- list()
  dep_rows <- list()
  for (dr in sort(setdiff(unique(cells$drug), untreated))) {
    screens <- sort(unique(cells$screen[cells$drug == dr]))
    per_screen <- do.call(rbind, lapply(screens, function(s) {
      x <- cells[cells$screen == s & cells$drug %in% c(untreated, dr), ]
      m <- tapply(x$y, list(x$strain, x$drug), mean)
      if (!all(c(untreated, dr) %in% colnames(m))) return(NULL)
      out <- data.frame(strain = rownames(m), screen = s, contrast = unname(m[, dr] - m[, untreated]))
      out <- out[is.finite(out$contrast), ]
      other <- base_wells[base_wells$screen != s, ]
      out$other_od <- if (nrow(other)) unname(baseline_of(other)[out$strain]) else NA_real_
      out$matched <- NA_real_
      ok <- which(is.finite(out$other_od))
      if (length(ok)) {
        o <- ok[order(out$other_od[ok], out$strain[ok])]
        out$matched[o] <- out$contrast[o] - .chime_running_median(out$contrast[o], window)
      }
      out
    }))
    if (is.null(per_screen)) next

    contrast <- tapply(per_screen$contrast, per_screen$strain, mean)
    matched <- tapply(per_screen$matched, per_screen$strain, mean, na.rm = TRUE)
    g <- names(contrast)
    treated <- wells[wells$drug == dr, ]
    treated_above <- tapply(treated$read > ceiling_od, treated$strain, mean)
    flag <- unname(frac_above[g] >= 0.5)
    status <- ifelse(flag, "High_baseline_ceiling_risk",
                     ifelse(unname(base_all[g]) < floor_od, "Low_baseline_floor_watch", "Linear_range"))
    strain_rows[[dr]] <- data.frame(
      Drug = dr, Strain = g, Median_Baseline_OD = unname(base_all[g]),
      Baseline_Percentile = unname(pct[g]),
      Fraction_Untreated_Above_Ceiling = unname(frac_above[g]),
      Fraction_Treated_Above_Ceiling = unname(treated_above[g]),
      Fraction_Untreated_Below_Floor = unname(frac_below[g]),
      Raw_Contrast = unname(contrast), Baseline_Matched_Contrast = unname(matched[g]),
      Ceiling_Risk_Flag = flag, Diagnostic_Status = status, row.names = NULL)

    rho <- function(a, b) {
      ok <- is.finite(a) & is.finite(b)
      if (sum(ok) < 3L) NA_real_ else stats::cor(a[ok], b[ok], method = "spearman")
    }
    dep_rows[[dr]] <- rbind(
      data.frame(Drug = dr, Screen = "all", Type = "in_sample",
                 Spearman_Contrast_Baseline = rho(unname(contrast), unname(base_all[g])),
                 N_Strains = length(g)),
      do.call(rbind, lapply(screens, function(s) {
        x <- per_screen[per_screen$screen == s, ]
        data.frame(Drug = dr, Screen = s, Type = "out_of_fold",
                   Spearman_Contrast_Baseline = rho(x$contrast, x$other_od),
                   N_Strains = sum(is.finite(x$other_od)))
      })))
  }
  bind <- function(x) {
    out <- do.call(rbind, x)
    rownames(out) <- NULL
    out
  }
  list(strain = bind(strain_rows), dependence = bind(dep_rows), plate = plate)
}
