# The public CHIME scoring verb, and the plate z-score method.

# Long table in the shape the engine expects, from a dataset and a selection.
.chime_model_table <- function(ds, plate_ids, endpoint, exclude_flagged, notes = character()) {
  ep <- chime_endpoints(ds, plate_ids)
  if (exclude_flagged) {
    n_fl <- sum(!ep$QC_OK)
    if (n_fl) notes <- c(notes, sprintf("Left out %d flagged well(s).", n_fl))
    ep <- ep[ep$QC_OK, , drop = FALSE]
  }
  ep <- ep[ep$Type %in% c("Mutant", "WT_Control", "Reference") & !ep$Is_Inplate_Control, , drop = FALSE]
  if (endpoint == "Biofilm_Growth_Adjusted" && !endpoint %in% names(ep)) {
    ep <- chime_decouple_biofilm(ep)
  }
  ep$Value <- ep[[endpoint]]
  ep <- ep[is.finite(ep$Value), , drop = FALSE]
  ep$Plate <- ep$Plate_ID
  ep$Batch <- ep$Batch_ID
  ep$Column <- ep$Col
  # The engine matches a treated plate to the controls of its own batch and
  # replicate; a missing replicate would leave that match undefined.
  rep_val <- suppressWarnings(as.integer(ep$Bio_Rep))
  rep_val[is.na(rep_val)] <- 1L
  ep$Replicate <- rep_val
  list(table = ep, notes = notes)
}

#' Score a screen with CHIME
#'
#' CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
#' Bayes. It asks, for every strain and every treatment, whether the strain
#' responds differently from the rest of the library, and answers with an
#' effect size in log2 units, a moderated t-statistic and a q-value.
#'
#' @param ds A [chime_dataset()].
#' @param selection A [chime_selection][chime_select()], plate IDs, or `NULL`
#'   for every plate.
#' @param endpoint Well endpoint to score, such as `"Growth_AUC"` (default) or
#'   `"Biofilm_Growth_Adjusted"`. See [chime_conventions].
#' @param preset Engine settings: a name passed to [chime_preset()], or a list
#'   from it.
#' @param control_label Label of the untreated control plates.
#' @param exclude_flagged Leave out wells carrying a QC flag (default `TRUE`).
#' @param exclude_failed_plates Leave out plates that failed plate QC
#'   (default `TRUE`).
#' @param min_score Smallest `abs(Score)` to call a hit. The published engine
#'   calls hits on the q-value alone, so this is 0 by default.
#' @param ... Engine settings to override, by name; see [chime_preset()].
#' @details
#' The steps, in order:
#' 1. Wells are taken from [chime_endpoints()], with flagged wells, failed
#'    plates, blanks and in-plate controls left out.
#' 2. Each well is centred on its plate's mutant median, on the log2 scale.
#'    A score therefore says how a strain responds **relative to the rest of
#'    the library**, and the library-wide effect of the treatment cancels.
#' 3. Each treated plate is tested for a spatial artifact
#'    ([chime_spatial_diagnostic()]). A flagged plate is detrended with a
#'    robust surface, the surface's degrees of freedom are charged to the
#'    fit's residual df, and that contrast is held to a raised null floor, so
#'    a detrended plate cannot buy significance with the correction.
#' 4. Wells of one strain on one plate are summarised by their median.
#' 5. Plates are weighted: a plate whose residual MAD is more than
#'    `gate_mad_ratio` times the median is down-weighted; clean plates keep
#'    weight 1 exactly.
#' 6. A linear model per strain, blocked on batch, fitted with limma and
#'    moderated with empirical Bayes, gives the treated-minus-control
#'    contrast; q-values are Benjamini-Hochberg within each medium and
#'    treatment.
#'
#' Media are scored one at a time, because a strain's response to a treatment
#' is only comparable within one medium.
#' @return An object of class `chime_result`: a list with `scores` (one row
#'   per medium, treatment and strain), `plate_weights`, `spatial` (the
#'   diagnostic's verdict on each treated plate), `plates`, `notes`,
#'   `settings`, `check` and `meta`. `Score` is the effect size in log2 units,
#'   negative for a strain more sensitive to the treatment than the library.
#' @seealso [chime_preset()], [chime_hits()], [chime_score_quick()] for a
#'   faster method, [plot_chime_volcano()]
#' @examples
#' ds <- chime_simulate(n_screens = 3, n_reads = 12, seed = 1)
#' res <- chime_score(ds)
#' res
#' head(chime_hits(res))
#' @export
chime_score <- function(ds, selection = NULL, endpoint = "Growth_AUC",
                        preset = "benchmark",
                        control_label = chime_options()$control_label,
                        exclude_flagged = TRUE, exclude_failed_plates = TRUE,
                        min_score = 0, ...) {
  .chime_check_dataset(ds)
  endpoint <- match.arg(endpoint, names(.chime_endpoint_labels))
  set <- if (is.list(preset)) {
    extra <- list(...)
    if (length(extra)) preset[names(extra)] <- extra
    preset
  } else {
    chime_preset(preset, ...)
  }
  t_start <- Sys.time()

  pid <- .chime_plate_ids(ds, selection)
  check <- chime_check_selection(ds, pid, control_label = control_label)
  notes <- character()

  p <- ds$plates[ds$plates$Plate_ID %in% pid, , drop = FALSE]
  needs <- if (endpoint %in% c("Biofilm_Stain_OD", "Biofilm_Growth_Adjusted")) "Has_Stain" else "Has_Growth"
  drop_no <- p$Plate_ID[!p[[needs]]]
  if (length(drop_no)) {
    notes <- c(notes, sprintf("Left out (no %s reads): %s",
                              if (needs == "Has_Stain") "stain" else "growth",
                              paste(drop_no, collapse = ", ")))
  }
  p <- p[p[[needs]], , drop = FALSE]
  if (exclude_failed_plates && any(!p$QC_Passed)) {
    notes <- c(notes, sprintf("Left out (failed plate QC): %s",
                              paste(p$Plate_ID[!p$QC_Passed], collapse = ", ")))
    p <- p[p$QC_Passed, , drop = FALSE]
  }
  if (!nrow(p)) stop("No plates left to score", call. = FALSE)

  mt <- .chime_model_table(ds, p$Plate_ID, endpoint, exclude_flagged, notes)
  tab <- mt$table
  notes <- mt$notes

  args <- set[intersect(names(set), names(formals(.chime_score_table)))]
  score_frames <- list()
  weight_frames <- list()
  spatial_frames <- list()
  profile_frames <- list()

  for (md in sort(unique(p$Media))) {
    pm <- p[p$Media %in% md, , drop = FALSE]
    if (!any(pm$Drug %in% control_label)) {
      notes <- c(notes, sprintf("%s: no control plates, not scored.", md))
      next
    }
    if (!length(setdiff(unique(pm$Drug), control_label))) {
      notes <- c(notes, sprintf("%s: no treated plates, not scored.", md))
      next
    }
    sub <- tab[tab$Plate_ID %in% pm$Plate_ID, , drop = FALSE]
    if (!nrow(sub)) next
    fit <- do.call(.chime_score_table, c(list(df = sub, metric = "Value",
                                              control_drug = control_label), args))
    if (nrow(fit$scores)) {
      fit$scores$Media <- md
      score_frames[[length(score_frames) + 1L]] <- fit$scores
    } else {
      notes <- c(notes, sprintf("%s: no strain had enough replicates to score.", md))
    }
    if (nrow(fit$plate_weights)) {
      fit$plate_weights$Media <- md
      weight_frames[[length(weight_frames) + 1L]] <- fit$plate_weights
    }
    if (is.data.frame(fit$spatial) && nrow(fit$spatial)) {
      fit$spatial$Media <- md
      spatial_frames[[length(spatial_frames) + 1L]] <- fit$spatial
    }
    if (nrow(fit$profiles)) {
      pr <- fit$profiles
      pr$Media <- md
      profile_frames[[length(profile_frames) + 1L]] <- pr
    }
  }

  profiles <- if (length(profile_frames)) do.call(rbind, profile_frames) else
    data.frame(Gene = character(0), Drug = character(0), Batch = character(0),
               Plate = character(0), y_norm = numeric(0), y_raw = numeric(0),
               Media = character(0), stringsAsFactors = FALSE)
  if (nrow(profiles)) {
    profiles <- data.frame(Plate_ID = profiles$Plate, Gene = profiles$Gene,
                           Norm = profiles$y_norm, Raw_Log2 = profiles$y_raw,
                           stringsAsFactors = FALSE)
    profiles <- merge(profiles, p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep")],
                      by = "Plate_ID")
    rownames(profiles) <- NULL
  }

  cols <- c("Media", "Drug", "Gene", "Type", "Score", "SE", "t", "P_Value", "Q_Value",
            "CI_Low", "CI_High", "N_Control", "N_Treated",
            "S2", "S2_Post", "DF_Residual", "Spatial_Plates_Detrended")
  if (length(score_frames)) {
    s <- do.call(rbind, score_frames)
    scores <- data.frame(Media = s$Media, Drug = s$Drug, Gene = s$Gene, Type = "Mutant",
                         Score = s$effect_size, SE = s$se, t = s$score,
                         P_Value = s$p_value, Q_Value = s$q_value, S2 = s$s2,
                         S2_Post = s$s2_post, DF_Residual = s$df_residual,
                         Spatial_Plates_Detrended = s$Spatial_Plates_Detrended,
                         stringsAsFactors = FALSE)
    # A confidence interval on the same scale as the score, from the
    # moderated standard error and the fit's residual degrees of freedom.
    tcrit <- stats::qt(0.975, pmax(scores$DF_Residual, 1))
    scores$CI_Low <- scores$Score - tcrit * scores$SE
    scores$CI_High <- scores$Score + tcrit * scores$SE
    # How many plates of each role actually carried this strain.
    if (nrow(profiles)) {
      role <- ifelse(profiles$Drug %in% control_label, "control", "treated")
      key <- paste(profiles$Media, profiles$Gene)
      n_ctrl <- tapply(role == "control", key, sum)
      skey <- paste(scores$Media, scores$Gene)
      scores$N_Control <- as.integer(n_ctrl[skey])
      n_trt <- tapply(paste(profiles$Media, profiles$Drug, profiles$Gene),
                      paste(profiles$Media, profiles$Drug, profiles$Gene), length)
      scores$N_Treated <- as.integer(n_trt[paste(scores$Media, scores$Drug, scores$Gene)])
    } else {
      scores$N_Control <- NA_integer_
      scores$N_Treated <- NA_integer_
    }
  } else {
    scores <- stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
  }
  scores$Endpoint <- rep(endpoint, nrow(scores))
  scores$Hit <- !is.na(scores$Q_Value) & scores$Q_Value < set$fdr_alpha &
    abs(scores$Score) >= min_score
  scores$Direction <- ifelse(scores$Score < 0, "sensitive", "resistant")
  scores <- scores[order(scores$Media, scores$Drug, scores$P_Value), , drop = FALSE]
  rownames(scores) <- NULL

  p$Role <- ifelse(p$Drug %in% control_label, "control", "treated")
  weights <- if (length(weight_frames)) do.call(rbind, weight_frames) else
    data.frame(Media = character(0), Drug = character(0), Plate = character(0),
               Plate_Weight = numeric(0), stringsAsFactors = FALSE)
  rownames(weights) <- NULL
  spatial <- if (length(spatial_frames)) dplyr::bind_rows(spatial_frames) else data.frame()
  n_down <- sum(weights$Plate_Weight < 1)
  if (n_down) notes <- c(notes, sprintf("%d plate(s) down-weighted for noise.", n_down))
  n_sp <- if (nrow(spatial)) nrow(spatial) else 0L
  if (n_sp) notes <- c(notes, sprintf("%d plate(s) detrended for a spatial artifact.", n_sp))

  settings <- c(list(method = "CHIME", endpoint = endpoint, control_label = control_label,
                     exclude_flagged = exclude_flagged,
                     exclude_failed_plates = exclude_failed_plates,
                     min_score = min_score, q_alpha = set$fdr_alpha), set)
  structure(list(
    scores = scores, profiles = profiles, plate_weights = weights, spatial = spatial,
    plates = p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep", "Role")],
    notes = notes, settings = settings, check = check,
    meta = list(method = "CHIME", selection = .chime_selection_name(selection),
                selection_plates = pid, dataset = ds$meta$name, run_at = t_start,
                seconds = as.numeric(difftime(Sys.time(), t_start, units = "secs")),
                n_plates = nrow(p), package_version = .chime_pkg_version())
  ), class = c("chime_result", "chime_quick_result"))
}

.chime_selection_name <- function(selection) {
  if (inherits(selection, "chime_selection")) selection$name else "selection"
}

.chime_pkg_version <- function() {
  v <- tryCatch(as.character(utils::packageVersion("CGExplorer")), error = function(e) NA_character_)
  v
}

#' @export
print.chime_result <- function(x, ...) {
  cat(sprintf("<chime_result> %s on %s\n", x$settings$preset, x$settings$endpoint))
  cat(sprintf("  %d plates, %d strain scores, %d hit(s) at q < %s\n",
              x$meta$n_plates, nrow(x$scores), sum(x$scores$Hit),
              format(x$settings$fdr_alpha)))
  if (nrow(x$plate_weights)) {
    nd <- sum(x$plate_weights$Plate_Weight < 1)
    cat(sprintf("  plate weights: %d of %d below 1\n", nd, nrow(x$plate_weights)))
  }
  if (is.data.frame(x$spatial) && nrow(x$spatial)) {
    cat(sprintf("  spatial artifact on %d plate(s): %s\n", nrow(x$spatial),
                paste(utils::head(x$spatial$Plate, 4), collapse = ", ")))
  }
  for (n in x$notes) cat("  note:", n, "\n")
  invisible(x)
}

#' Score a screen with plate z-scores
#'
#' The method chemogenomic screens were scored with before CHIME, kept so
#' that a result can be compared with the older literature and with a
#' laboratory's own historical analyses.
#'
#' Each well is turned into a z-score against its own plate's mutant wells,
#' using the median and the MAD, so one badly behaved well cannot move the
#' reference. A strain's z-scores are then averaged over the treated plates
#' and over the control plates, and the score is the difference.
#'
#' There is no model, no moderation and no sharing of information between
#' strains, so there is no p-value either: a hit is called on the size of the
#' difference alone. That is the method's weakness, and the reason
#' [chime_score()] exists; it is also why the two disagree most on strains
#' with few replicates.
#'
#' @inheritParams chime_score
#' @param min_score Smallest `abs(Score)`, in z units, to call a hit.
#' @return An object of class `chime_zscore_result`, with the same shape as
#'   the other scoring verbs: `scores`, `profiles`, `plates`, `notes`,
#'   `settings`, `check` and `meta`. `Q_Value` is `NA`, because the method
#'   does not produce one.
#' @seealso [chime_score()], [chime_score_quick()]
#' @examples
#' ds <- chime_simulate(n_screens = 2, n_reads = 10, seed = 1)
#' chime_score_zscore(ds)
#' @export
chime_score_zscore <- function(ds, selection = NULL, endpoint = "Growth_AUC",
                               control_label = chime_options()$control_label,
                               exclude_flagged = TRUE, exclude_failed_plates = TRUE,
                               min_score = 2) {
  .chime_check_dataset(ds)
  endpoint <- match.arg(endpoint, names(.chime_endpoint_labels))
  t_start <- Sys.time()
  pid <- .chime_plate_ids(ds, selection)
  check <- chime_check_selection(ds, pid, control_label = control_label)
  notes <- character()

  p <- ds$plates[ds$plates$Plate_ID %in% pid, , drop = FALSE]
  needs <- if (endpoint %in% c("Biofilm_Stain_OD", "Biofilm_Growth_Adjusted")) "Has_Stain" else "Has_Growth"
  p <- p[p[[needs]], , drop = FALSE]
  if (exclude_failed_plates && any(!p$QC_Passed)) {
    notes <- c(notes, sprintf("Left out (failed plate QC): %s",
                              paste(p$Plate_ID[!p$QC_Passed], collapse = ", ")))
    p <- p[p$QC_Passed, , drop = FALSE]
  }
  if (!nrow(p)) stop("No plates left to score", call. = FALSE)

  mt <- .chime_model_table(ds, p$Plate_ID, endpoint, exclude_flagged, notes)
  ep <- mt$table
  notes <- mt$notes
  ep <- ep[ep$Type == "Mutant", , drop = FALSE]
  if (!nrow(ep)) stop("No mutant wells left to score", call. = FALSE)

  ep$y <- log2(pmax(ep$Value, 1e-4))
  ctr <- tapply(ep$y, ep$Plate_ID, stats::median, na.rm = TRUE)
  sdv <- tapply(ep$y, ep$Plate_ID, function(v) stats::mad(v, na.rm = TRUE))
  bad <- names(sdv)[!is.finite(sdv) | sdv <= 0]
  if (length(bad)) {
    notes <- c(notes, sprintf("Left out (no spread among mutants): %s", paste(bad, collapse = ", ")))
    ep <- ep[!ep$Plate_ID %in% bad, , drop = FALSE]
    p <- p[!p$Plate_ID %in% bad, , drop = FALSE]
  }
  ep$Z <- (ep$y - ctr[ep$Plate_ID]) / sdv[ep$Plate_ID]
  prof <- stats::aggregate(Z ~ Plate_ID + Gene, data = ep, FUN = stats::median)
  prof <- merge(prof, p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep")], by = "Plate_ID")

  res <- list()
  for (md in sort(unique(p$Media))) {
    pm <- p[p$Media %in% md, , drop = FALSE]
    ctrl <- pm$Plate_ID[pm$Drug %in% control_label]
    if (!length(ctrl)) { notes <- c(notes, sprintf("%s: no control plates, not scored.", md)); next }
    for (dr in sort(setdiff(unique(pm$Drug), control_label))) {
      trt <- pm$Plate_ID[pm$Drug %in% dr]
      a <- prof[prof$Plate_ID %in% ctrl, c("Gene", "Z")]
      b <- prof[prof$Plate_ID %in% trt, c("Gene", "Z")]
      mc <- tapply(a$Z, a$Gene, mean)
      mt2 <- tapply(b$Z, b$Gene, mean)
      g <- intersect(names(mc), names(mt2))
      if (!length(g)) next
      res[[length(res) + 1L]] <- data.frame(
        Media = md, Drug = dr, Gene = g, Type = "Mutant",
        Score = unname(mt2[g] - mc[g]), SE = NA_real_, t = NA_real_,
        P_Value = NA_real_, Q_Value = NA_real_,
        Mean_Control = unname(mc[g]), Mean_Treated = unname(mt2[g]),
        N_Control = unname(tapply(a$Z, a$Gene, length)[g]),
        N_Treated = unname(tapply(b$Z, b$Gene, length)[g]),
        stringsAsFactors = FALSE)
    }
  }
  cols <- c("Media", "Drug", "Gene", "Type", "Score", "SE", "t", "P_Value", "Q_Value",
            "Mean_Control", "Mean_Treated", "N_Control", "N_Treated")
  scores <- if (length(res)) do.call(rbind, res) else
    stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
  scores$Endpoint <- rep(endpoint, nrow(scores))
  scores$Hit <- abs(scores$Score) >= min_score
  scores$Direction <- ifelse(scores$Score < 0, "sensitive", "resistant")
  scores <- scores[order(scores$Media, scores$Drug, -abs(scores$Score)), , drop = FALSE]
  rownames(scores) <- NULL

  p$Role <- ifelse(p$Drug %in% control_label, "control", "treated")
  structure(list(
    scores = scores, profiles = prof,
    plates = p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep", "Role")],
    notes = notes,
    settings = list(method = "plate z-score", endpoint = endpoint,
                    control_label = control_label, exclude_flagged = exclude_flagged,
                    exclude_failed_plates = exclude_failed_plates, min_score = min_score),
    check = check,
    meta = list(method = "plate z-score", selection = .chime_selection_name(selection),
                selection_plates = pid, dataset = ds$meta$name, run_at = t_start,
                n_plates = nrow(p), package_version = .chime_pkg_version())
  ), class = c("chime_zscore_result", "chime_quick_result"))
}

#' @export
print.chime_zscore_result <- function(x, ...) {
  cat(sprintf("<chime_zscore_result> plate z-score on %s\n", x$settings$endpoint))
  cat(sprintf("  %d plates, %d strain scores, %d at |z| >= %s\n",
              x$meta$n_plates, nrow(x$scores), sum(x$scores$Hit),
              format(x$settings$min_score)))
  for (n in x$notes) cat("  note:", n, "\n")
  invisible(x)
}
