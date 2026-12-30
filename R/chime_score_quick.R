# Quick scoring (D-19): a fast, transparent method for trying out selections.
# It is not CHIME. It shares the CHIME preprocessing (chime_blank_correct) and
# replaces the CHIME engine with per-strain moderated t-tests (limma).

# The endpoint names come from the shared vocabulary (R/chime_endpoints.R).

#' Quick chemogenomic scoring
#'
#' Scores every strain of a selection for each medium and treatment against
#' the untreated control plates of the same medium. It is meant for trying
#' out plate selections quickly; CHIME scoring is the full method.
#'
#' @param ds A [chime_dataset()], or a `SummarizedExperiment` of well
#'   endpoints in the shape [chime_to_se()] describes.
#' @param selection A [chime_selection][chime_select()], plate IDs, or `NULL`
#'   for all plates.
#' @param endpoint Well endpoint to score: `"Growth_AUC"` (default),
#'   `"Growth_Max_OD"`, `"Growth_Delta_OD"` or `"Biofilm_Stain_OD"`.
#' @param control_label Label of the untreated control plates.
#' @param exclude_flagged If `TRUE` (default), wells with a QC flag other than
#'   `"OK"` are left out.
#' @param exclude_failed_plates If `TRUE` (default), plates that failed plate
#'   QC are left out.
#' @param adjust_batch If `TRUE` (default), batch is added to the model as a
#'   covariate wherever it can be estimated (some batches hold both treated
#'   and control plates, and residual degrees of freedom remain).
#' @param pseudo Pseudocount, as a fraction of the plate's library median,
#'   added before taking logs (default 0.05).
#' @param q_alpha,min_score A library strain is a hit when its q-value is below
#'   `q_alpha` (default 0.05) and `abs(Score)` is at least `min_score`
#'   (default 0.5, i.e. a 1.4-fold change).
#' @details
#' Steps:
#' 1. Blank correction and well endpoints with [chime_blank_correct()].
#' 2. Blanks, empty wells and in-plate control wells are dropped; flagged
#'    wells and failed plates too, by default.
#' 3. Each well is normalised to its plate:
#'    \eqn{\log_2((x + c) / (m + c))}, where \eqn{m} is the median of the
#'    plate's library wells and \eqn{c = } `pseudo` \eqn{\times m}. This removes
#'    the overall effect of the treatment on growth, so scores measure how a
#'    strain responds **relative to the rest of the library**.
#' 4. Wells of the same strain on one plate are summarised by their median.
#' 5. For each medium and treatment, a linear model per strain compares
#'    treated with untreated plates (limma, empirical-Bayes moderated t-test,
#'    robust). `Score` is the difference in normalised log2 values: negative
#'    means the strain is more sensitive to the treatment than the library,
#'    positive more resistant.
#' 6. q-values are Benjamini-Hochberg within each medium and treatment, over
#'    library strains only. Wild-type and reference strains are scored for comparison
#'    but never called hits.
#' @return An object of class `chime_quick_result`: a list with `scores` (one
#'   row per medium, treatment and strain), `profiles` (normalised strain ×
#'   plate values used in the models), `plates` (plates used, with their role),
#'   `notes`, `settings`, `check` (the [chime_check_selection()] result) and
#'   `meta`.
#' @seealso [chime_hits()], [plot_chime_volcano()]
#' @examples
#' ds <- chime_example_dataset()
#' res <- chime_score_quick(ds)
#' res
#' chime_hits(res)
#' @export
chime_score_quick <- function(ds, selection = NULL, endpoint = "Growth_AUC",
                              control_label = chime_options()$control_label,
                              exclude_flagged = TRUE, exclude_failed_plates = TRUE,
                              adjust_batch = TRUE, pseudo = 0.05, q_alpha = 0.05, min_score = 0.5) {
  ds <- .chime_as_dataset(ds)
  endpoint <- match.arg(endpoint, .chime_quick_endpoints)
  t_start <- Sys.time()
  pid <- .chime_plate_ids(ds, selection)
  sel_name <- .chime_selection_name(selection)
  check <- chime_check_selection(ds, pid, control_label = control_label)
  notes <- character()

  p <- ds$plates[ds$plates$Plate_ID %in% pid, , drop = FALSE]
  drop_ng <- p$Plate_ID[!p$Has_Growth]
  if (length(drop_ng)) notes <- c(notes, sprintf("Left out (no growth reads): %s", paste(drop_ng, collapse = ", ")))
  p <- p[p$Has_Growth, , drop = FALSE]
  if (exclude_failed_plates && any(!p$QC_Passed)) {
    notes <- c(notes, sprintf("Left out (failed plate QC): %s", paste(p$Plate_ID[!p$QC_Passed], collapse = ", ")))
    p <- p[p$QC_Passed, , drop = FALSE]
  }
  if (!nrow(p)) stop("No plates left to score", call. = FALSE)

  ep <- chime_endpoints(ds, p$Plate_ID)
  if (exclude_flagged) {
    nfl <- sum(!ep$QC_OK)
    if (nfl) notes <- c(notes, sprintf("Left out %d flagged well(s).", nfl))
    ep <- ep[ep$QC_OK, , drop = FALSE]
  }
  ep <- ep[ep$Type %in% c("Mutant", "WT_Control", "Reference") & !ep$Is_Inplate_Control, , drop = FALSE]
  ep$Value <- ep[[endpoint]]
  ep <- ep[is.finite(ep$Value), , drop = FALSE]
  if (!nrow(ep)) stop("No well has a value for ", endpoint, call. = FALSE)

  # plate normalisation
  med <- tapply(ep$Value[ep$Type == "Mutant"], ep$Plate_ID[ep$Type == "Mutant"], stats::median)
  bad <- names(med)[!is.finite(med) | med <= 0]
  no_mut <- setdiff(p$Plate_ID, names(med))
  if (length(c(bad, no_mut))) {
    notes <- c(notes, sprintf("Left out (no library signal for %s): %s", endpoint, paste(c(bad, no_mut), collapse = ", ")))
    ep <- ep[!ep$Plate_ID %in% c(bad, no_mut), , drop = FALSE]
    p <- p[!p$Plate_ID %in% c(bad, no_mut), , drop = FALSE]
  }
  m <- med[ep$Plate_ID]
  ep$Norm <- log2((ep$Value + pseudo * m) / (m + pseudo * m))
  prof <- stats::aggregate(Norm ~ Plate_ID + Gene + Type, data = ep, FUN = stats::median)
  prof <- merge(prof, p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep")], by = "Plate_ID")

  res <- list()
  for (md in sort(unique(p$Media))) {
    pm <- p[p$Media %in% md, , drop = FALSE]
    ctrl <- pm$Plate_ID[pm$Drug %in% control_label]
    for (dr in sort(setdiff(unique(pm$Drug), control_label))) {
      trt <- pm$Plate_ID[pm$Drug %in% dr]
      if (!length(ctrl)) { notes <- c(notes, sprintf("%s / %s: no control plates, not scored.", md, dr)); next }
      fit <- .chime_quick_fit(prof, ctrl, trt, pm, adjust_batch)
      if (is.null(fit$table)) { notes <- c(notes, sprintf("%s / %s: %s", md, dr, fit$note)); next }
      if (length(fit$note)) notes <- c(notes, sprintf("%s / %s: %s", md, dr, fit$note))
      tb <- fit$table
      tb$Media <- md; tb$Drug <- dr
      res[[length(res) + 1L]] <- tb
    }
  }
  cols <- c("Media", "Drug", "Gene", "Type", "Score", "SE", "CI_Low", "CI_High", "t", "P_Value",
            "Q_Value", "Mean_Control", "Mean_Treated", "N_Control", "N_Treated", "Batch_Adjusted")
  scores <- if (length(res)) do.call(rbind, res) else
    stats::setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
  scores <- scores[cols]
  scores$Endpoint <- rep(endpoint, nrow(scores))
  scores$Hit <- scores$Type == "Mutant" & !is.na(scores$Q_Value) & scores$Q_Value < q_alpha & abs(scores$Score) >= min_score
  scores$Direction <- ifelse(scores$Score < 0, "sensitive", "resistant")
  scores <- scores[order(scores$Media, scores$Drug, scores$P_Value), , drop = FALSE]
  rownames(scores) <- NULL

  p$Role <- ifelse(p$Drug %in% control_label, "control", "treated")
  settings <- list(endpoint = endpoint, control_label = control_label, exclude_flagged = exclude_flagged,
                   exclude_failed_plates = exclude_failed_plates, adjust_batch = adjust_batch,
                   pseudo = pseudo, q_alpha = q_alpha, min_score = min_score)
  structure(list(
    scores = scores, profiles = prof,
    plates = p[c("Plate_ID", "Batch_ID", "Media", "Drug", "Bio_Rep", "Role")],
    notes = notes, settings = settings, check = check,
    meta = list(method = "quick", selection = sel_name, selection_plates = pid,
                dataset = ds$meta$name, created = format(t_start, "%Y-%m-%d %H:%M:%S %Z"),
                seconds = round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1),
                package_version = as.character(utils::packageVersion("CGExplorer")),
                limma_version = as.character(utils::packageVersion("limma")))
  ), class = "chime_quick_result")
}

.chime_quick_fit <- function(prof, ctrl, trt, pm, adjust_batch) {
  use <- c(ctrl, trt)
  d <- prof[prof$Plate_ID %in% use, , drop = FALSE]
  genes <- unique(d[c("Gene", "Type")])
  M <- matrix(NA_real_, nrow(genes), length(use), dimnames = list(genes$Gene, use))
  M[cbind(match(d$Gene, genes$Gene), match(d$Plate_ID, use))] <- d$Norm
  group <- factor(ifelse(use %in% trt, "Treated", "Control"), levels = c("Control", "Treated"))
  batch <- factor(pm$Batch_ID[match(use, pm$Plate_ID)])
  design <- stats::model.matrix(~ group)
  adjusted <- FALSE
  note <- NULL
  if (adjust_batch && nlevels(batch) > 1) {
    d2 <- stats::model.matrix(~ group + batch)
    if (qr(d2)$rank == ncol(d2) && nrow(d2) - ncol(d2) >= 1) {
      design <- d2; adjusted <- TRUE
    } else {
      note <- "batch not estimable alongside treatment; fitted without batch."
    }
  }
  if (nrow(design) - ncol(design) < 1) {
    return(list(table = NULL, note = sprintf("%d control + %d treated plate(s): no residual degrees of freedom, not scored.", length(ctrl), length(trt))))
  }
  nc <- rowSums(!is.na(M[, group == "Control", drop = FALSE]))
  nt <- rowSums(!is.na(M[, group == "Treated", drop = FALSE]))
  ok <- nc >= 1 & nt >= 1 & (nc + nt) > ncol(design)
  if (!any(ok)) return(list(table = NULL, note = "no strain measured on both treated and control plates."))
  Mk <- M[ok, , drop = FALSE]
  partial <- 0L
  fit <- withCallingHandlers(limma::lmFit(Mk, design), warning = function(w) {
    if (grepl("Partial NA coefficients", conditionMessage(w))) {
      partial <<- as.integer(sub(".*for ([0-9]+) probe.*", "\\1", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  })
  if (partial > 0L) {
    note <- c(note, sprintf("%d strain(s) are missing from some batches, so their batch terms could not all be estimated.", partial))
  }
  fit <- limma::eBayes(fit, robust = TRUE)
  tt <- limma::topTable(fit, coef = "groupTreated", number = Inf, sort.by = "none", confint = TRUE)
  se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, "groupTreated"]
  g <- genes[ok, , drop = FALSE]
  out <- data.frame(
    Gene = g$Gene, Type = g$Type, Score = tt$logFC, SE = unname(se), CI_Low = tt$CI.L, CI_High = tt$CI.R,
    t = tt$t, P_Value = tt$P.Value, Q_Value = NA_real_,
    Mean_Control = rowMeans(Mk[, group == "Control", drop = FALSE], na.rm = TRUE),
    Mean_Treated = rowMeans(Mk[, group == "Treated", drop = FALSE], na.rm = TRUE),
    N_Control = nc[ok], N_Treated = nt[ok], Batch_Adjusted = adjusted,
    stringsAsFactors = FALSE
  )
  mu <- out$Type == "Mutant"
  out$Q_Value[mu] <- stats::p.adjust(out$P_Value[mu], method = "BH")
  list(table = out, note = note)
}

#' Well endpoints of a dataset
#'
#' Blank-corrects the selected plates with [chime_blank_correct()] and adds the
#' per-well QC flag of the dataset.
#'
#' @param ds A [chime_dataset()].
#' @param plates Plate IDs or a [chime_selection][chime_select()]; `NULL` for all.
#' @return The `endpoint_df` of [chime_blank_correct()] with two more columns:
#'   `QC_Flag` (`"OK"` when not flagged) and `QC_OK`.
#' @examples
#' ds <- chime_example_dataset()
#' ep <- chime_endpoints(ds, plates = "P3")
#' head(ep[c("Plate_ID", "Well", "Gene", "Growth_AUC", "QC_Flag")])
#' table(ep$QC_Flag)
#' @export
chime_endpoints <- function(ds, plates = NULL) {
  pid <- .chime_plate_ids(ds, plates)
  pid <- intersect(pid, ds$plates$Plate_ID[ds$plates$Has_Growth])
  if (!length(pid)) stop("None of the plates has growth reads", call. = FALSE)
  if (!is.null(ds$endpoints)) {      # from a SummarizedExperiment: no reads
    ep <- ds$endpoints[ds$endpoints$Plate_ID %in% pid, , drop = FALSE]
    return(.chime_add_flags(ep, ds$well_flags))
  }
  kin <- chime_kinetic_df(ds, pid)
  st <- ds$stain[ds$stain$Plate_ID %in% pid, , drop = FALSE]
  ep <- as.data.frame(chime_blank_correct(kin, st)$endpoint_df)
  .chime_add_flags(ep, ds$well_flags)
}

.chime_add_flags <- function(d, wf) {
  key <- paste(d$Plate_ID, d$Well)
  f <- wf$QC_Flag[match(key, paste(wf$Plate_ID, wf$Well))]
  d$QC_Flag <- ifelse(is.na(f) | f == "", "OK", f)
  d$QC_OK <- d$QC_Flag == "OK"
  d
}

#' Hits of a scoring result
#'
#' @param result A scoring result such as [chime_score_quick()].
#' @param media,drugs Optional filters.
#' @return The rows of `result$scores` that are hits, most significant first.
#' @examples
#' res <- chime_score_quick(chime_example_dataset())
#' chime_hits(res)[c("Gene", "Drug", "Score", "Q_Value")]
#' nrow(chime_hits(res, drugs = "DrugA"))
#' @export
chime_hits <- function(result, media = NULL, drugs = NULL) {
  s <- result$scores
  s <- s[s$Hit, , drop = FALSE]
  if (!is.null(media)) s <- s[s$Media %in% media, , drop = FALSE]
  if (!is.null(drugs)) s <- s[s$Drug %in% drugs, , drop = FALSE]
  s <- s[order(s$Q_Value, s$P_Value), , drop = FALSE]
  rownames(s) <- NULL
  s
}

#' @export
print.chime_quick_result <- function(x, ...) {
  s <- x$scores
  cat(sprintf("<chime_quick_result> quick scoring of %s (%s), endpoint %s\n",
              x$meta$selection, x$meta$dataset, x$settings$endpoint))
  cat(sprintf("  %d plates (%d control, %d treated); %.1f s\n", nrow(x$plates),
              sum(x$plates$Role == "control"), sum(x$plates$Role == "treated"), x$meta$seconds))
  if (nrow(s)) {
    tab <- stats::aggregate(cbind(Strains = s$Type == "Mutant", Hits = s$Hit) ~ Media + Drug, data = s, FUN = sum)
    tab$Sensitive <- stats::aggregate(I(Hit & Score < 0) ~ Media + Drug, data = s, FUN = sum)[[3]]
    print(tab, row.names = FALSE)
  } else {
    cat("  nothing scored\n")
  }
  if (length(x$notes)) cat(paste0("  note: ", x$notes, "\n"), sep = "")
  invisible(x)
}

#' @export
as.data.frame.chime_quick_result <- function(x, ...) x$scores

utils::globalVariables(c("Norm", "Hit", "Score"))
