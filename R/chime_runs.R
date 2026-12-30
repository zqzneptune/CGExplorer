# Helpers around scoring results ("runs"): reproducible code and comparison.

#' R code that reproduces a scoring result
#'
#' Every run in the app shows this code, so anything tried interactively can
#' be repeated, and then changed, from a script.
#'
#' @param result A result from [chime_score()], [chime_score_quick()] or
#'   [chime_score_zscore()]. The code calls the same function again, with the
#'   settings the run used.
#' @param dataset_file Path of the dataset file to put in the code. `NULL`
#'   when the dataset has no file (it was passed to the app as an object): the
#'   code then reads `"dataset.rds"` and says to save the dataset there first.
#' @return A single character string of R code.
#' @examples
#' res <- chime_score_quick(chime_example_dataset())
#' cat(chime_result_code(res, "example.rds"))
#' @export
chime_result_code <- function(result, dataset_file = "dataset.rds") {
  st <- result$settings
  # backslashes first: a Windows path must survive being parsed as R code
  q <- function(x) paste0("\"", gsub("\"", "\\\"", gsub("\\", "\\\\", x, fixed = TRUE), fixed = TRUE), "\"")
  plates <- result$meta$selection_plates
  plate_vec <- paste0("c(\n  ", paste(strwrap(paste(vapply(plates, q, ""), collapse = ", "), width = 76), collapse = "\n  "), "\n)")
  arg <- function(n, v) sprintf("  %s = %s", n, if (is.character(v)) q(v) else deparse(v))
  from_settings <- function(n) vapply(n, function(i) arg(i, st[[i]]), "")
  common <- c("endpoint", "exclude_flagged", "exclude_failed_plates", "min_score")
  if (inherits(result, "chime_result")) {
    verb <- "chime_score"
    title <- "CHIME scoring"
    preset <- if (is.null(st$preset)) "benchmark" else st$preset
    # only the engine settings that differ from the preset are spelled out
    base <- chime_preset(preset)
    base$preset <- NULL
    changed <- Filter(function(n) !isTRUE(all.equal(st[[n]], base[[n]])), names(base))
    args <- c(from_settings(common), arg("preset", preset), from_settings(changed))
  } else if (inherits(result, "chime_zscore_result")) {
    verb <- "chime_score_zscore"
    title <- "Plate z-scores"
    args <- from_settings(common)
  } else {
    verb <- "chime_score_quick"
    title <- "Quick scoring"
    args <- from_settings(c(common, "adjust_batch", "pseudo", "q_alpha"))
  }
  paste0(
    sprintf("# %s, CGExplorer %s\n", if (is.null(result$meta$run_id)) title else result$meta$run_id, result$meta$package_version),
    "library(CGExplorer)\n",
    sprintf("chime_options(control_label = %s)\n", q(st$control_label)),
    if (is.null(dataset_file))
      "# The dataset was passed to the app as an R object, not opened from a file:\n# save it first with chime_write_dataset(<dataset>, \"dataset.rds\").\n",
    sprintf("ds <- chime_read_dataset(%s)\n", q(if (is.null(dataset_file)) "dataset.rds" else dataset_file)),
    sprintf("sel <- chime_select(ds, plates = %s, growth_only = FALSE, name = %s)\n", plate_vec, q(result$meta$selection)),
    "res <- ", verb, "(\n  ds, sel,\n", paste(args, collapse = ",\n"), "\n)\n",
    "res\nchime_hits(res)\n"
  )
}

#' Compare two scoring results
#'
#' Lines up the scores of two runs (for example two selections, two
#' endpoints or two settings) strain by strain.
#'
#' @param a,b Scoring results such as [chime_score_quick()].
#' @return A data.frame with one row per medium, treatment and strain scored
#'   in either run: `Score_A`, `Score_B`, `Q_A`, `Q_B`, `Hit_A`, `Hit_B` and
#'   `Agreement` (`"hit in both"`, `"hit in A only"`, `"hit in B only"`,
#'   `"hit in neither"`). Library strains only.
#' @examples
#' ds <- chime_example_dataset()
#' a <- chime_score_quick(ds)
#' b <- chime_score_quick(ds, endpoint = "Biofilm_Stain_OD")
#' head(chime_compare_results(a, b))
#' @export
chime_compare_results <- function(a, b) {
  keep <- c("Media", "Drug", "Gene", "Score", "Q_Value", "Hit")
  sa <- a$scores[a$scores$Type == "Mutant", keep]
  sb <- b$scores[b$scores$Type == "Mutant", keep]
  m <- merge(sa, sb, by = c("Media", "Drug", "Gene"), all = TRUE, suffixes = c("_A", "_B"))
  names(m) <- sub("Q_Value", "Q", names(m))
  ha <- m$Hit_A %in% TRUE; hb <- m$Hit_B %in% TRUE
  m$Agreement <- ifelse(ha & hb, "hit in both", ifelse(ha, "hit in A only", ifelse(hb, "hit in B only", "hit in neither")))
  m$Score_A <- round(m$Score_A, 3); m$Score_B <- round(m$Score_B, 3)
  m$Q_A <- signif(m$Q_A, 3); m$Q_B <- signif(m$Q_B, 3)
  m <- m[order(m$Agreement == "hit in neither", m$Media, m$Drug, pmin(m$Q_A, m$Q_B, na.rm = TRUE)), , drop = FALSE]
  rownames(m) <- NULL
  m
}
