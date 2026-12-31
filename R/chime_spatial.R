# Pre-fit spatial diagnostic for CHIME.
#
# Ported from the CHIME reference implementation. The statistics are
# unchanged: only names, roxygen and argument checking differ.

# Row and column coordinates as numbers. Letters count as A = 0, B = 1, ...,
# Z = 25, AA = 26. The offset does not matter: every statistic below uses
# differences, ranks or distances from the plate's own extremes.
.chime_coord_index <- function(x) {
  x_chr <- as.character(x)
  if (all(grepl("^[A-Za-z]+$", x_chr))) {
    vapply(strsplit(toupper(x_chr), ""), function(ch) {
      total <- 0
      for (k in seq_along(ch)) total <- total * 26 + (utf8ToInt(ch[k]) - 64)
      total - 1
    }, numeric(1))
  } else {
    as.numeric(x_chr)
  }
}

.chime_group_means <- function(values, group_factor) {
  sums <- rowsum(values, group = group_factor, reorder = TRUE, na.rm = TRUE)
  counts <- rowsum(as.numeric(!is.na(values)), group = group_factor, reorder = TRUE)
  as.vector(sums / counts)
}

# Mean value by distance from the edge, by row and by column.
.chime_spatial_stats <- function(values, row_index, col_index, n_rows, n_cols) {
  row_f <- factor(row_index, levels = seq_len(n_rows))
  col_f <- factor(col_index, levels = seq_len(n_cols))
  edge_index <- pmin(row_index - min(row_index), max(row_index) - row_index,
                     col_index - min(col_index), max(col_index) - col_index)
  edge_f <- factor(edge_index, levels = seq(min(edge_index), max(edge_index)))
  list(edge = .chime_group_means(values, edge_f),
       row = .chime_group_means(values, row_f),
       col = .chime_group_means(values, col_f))
}

.chime_range <- function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE)

.chime_amplitude <- function(stats_list) {
  c(Edge_Amplitude = .chime_range(stats_list$edge),
    Row_Range = .chime_range(stats_list$row),
    Col_Range = .chime_range(stats_list$col))
}

# A permutation seed of the plate's own: `seed` folded with a polynomial hash of
# the plate's identifiers. Every product stays below 2^53, so the arithmetic is
# exact and the seed is the same on every platform.
.chime_plate_seed <- function(seed, id) {
  modulus <- 2147483647
  h <- abs(trunc(seed)) %% modulus
  for (code in utf8ToInt(enc2utf8(id))) h <- (h * 65599 + code) %% modulus
  as.integer(h)
}

# Amplitudes of `n_perm` random rearrangements of the field, one row each.
.chime_permuted_amplitudes <- function(field, row_index, col_index, n_rows, n_cols,
                                       n_perm, seed = NULL) {
  if (!is.null(seed)) .chime_local_seed(seed)
  n <- length(field)
  t(vapply(seq_len(n_perm), function(k) {
    .chime_amplitude(.chime_spatial_stats(field[sample.int(n)], row_index, col_index, n_rows, n_cols))
  }, numeric(3)))
}

# Treated minus control, well by well, or no field if no control plate fits.
#
# A block can hold several library plates, whose wells carry different strains
# at the same positions. Only control plates with the treated plate's layout
# are used: at least 80% of the shared positions must hold the same strain.
# Wells are then paired on position and strain, so two strains never meet.
.chime_matched_field <- function(treated, control) {
  unmatched <- function(rate) list(field = NULL, rate = rate)
  control <- control[control$.position %in% treated$.position, , drop = FALSE]
  if (nrow(control) == 0) return(unmatched(NA_real_))
  agreement <- tapply(control$.well %in% treated$.well, control$.plate, mean)
  same_layout <- names(agreement)[agreement >= 0.8]
  if (length(same_layout) == 0) return(unmatched(max(agreement)))
  control <- control[control$.plate %in% same_layout, , drop = FALSE]

  covered <- unique(treated$.well[treated$.position %in% control$.position])
  if (length(covered) < 0.8 * nrow(treated)) return(unmatched(NA_real_))
  rate <- mean(covered %in% control$.well)
  if (rate < 0.8) return(unmatched(rate))

  wells <- covered[covered %in% control$.well]
  at <- match(wells, treated$.well)
  treated_value <- tapply(treated$.value, treated$.well, stats::median)
  control_value <- tapply(control$.value, control$.well, stats::median)
  list(field = as.vector(treated_value[wells] - control_value[wells]),
       rows = treated$.row_index[at], cols = treated$.col_index[at], rate = rate)
}

#' Spatial artifact diagnostic
#'
#' Tests each treated plate for a spatial pattern that no model of strain
#' effects can absorb: an edge or corner gradient, where a well's value
#' depends on where it sits rather than on which strain is in it.
#'
#' A treated plate is compared with the control plates of its own batch,
#' position by position, so that the strain effects cancel and only the
#' difference field is left. The plate is then summarised three ways: the
#' mean of the field by distance from the edge, by row, and by column. Each
#' summary's amplitude is compared with a null built by permuting the values
#' across the plate's own positions, which keeps the plate's spread and asks
#' only whether position matters.
#'
#' A batch may hold several library plates, with different strains at the same
#' positions. A treated plate is compared only with control plates that carry
#' its own layout: the strains must agree on at least 80% of the shared
#' positions, and a well whose strain differs is left out. If control plates
#' exist but none fits, a warning names the plate. Its own values are then
#' tested (`Contrast` is `"within_plate"`), and those still contain the strain
#' effects.
#'
#' A flag belongs to the **comparison** and not to one plate. If the untreated
#' plate dried out and the treated plate did not, their difference still has an
#' edge pattern, and it is the treated plate's row that is flagged. That is
#' the right plate to correct, because the difference is what gets scored.
#'
#' Only the edge profile raises the flag. Row and column ranges are reported
#' for inspection but do not flag, because a layout that places related
#' strains along a row would otherwise look like an artifact.
#'
#' @param data A long data frame, one row per well.
#' @param value_col Column holding the measurement.
#' @param row_col,col_col Columns holding the plate coordinates. Rows may be
#'   letters or numbers. A table from [chime_endpoints()] is taken as it
#'   comes: its `Col`, `Plate_ID` and `Batch_ID` columns are found without
#'   being named here.
#' @param plate_col,drug_col,gene_col Columns holding the plate, the treatment
#'   and the strain.
#' @param batch_col,replicate_col Columns used to match a treated plate to its
#'   control plates. `NULL` if there is no such column.
#' @param group_cols Further columns to diagnose separately.
#' @param control_label Label of the untreated control plates.
#' @param log_transform Take log2 of the measurement first. Use `FALSE` when
#'   the values are already on the log scale.
#' @param eps Floor applied before taking logs.
#' @param n_perm Number of permutations behind each p-value.
#' @param alpha Significance level for a flag.
#' @param min_amplitude Smallest edge amplitude, in log2 units, worth
#'   flagging: a pattern can be real and still be too small to matter.
#' @param seed Seed for the permutations, so the diagnostic is reproducible.
#'   Each plate gets its own random stream, derived from `seed` and the plate's
#'   identifiers, so its result does not depend on the order of the rows or on
#'   the other plates in the table. `NULL` uses the session's stream.
#' @param library_plate_col Column naming the library plate of each well, for
#'   libraries that span several plates. Controls are then taken from the same
#'   library plate only. With `NULL`, the default, library plates are told
#'   apart by their strain layout.
#' @return A data frame with one row per diagnosed plate: the amplitudes and
#'   their p-values, the row and column trends, `Contrast` (whether a matched
#'   control was found), `Gene_Match_Rate` (the share of positions with the same
#'   strain on the control), `Flag` and `Warn`. A plate with fewer than 24 usable
#'   wells is not diagnosed and does not appear.
#' @seealso [chime_score()], which runs this before fitting and detrends the
#'   plates it flags.
#' @examples
#' # one of these four plates dried out from the edge
#' ds <- chime_simulate(n_screens = 2, n_reads = 6, seed = 1,
#'                      artifacts = chime_artifacts(edge = 0.3, evaporation_plates = 1))
#' chime_truth(ds, "plates")[c("Plate_ID", "Evaporation")]
#'
#' # library wells only: blanks and controls say nothing about a strain
#' d <- chime_endpoints(ds)
#' d <- d[d$Type == "Mutant", ]
#' d$Value <- d$Growth_AUC
#' chime_spatial_diagnostic(d, replicate_col = NULL,
#'                          n_perm = 199)[c("Plate", "Edge_Amplitude", "Edge_P", "Flag")]
#' @export
chime_spatial_diagnostic <- function(data, value_col = "Value", row_col = "Row",
                                     col_col = "Column", plate_col = "Plate",
                                     drug_col = "Drug", gene_col = "Gene",
                                     batch_col = "Batch", replicate_col = "Replicate",
                                     group_cols = NULL,
                                     control_label = chime_options()$control_label,
                                     log_transform = TRUE, eps = 1e-4, n_perm = 999,
                                     alpha = 0.01, min_amplitude = 0.15,
                                     seed = 20261202, library_plate_col = NULL) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  # chime_endpoints() names the column "Col" and the plate "Plate_ID"; accept
  # its table as it comes.
  if (!col_col %in% names(data) && "Col" %in% names(data)) col_col <- "Col"
  if (!plate_col %in% names(data) && "Plate_ID" %in% names(data)) plate_col <- "Plate_ID"
  if (!is.null(batch_col) && !batch_col %in% names(data) && "Batch_ID" %in% names(data)) {
    batch_col <- "Batch_ID"
  }
  required <- c(value_col, row_col, col_col, plate_col, drug_col, gene_col, library_plate_col)
  missing <- setdiff(required, colnames(data))
  if (length(missing) > 0) {
    stop("Missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }

  data$.row_index <- .chime_coord_index(data[[row_col]])
  data$.col_index <- .chime_coord_index(data[[col_col]])
  data$.value_raw <- as.numeric(data[[value_col]])
  data$.value <- if (log_transform) log2(pmax(data$.value_raw, eps)) else data$.value_raw
  data$.plate <- as.character(data[[plate_col]])
  data$.position <- paste(data$.row_index, data$.col_index)
  data$.well <- paste(data$.position, data[[gene_col]])

  blocking <- intersect(c(batch_col, replicate_col), colnames(data))
  grouping <- unique(c(group_cols, blocking))
  if (length(grouping) == 0) {
    data$.group_id <- "all"
    grouping <- ".group_id"
  }

  group_key <- do.call(paste, c(data[grouping], sep = "\r"))
  results <- list()
  unfit <- character(0)

  for (g in unique(group_key)) {
    block <- data[group_key == g, , drop = FALSE]
    control_rows <- block[block[[drug_col]] == control_label, , drop = FALSE]
    treated_plates <- setdiff(unique(block[[plate_col]]), unique(control_rows[[plate_col]]))

    for (plate in treated_plates) {
      treated <- block[block[[plate_col]] == plate, , drop = FALSE]
      condition <- unique(treated[[drug_col]])[1]
      control <- control_rows
      if (!is.null(library_plate_col)) {
        control <- control[control[[library_plate_col]] %in% treated[[library_plate_col]], , drop = FALSE]
      }
      fit <- .chime_matched_field(treated, control)
      if (!is.null(fit$field)) {
        field <- fit$field
        rows <- fit$rows
        cols <- fit$cols
        contrast <- "matched_control"
      } else {
        field <- treated$.value - stats::median(treated$.value, na.rm = TRUE)
        rows <- treated$.row_index
        cols <- treated$.col_index
        contrast <- "within_plate"
      }

      keep <- is.finite(field) & is.finite(rows) & is.finite(cols)
      field <- field[keep]; rows <- rows[keep]; cols <- cols[keep]
      n <- length(field)
      if (n < 24) next
      if (contrast == "within_plate" && nrow(control_rows) > 0) unfit <- c(unfit, as.character(plate))
      # One fixed order, whatever the order of the input rows: a permutation
      # moves values by their place in the vector.
      sorted <- order(rows, cols, field)
      field <- field[sorted]; rows <- rows[sorted]; cols <- cols[sorted]

      n_rows <- length(unique(rows))
      n_cols <- length(unique(cols))
      row_index <- match(rows, sort(unique(rows)))
      col_index <- match(cols, sort(unique(cols)))

      observed <- .chime_amplitude(.chime_spatial_stats(field, row_index, col_index, n_rows, n_cols))
      plate_seed <- if (!is.null(seed) && is.finite(seed)) .chime_plate_seed(seed, paste(g, plate, sep = "\r"))
      permuted <- .chime_permuted_amplitudes(field, row_index, col_index, n_rows, n_cols, n_perm, plate_seed)
      p_values <- (1 + colSums(permuted >= matrix(observed, n_perm, 3, byrow = TRUE))) / (1 + n_perm)

      row_means <- .chime_group_means(field, factor(row_index, levels = seq_len(n_rows)))
      col_means <- .chime_group_means(field, factor(col_index, levels = seq_len(n_cols)))
      row_trend <- suppressWarnings(stats::cor(seq_along(row_means), row_means, method = "spearman"))
      col_trend <- suppressWarnings(stats::cor(seq_along(col_means), col_means, method = "spearman"))

      flag <- p_values[["Edge_Amplitude"]] <= alpha && observed[["Edge_Amplitude"]] >= min_amplitude
      warn <- p_values[["Edge_Amplitude"]] <= 0.05 && observed[["Edge_Amplitude"]] >= min_amplitude

      results[[length(results) + 1]] <- data.frame(
        treated[1, grouping, drop = FALSE],
        Plate = plate, Condition = condition, Contrast = contrast,
        Gene_Match_Rate = fit$rate, N_Wells = n,
        Edge_Amplitude = observed[["Edge_Amplitude"]], Edge_P = p_values[["Edge_Amplitude"]],
        Row_Range = observed[["Row_Range"]], Row_P = p_values[["Row_Range"]],
        Col_Range = observed[["Col_Range"]], Col_P = p_values[["Col_Range"]],
        Row_Trend_Spearman = row_trend, Col_Trend_Spearman = col_trend,
        Flag = flag, Warn = warn,
        stringsAsFactors = FALSE, check.names = FALSE)
    }
  }

  if (length(unfit) > 0) {
    warning("No control plate has the strain layout of: ", paste(unique(unfit), collapse = ", "),
            ". These plates are tested on their own values, which contain the strain effects, ",
            "so a flag may reflect the layout.", call. = FALSE)
  }
  if (length(results) == 0) return(data.frame())
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out
}
