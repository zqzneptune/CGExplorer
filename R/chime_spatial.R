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
#' @return A data frame with one row per diagnosed plate: the amplitudes and
#'   their p-values, the row and column trends, `Contrast` (whether a matched
#'   control was found), `Flag` and `Warn`. A plate with fewer than 24 usable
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
                                     seed = 20261202) {
  # Evaluate the argument before the seed is set: a call that draws random
  # numbers to build `data` must draw them from the caller's stream.
  force(data)
  if (!is.null(seed) && is.finite(seed)) .chime_local_seed(seed)
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  # chime_endpoints() names the column "Col" and the plate "Plate_ID"; accept
  # its table as it comes.
  if (!col_col %in% names(data) && "Col" %in% names(data)) col_col <- "Col"
  if (!plate_col %in% names(data) && "Plate_ID" %in% names(data)) plate_col <- "Plate_ID"
  if (!is.null(batch_col) && !batch_col %in% names(data) && "Batch_ID" %in% names(data)) {
    batch_col <- "Batch_ID"
  }
  required <- c(value_col, row_col, col_col, plate_col, drug_col, gene_col)
  missing <- setdiff(required, colnames(data))
  if (length(missing) > 0) {
    stop("Missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }

  data$.row_index <- .chime_coord_index(data[[row_col]])
  data$.col_index <- .chime_coord_index(data[[col_col]])
  data$.value_raw <- as.numeric(data[[value_col]])
  data$.value <- if (log_transform) log2(pmax(data$.value_raw, eps)) else data$.value_raw

  blocking <- intersect(c(batch_col, replicate_col), colnames(data))
  grouping <- unique(c(group_cols, blocking))
  if (length(grouping) == 0) {
    data$.group_id <- "all"
    grouping <- ".group_id"
  }

  group_key <- do.call(paste, c(data[grouping], sep = "\r"))
  results <- list()

  for (g in unique(group_key)) {
    block <- data[group_key == g, , drop = FALSE]
    control_rows <- block[block[[drug_col]] == control_label, , drop = FALSE]
    treated_plates <- setdiff(unique(block[[plate_col]]), unique(control_rows[[plate_col]]))

    for (plate in treated_plates) {
      treated <- block[block[[plate_col]] == plate, , drop = FALSE]
      condition <- unique(treated[[drug_col]])[1]
      matched <- control_rows
      gene_match_rate <- NA_real_

      if (nrow(matched) > 0 && nrow(treated) > 0) {
        # Match by well position, which is what a spatial artifact follows.
        # The strain at each position is checked as well: the same position
        # should hold the same strain on the control plate.
        treated_agg <- stats::aggregate(treated$.value,
          by = list(.row_index = treated$.row_index, .col_index = treated$.col_index),
          FUN = stats::median)
        control_agg <- stats::aggregate(matched$.value,
          by = list(.row_index = matched$.row_index, .col_index = matched$.col_index),
          FUN = stats::median)
        names(treated_agg)[3] <- ".treated"
        names(control_agg)[3] <- ".control"
        treated_gene <- treated[!duplicated(treated[c(".row_index", ".col_index")]),
                                c(".row_index", ".col_index", gene_col)]
        control_gene <- matched[!duplicated(matched[c(".row_index", ".col_index")]),
                                c(".row_index", ".col_index", gene_col)]
        names(treated_gene)[3] <- ".gene_keep.treated"
        names(control_gene)[3] <- ".gene_keep.control"
        treated_agg <- merge(treated_agg, treated_gene, by = c(".row_index", ".col_index"))
        control_agg <- merge(control_agg, control_gene, by = c(".row_index", ".col_index"))
        paired <- merge(treated_agg,
                        control_agg[, c(".row_index", ".col_index", ".control", ".gene_keep.control")],
                        by = c(".row_index", ".col_index"))
        if (nrow(paired) >= 0.8 * nrow(treated)) {
          gene_match_rate <- mean(paired$.gene_keep.treated == paired$.gene_keep.control)
        }
        if (nrow(paired) >= 0.8 * nrow(treated) && !is.na(gene_match_rate) && gene_match_rate >= 0.8) {
          field <- paired$.treated - paired$.control
          rows <- paired$.row_index
          cols <- paired$.col_index
          contrast <- "matched_control"
        } else {
          field <- treated$.value - stats::median(treated$.value, na.rm = TRUE)
          rows <- treated$.row_index
          cols <- treated$.col_index
          contrast <- "within_plate"
        }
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

      n_rows <- length(unique(rows))
      n_cols <- length(unique(cols))
      row_index <- match(rows, sort(unique(rows)))
      col_index <- match(cols, sort(unique(cols)))

      observed <- .chime_amplitude(.chime_spatial_stats(field, row_index, col_index, n_rows, n_cols))
      permuted <- t(vapply(seq_len(n_perm), function(k) {
        .chime_amplitude(.chime_spatial_stats(field[sample.int(n)], row_index, col_index, n_rows, n_cols))
      }, numeric(3)))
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
        Gene_Match_Rate = gene_match_rate, N_Wells = n,
        Edge_Amplitude = observed[["Edge_Amplitude"]], Edge_P = p_values[["Edge_Amplitude"]],
        Row_Range = observed[["Row_Range"]], Row_P = p_values[["Row_Range"]],
        Col_Range = observed[["Col_Range"]], Col_P = p_values[["Col_Range"]],
        Row_Trend_Spearman = row_trend, Col_Trend_Spearman = col_trend,
        Flag = flag, Warn = warn,
        stringsAsFactors = FALSE, check.names = FALSE)
    }
  }

  if (length(results) == 0) return(data.frame())
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out
}
