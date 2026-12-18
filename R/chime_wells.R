# Plate geometry: one definition of row index, plate format and edge wells.
#
# Every place that needs to know whether a well sits on the outside of its
# plate goes through .chime_is_edge(), so a 96-well plate is never measured
# against the 384-well grid (and the other way round).

# Standard microplate formats, rows x columns.
.chime_plate_formats <- list(
  c(2L, 3L), c(3L, 4L), c(4L, 6L), c(6L, 8L),
  c(8L, 12L), c(16L, 24L), c(32L, 48L)
)

#' Row letters to a 1-based index: A = 1, ..., Z = 26, AA = 27 (1536-well).
#' @noRd
.chime_row_index <- function(x) {
  x <- toupper(trimws(as.character(x)))
  out <- rep(NA_integer_, length(x))
  ok <- !is.na(x) & grepl("^[A-Z]+$", x)
  if (any(ok)) {
    out[ok] <- vapply(strsplit(x[ok], "", fixed = TRUE), function(ch) {
      sum(match(ch, LETTERS) * 26L^rev(seq_along(ch) - 1L))
    }, numeric(1))
  }
  out
}

#' The plate's format: the smallest standard format that holds every well of
#' `row`/`col`. A layout that fits none (or is larger than 1536) falls back to
#' the extent of the wells themselves.
#' @return A named integer vector, `n_rows` and `n_cols`.
#' @noRd
.chime_plate_dims <- function(row, col) {
  r <- suppressWarnings(max(.chime_row_index(row), na.rm = TRUE))
  k <- suppressWarnings(max(as.integer(col), na.rm = TRUE))
  if (!is.finite(r) || !is.finite(k)) return(c(n_rows = NA_integer_, n_cols = NA_integer_))
  for (f in .chime_plate_formats) {
    if (r <= f[1L] && k <= f[2L]) return(c(n_rows = f[1L], n_cols = f[2L]))
  }
  c(n_rows = as.integer(r), n_cols = as.integer(k))
}

#' Is each well on the outer ring of its plate?
#'
#' @param row,col Well coordinates (`"A"`, `1`). They must all come from one
#'   plate: pass one plate at a time, or use `.chime_edge_flag()`.
#' @param n_rows,n_cols The plate's format; derived from the wells when `NULL`.
#' @return A logical vector.
#' @noRd
.chime_is_edge <- function(row, col, n_rows = NULL, n_cols = NULL) {
  if (is.null(n_rows) || is.null(n_cols)) {
    d <- .chime_plate_dims(row, col)
    n_rows <- d[["n_rows"]]
    n_cols <- d[["n_cols"]]
  }
  ri <- .chime_row_index(row)
  ci <- as.integer(col)
  ri == 1L | ri == n_rows | ci == 1L | ci == n_cols
}

#' Per-plate edge flag as the `"Y"`/`"N"` character the CHIME tables use.
#'
#' The format is derived for each plate separately, so a dataset mixing 96-
#' and 384-well plates gets the right edges for both.
#' @noRd
.chime_edge_flag <- function(plate, row, col) {
  out <- rep(NA_character_, length(row))
  for (p in unique(plate)) {
    i <- which(plate == p)
    out[i] <- ifelse(.chime_is_edge(row[i], col[i]), "Y", "N")
  }
  out
}
