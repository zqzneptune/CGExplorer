# Separating the stain from the growth that produced it.

#' Adjust the biofilm stain for growth
#'
#' A well with more cells in it stains more, whether or not those cells build
#' more biofilm per cell. This verb removes that part of the signal: within
#' each plate it fits the stain against growth, both on the log2 scale, and
#' returns what is left over.
#'
#' The fit is robust (Tukey bisquare by default), so the strains that do have
#' a biofilm phenotype are outliers to the line rather than part of it and
#' cannot flatten the slope they should stand out from. The fit uses mutant
#' wells only, for the same reason: controls are few and repeated, and would
#' pull the line towards themselves.
#'
#' @param x A data frame of well endpoints, from [chime_endpoints()].
#' @param biofilm_col,growth_col Columns holding the stain and the growth.
#' @param method `"bisquare"` (default), `"huber"` or `"ols"`.
#' @param eps Floor applied before taking logs.
#' @param mutant_only Fit on mutant wells only (default `TRUE`).
#' @return `x` with a `Biofilm_Growth_Adjusted` column, on the original scale,
#'   centred so that a typical well of the plate keeps its own stain value.
#'   The per-plate slopes are attached as the `"slopes"` attribute: a slope
#'   near 1 means the stain tracked growth almost exactly, and a slope near 0
#'   that it did not.
#' @seealso [chime_score()], which calls this when asked for the
#'   `"Biofilm_Growth_Adjusted"` endpoint.
#' @examples
#' ds <- chime_simulate(n_screens = 1, n_reads = 8, seed = 2)
#' ep <- chime_decouple_biofilm(chime_endpoints(ds))
#' head(attr(ep, "slopes"))
#' @export
chime_decouple_biofilm <- function(x, biofilm_col = "Biofilm_Stain_OD",
                                   growth_col = "Growth_AUC",
                                   method = c("bisquare", "huber", "ols"),
                                   eps = 1e-4, mutant_only = TRUE) {
  method <- match.arg(method)
  out <- as.data.frame(x, stringsAsFactors = FALSE)
  plate_col <- if ("Plate" %in% names(out)) "Plate" else "Plate_ID"
  for (cl in c(biofilm_col, growth_col, plate_col)) {
    if (!cl %in% names(out)) stop("Column not found: ", cl, call. = FALSE)
  }
  log_b <- log2(pmax(as.numeric(out[[biofilm_col]]), eps))
  log_g <- log2(pmax(as.numeric(out[[growth_col]]), eps))
  adj <- rep(NA_real_, nrow(out))

  fit_mask <- rep(TRUE, nrow(out))
  if (isTRUE(mutant_only)) {
    if ("Type" %in% names(out)) fit_mask <- fit_mask & out$Type == "Mutant"
    if ("Gene" %in% names(out)) fit_mask <- fit_mask & !out$Gene %in% .chime_reference_genes()
  }

  slope_rows <- list()
  for (p in unique(out[[plate_col]])) {
    idx <- which(out[[plate_col]] == p)
    fit_idx <- idx[fit_mask[idx]]
    x_all <- log_g[idx]
    y_all <- log_b[idx]
    ok <- is.finite(log_g[fit_idx]) & is.finite(log_b[fit_idx])
    fit_idx <- fit_idx[ok]
    if (length(fit_idx) < 5L || stats::sd(log_g[fit_idx]) < 1e-8) {
      adj[idx] <- 2^y_all                      # nothing to fit: leave the stain alone
      slope <- NA_real_
    } else {
      x_fit <- log_g[fit_idx]
      y_fit <- log_b[fit_idx]
      if (method == "ols") {
        fit <- stats::lm.fit(cbind(1, x_fit), y_fit)
        b0 <- fit$coefficients[1]; b1 <- fit$coefficients[2]
      } else {
        psi_fn <- if (method == "huber") MASS::psi.huber else MASS::psi.bisquare
        fit <- tryCatch(MASS::rlm(y_fit ~ x_fit, psi = psi_fn, maxit = 50),
                        error = function(e) stats::lm(y_fit ~ x_fit))
        b0 <- unname(stats::coef(fit)[1]); b1 <- unname(stats::coef(fit)[2])
      }
      adj[idx] <- 2^((y_all - (b0 + b1 * x_all)) + stats::median(y_fit))
      slope <- b1
    }
    slope_rows[[length(slope_rows) + 1L]] <- data.frame(
      Plate_ID = p, Method = method, Slope = slope, stringsAsFactors = FALSE)
  }
  out$Biofilm_Growth_Adjusted <- adj
  attr(out, "slopes") <- do.call(rbind, slope_rows)
  out
}
