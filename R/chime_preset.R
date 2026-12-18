# Engine presets. The package's default is the benchmark engine, so that the
# package agrees with the published benchmark from the start; tuning is a
# later decision, made as a preset change rather than quietly.

.chime_presets <- list(
  benchmark = list(
    centering = "mutant_median",
    weight_mode = "gated_mad",
    gate_mad_ratio = 1.35,
    shrink_tau = 0.15,
    eb_trend = FALSE,
    robust_eb = FALSE,
    treat_lfc = 0.0,
    spatial_mode = "conditional_surface",
    spatial_surface = "polynomial",
    spatial_trigger = "diagnostic",
    spatial_edge_term = TRUE,
    spatial_n_perm = 499L,
    spatial_alpha = 0.01,
    spatial_min_amplitude = 0.15,
    spatial_seed = 20261202L,
    flagged_treat_lfc = 0.10,
    treat_scope = "flagged_plate",
    joint_model = FALSE,
    obs_weight = "none",
    obs_c0 = 3.5,
    eps = 1e-4,
    fdr_alpha = 0.05
  ),
  robust = list(
    obs_weight = "bisquare",
    spatial_surface = "tps"
  ),
  none = list(
    weight_mode = "none",
    spatial_mode = "none"
  )
)

#' Engine settings, as a named preset
#'
#' Returns the arguments [chime_score()] runs with. `"benchmark"` is the
#' default and reproduces the published benchmark engine exactly. The others
#' are built on top of it, changing only the entries listed below.
#'
#' @param name One of:
#'   * `"benchmark"`: the published engine. Plate weighting gated on the
#'     residual MAD, empirical-Bayes moderation without a trend, the spatial
#'     safeguard on, no observation weights.
#'   * `"robust"`: adds observation weights for single outlying
#'     strain-by-plate values and a thin-plate-spline spatial surface. Needs
#'     the mgcv package.
#'   * `"none"`: no plate weighting and no spatial safeguard, for seeing what
#'     those two stages are doing.
#' @param ... Entries to override, by name.
#' @return A named list of engine settings.
#' @details
#' Weighting plates by their noise moves hit counts, so it is a setting and
#' not something switched on quietly: a run records the preset it used in
#' `$settings`, and [chime_compare_results()] shows what changed between two
#' runs.
#' @examples
#' chime_preset("benchmark")$weight_mode
#' chime_preset("benchmark", gate_mad_ratio = 1.5)$gate_mad_ratio
#' @export
chime_preset <- function(name = c("benchmark", "robust", "none"), ...) {
  name <- match.arg(name)
  out <- .chime_presets$benchmark
  if (name != "benchmark") out[names(.chime_presets[[name]])] <- .chime_presets[[name]]
  extra <- list(...)
  if (length(extra)) {
    unknown <- setdiff(names(extra), names(out))
    if (length(unknown)) {
      stop("Not an engine setting: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    out[names(extra)] <- extra
  }
  out$preset <- name
  out
}
