# The CHIME estimator.
#
# CHIME is Chemogenomic Hierarchical Interaction Modeling with Empirical
# Bayes. This file is a port of the reference implementation: the
# statistics are unchanged, and only names, roxygen and argument checking
# differ. The public verb is chime_score(); everything here is internal.
#
# The four parts of the estimator:
#   1. Plate weighting, one-sided on the residual MAD. A clean plate keeps
#      weight 1; a plate whose residual MAD is more than gate_mad_ratio times
#      the median is down-weighted as (gate_mad_ratio / ratio)^2.
#   2. A hierarchical linear model with empirical-Bayes moderation (limma),
#      optionally fitting every treatment arm jointly.
#   3. A conditional spatial safeguard: plates the diagnostic flags are
#      detrended with a robust surface, and the null floor is raised for the
#      contrast of the flagged plate only.
#   4. Robust within-plate decoupling of the stain from growth.

.CHIME_MAD_CONST <- 1.0 / stats::qnorm(0.75)

# Variance-stabilising transform for raw colony or OD readings.
# `glog` is the generalised log of Huber et al. (2002) with per-plate lower
# decile offset; `log2` is the legacy transform.
.chime_vst <- function(v, plate, mode = c("glog", "log2"), eps = 1e-4) {
  mode <- match.arg(mode)
  v <- as.numeric(v)
  if (identical(mode, "log2")) return(log2(pmax(v, eps)))
  out <- rep(NA_real_, length(v))
  for (pl in unique(plate)) {
    idx <- which(plate == pl)
    x <- v[idx]
    ok <- is.finite(x) & x > 0
    if (!any(ok)) {
      out[idx] <- log2(pmax(x, eps))
      next
    }
    c0 <- max(stats::quantile(x[ok], 0.10, names = FALSE), eps)
    out[idx] <- log2(x + sqrt(x^2 + c0^2)) - 1
  }
  out
}

# Marginal MLE of between-gene effect variance under effect ~ N(0, tau^2).
.chime_prior_variance <- function(effect, se) {
  ok <- is.finite(effect) & is.finite(se) & se > 0
  if (sum(ok) < 20L) return(NA_real_)
  b <- effect[ok]
  v <- se[ok]^2
  nll <- function(log_tau2) {
    t2 <- exp(log_tau2)
    sum(log(t2 + v) + b^2 / (t2 + v))
  }
  mom <- max(stats::var(b) - mean(v), 1e-8)
  opt <- tryCatch(
    stats::optimize(nll, interval = log(c(1e-8, max(mom * 100, 1e-4))), maximum = FALSE),
    error = function(e) NULL
  )
  if (is.null(opt)) return(mom)
  exp(opt$minimum)
}

# Posterior-mean shrinkage of gene-level effects within each condition.
.chime_shrink_effects <- function(sc, mode = c("eb_normal", "none")) {
  mode <- match.arg(mode)
  if (identical(mode, "none") || nrow(sc) == 0L) return(sc)
  se_use <- if ("se_shrink" %in% names(sc)) sc$se_shrink else sc$se
  sc$effect_size_raw <- sc$effect_size
  sc$Shrink_Tau2 <- NA_real_
  sc$Shrink_Factor <- NA_real_
  for (dr in unique(sc$Drug)) {
    i <- which(sc$Drug == dr)
    tau2 <- .chime_prior_variance(sc$effect_size[i], se_use[i])
    if (!is.finite(tau2)) next
    f <- tau2 / (tau2 + se_use[i]^2)
    f[!is.finite(f)] <- 1
    sc$effect_size[i] <- sc$effect_size_raw[i] * f
    sc$Shrink_Tau2[i] <- tau2
    sc$Shrink_Factor[i] <- f
  }
  sc
}

.chime_finalize_scores <- function(sc, shrink) {
  sc <- .chime_shrink_effects(sc, shrink)
  sc$se_shrink <- NULL
  sc
}

# Per-plate weights from the live gated_mad rule, computed at plate level
# before technical-replicate collapse.
.chime_plate_level_weights <- function(d, weight_mode = "gated_mad", gate_mad_ratio = 1.35) {
  agg <- d %>%
    dplyr::group_by(Gene, Drug, Batch, Plate) %>%
    dplyr::summarise(y = stats::median(y_norm, na.rm = TRUE), .groups = "drop")
  plates <- unique(agg[, c("Plate", "Drug", "Batch"), drop = FALSE])
  plates <- plates[order(plates$Drug, plates$Batch, plates$Plate), , drop = FALSE]
  out <- stats::setNames(rep(1.0, nrow(plates)), as.character(plates$Plate))
  if (identical(weight_mode, "none")) return(out)
  genes <- sort(unique(agg$Gene))
  mat <- matrix(NA_real_, length(genes), nrow(plates),
                dimnames = list(genes, plates$Plate))
  mat[cbind(match(agg$Gene, genes), match(agg$Plate, plates$Plate))] <- agg$y
  mat <- mat[rowSums(is.finite(mat)) >= ncol(mat) - 2L, , drop = FALSE]
  if (nrow(mat) < 20L || nrow(plates) < 3L) return(out)
  drug_f <- factor(plates$Drug)
  batch_f <- factor(plates$Batch)
  design <- if (nlevels(batch_f) >= 2L) {
    stats::model.matrix(~ drug_f + batch_f)
  } else {
    stats::model.matrix(~ drug_f)
  }
  w <- tryCatch(
    .chime_plate_weights(mat, design_block = design, weight_mode = weight_mode,
                         gate_mad_ratio = gate_mad_ratio),
    error = function(e) rep(1.0, nrow(plates))
  )
  stats::setNames(as.numeric(w), as.character(plates$Plate))
}

# Data-driven guard for collapsing technical replicate plates into the screen
# error stratum. Requires >= 2 batches overall, median gene present in >= 2
# batches, and median (Gene, Batch, Drug) cell holding >= 2 plates.
.chime_collapse_decision <- function(d, control_drug = chime_options()$control_label) {
  tr <- d[d$Drug != control_drug, , drop = FALSE]
  n_batch <- dplyr::n_distinct(d$Batch)
  if (nrow(tr) == 0L || n_batch < 2L) {
    return(list(ok = FALSE, n_batch = n_batch, batch_per_gene = NA_real_,
                plate_per_cell = NA_real_))
  }
  bpg <- stats::median(tapply(
    tr$Batch, interaction(tr$Gene, tr$Drug, drop = TRUE),
    function(v) length(unique(v))), na.rm = TRUE)
  ppc <- stats::median(tapply(
    tr$Plate, interaction(tr$Gene, tr$Batch, tr$Drug, drop = TRUE),
    function(v) length(unique(v))), na.rm = TRUE)
  list(ok = isTRUE(is.finite(bpg) && bpg >= 2 && is.finite(ppc) && ppc >= 2),
       n_batch = n_batch, batch_per_gene = bpg, plate_per_cell = ppc)
}

# Plate-centred log/glog values, library strains only.
.chime_prep_log_table <- function(df, metric = "Value",
                                  centering = c("mutant_median", "spikein_wt", "wt"),
                                  wt_col = "WT_Value", eps = 1e-4,
                                  vst = c("glog", "log2")) {
  centering <- match.arg(centering)
  vst <- match.arg(vst)
  d <- as.data.frame(df, stringsAsFactors = FALSE)
  if (!"Drug" %in% names(d) && "Treatment" %in% names(d)) d$Drug <- d$Treatment
  if (!"Batch" %in% names(d) && "Screen" %in% names(d)) d$Batch <- d$Screen
  if (!"Batch" %in% names(d)) d$Batch <- "Screen_1"
  if (!"Replicate" %in% names(d)) d$Replicate <- 1L

  d$y_raw <- .chime_vst(d[[metric]], d$Plate, mode = vst, eps = eps)

  use_wt <- centering %in% c("spikein_wt", "wt")
  has_wt_col <- !is.null(wt_col) && wt_col %in% names(d)

  mut_df <- d
  if ("Type" %in% names(mut_df)) mut_df <- mut_df[mut_df$Type == "Mutant", , drop = FALSE]
  mut_df <- mut_df[!mut_df$Gene %in% .chime_reference_genes(), , drop = FALSE]

  if (use_wt && has_wt_col) {
    d$.wt_val <- as.numeric(d[[wt_col]])
    plate_ref <- d %>%
      dplyr::group_by(Plate) %>%
      dplyr::summarise(.plate_ref = log2(pmax(stats::median(.wt_val, na.rm = TRUE), eps)),
                       .groups = "drop")
  } else if (use_wt) {
    ref_rows <- d[d$Gene %in% .chime_reference_genes(wt_only = TRUE), , drop = FALSE]
    plate_ref <- ref_rows %>%
      dplyr::group_by(Plate) %>%
      dplyr::summarise(.plate_ref = stats::median(y_raw, na.rm = TRUE), .groups = "drop")
  } else {
    plate_ref <- mut_df %>%
      dplyr::group_by(Plate) %>%
      dplyr::summarise(.plate_ref = stats::median(y_raw, na.rm = TRUE), .groups = "drop")
  }

  mut_df <- dplyr::left_join(mut_df, plate_ref, by = "Plate")
  mut_df$y_norm <- mut_df$y_raw - mut_df$.plate_ref
  mut_df$.plate_ref <- NULL
  mut_df
}

# Strain labels that stand for a control rather than a library member: the
# plain names, and the names a control plate's wells carry when the label of
# the untreated condition is appended to them.
.chime_reference_genes <- function(wt_only = FALSE,
                                   control_label = chime_options()$control_label) {
  base <- if (wt_only) "WT" else c("WT", "Blank")
  c(base, paste(base, control_label, sep = "_"))
}

.chime_plate_weights <- function(mat, design_block,
                                 weight_mode = c("gated_mad", "raw_aw", "shrunk_aw", "none"),
                                 shrink_tau = 0.15, gate_mad_ratio = 1.35) {
  weight_mode <- match.arg(weight_mode)
  n_plates <- ncol(mat)
  if (weight_mode == "none" || n_plates < 3L) return(rep(1.0, n_plates))

  # Array-weight modes are kept as ablations; the primary mode gates on the
  # per-plate residual MAD directly.
  if (weight_mode %in% c("raw_aw", "shrunk_aw")) {
    aw <- tryCatch(as.numeric(limma::arrayWeights(mat, design = design_block, method = "genebygene")),
                   error = function(e) rep(1.0, n_plates))
    aw[!is.finite(aw) | aw <= 0] <- 1.0
    if (weight_mode == "raw_aw") return(aw)
    # James-Stein shrinkage of log(weights) towards 1. A clean panel has
    # little spread and shrinks all the way back; a panel with a genuinely
    # bad plate keeps its down-weighting.
    lg <- log(aw)
    lg <- lg - mean(lg)
    v_emp <- mean(lg^2)
    v0 <- shrink_tau^2
    shrink_factor <- if (v_emp > v0) (v_emp - v0) / v_emp else 0.0
    w_shrunk <- pmin(exp(shrink_factor * lg), 1.25)   # never amplify a clean plate
    return(w_shrunk / mean(w_shrunk))
  }

  # Primary mode. An unweighted fit gives the per-plate residual MAD; only
  # plates above the gate are touched, so a clean panel keeps weight 1.
  fit0 <- limma::lmFit(mat, design = design_block)
  res_mat <- stats::residuals(fit0, mat)
  plate_mads <- apply(res_mat, 2, function(col) {
    ok <- is.finite(col)
    if (sum(ok) < 5L) return(NA_real_)
    max(stats::mad(col[ok], constant = .CHIME_MAD_CONST), 1e-4)
  })
  med_mad <- stats::median(plate_mads, na.rm = TRUE)
  if (!is.finite(med_mad) || med_mad <= 0) return(rep(1.0, n_plates))
  mad_ratio <- plate_mads / med_mad
  mad_ratio[!is.finite(mad_ratio)] <- 1.0
  ifelse(mad_ratio <= gate_mad_ratio, 1.0, pmax((gate_mad_ratio / mad_ratio)^2, 0.05))
}

# Weights for single outlying strain-by-plate values, multiplied into the
# plate weights. Off by default.
.chime_obs_weights <- function(mat, design_block, plate_weights,
                               obs_weight = c("huber", "bisquare"), obs_c0 = 3.5,
                               min_weight = 0.05) {
  obs_weight <- match.arg(obs_weight)
  res <- matrix(NA_real_, nrow(mat), ncol(mat), dimnames = dimnames(mat))
  for (i in seq_len(nrow(mat))) {
    ok <- is.finite(mat[i, ])
    X <- design_block[ok, , drop = FALSE]
    X <- X[, colSums(abs(X)) > 0, drop = FALSE]
    if (sum(ok) < ncol(X) + 2L) next
    fit <- tryCatch(suppressWarnings(MASS::rlm(X, mat[i, ok], psi = MASS::psi.bisquare, maxit = 50)),
                    error = function(e) NULL)
    if (!is.null(fit)) res[i, ok] <- mat[i, ok] - drop(X %*% stats::coef(fit))
  }
  abs_res <- abs(res)
  gene_scale <- .CHIME_MAD_CONST * apply(abs_res, 1, stats::median, na.rm = TRUE)
  s0 <- stats::median(gene_scale[is.finite(gene_scale) & gene_scale > 0])
  weights <- matrix(1.0, nrow(mat), ncol(mat), dimnames = dimnames(mat))
  if (!is.finite(s0)) return(weights)
  df_res <- max(ncol(mat) - qr(design_block)$rank, 1L)
  gene_scale[!is.finite(gene_scale)] <- s0
  scale_g <- sqrt((df_res * gene_scale^2 + df_res * s0^2) / (2 * df_res))
  plate_mad <- apply(abs_res, 2, stats::median, na.rm = TRUE)
  plate_factor <- pmax(1, plate_mad / stats::median(plate_mad, na.rm = TRUE))
  plate_factor[!is.finite(plate_factor)] <- 1
  z <- abs_res / outer(scale_g, plate_factor)
  out <- which(is.finite(z) & z > obs_c0)
  if (length(out) > 0L) {
    w <- if (obs_weight == "huber") obs_c0 / z[out] else (1 - pmin((z[out] - obs_c0) / obs_c0, 1)^2)^2
    weights[out] <- pmax(w, min_weight)
  }
  weights
}

.chime_combine_weights <- function(mat, design_block, aw, obs_weight, obs_c0) {
  if (identical(obs_weight, "none")) return(list(w = aw, n_down = 0L))
  ow <- .chime_obs_weights(mat, design_block, aw, obs_weight, obs_c0)
  list(w = sweep(ow, 2, aw, "*"), n_down = sum(ow < 1 & is.finite(mat)))
}

# Thin-plate spline surface, refitted with Tukey-bisquare weights.
.chime_tps_surface <- function(surf_df, new_df, edge_term = TRUE, k = 20L, n_iter = 5L) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("spatial_surface = \"tps\" needs the mgcv package", call. = FALSE)
  }
  form <- if (edge_term) f ~ ed + s(r, c, bs = "tp", k = k) else f ~ s(r, c, bs = "tp", k = k)
  environment(form) <- list2env(list(k = k), parent = asNamespace("mgcv"))
  w <- rep(1, nrow(surf_df))
  fit <- NULL
  for (it in seq_len(n_iter)) {
    surf_df$.w <- w
    fit <- mgcv::gam(form, data = surf_df, weights = .w, method = "REML")
    res <- surf_df$f - stats::fitted(fit)
    s <- .CHIME_MAD_CONST * stats::median(abs(res - stats::median(res)))
    if (!is.finite(s) || s <= 0) break
    u <- res / (4.685 * s)
    w_new <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    done <- max(abs(w_new - w)) < 0.01
    w <- w_new
    if (done) break
  }
  list(pred = as.numeric(stats::predict(fit, newdata = new_df)),
       edf = sum(fit$edf) - 1,
       p_value = summary(fit)$s.table[1, "p-value"])
}

.chime_spatial_detrend <- function(sub_df, control_drug = chime_options()$control_label,
                                   alpha = 0.01,
                                   min_amplitude = 0.15, n_perm = 499L, seed = 20261202L,
                                   surface = c("polynomial", "tps"),
                                   trigger = c("diagnostic", "always", "surface_test"),
                                   edge_term = TRUE, surface_alpha = 0.01) {
  surface <- match.arg(surface)
  trigger <- match.arg(trigger)
  empty_flagged <- data.frame(Plate = character(0), Condition = character(0),
                              Batch = character(0), stringsAsFactors = FALSE)
  if (!all(c("Row", "Column") %in% names(sub_df))) {
    return(list(df = sub_df, n_flagged = 0L, flagged = empty_flagged))
  }

  diag_df <- tryCatch(chime_spatial_diagnostic(
    sub_df, value_col = "y_norm", row_col = "Row", col_col = "Column",
    plate_col = "Plate", drug_col = "Drug", gene_col = "Gene", batch_col = "Batch",
    replicate_col = if ("Replicate" %in% names(sub_df)) "Replicate" else NULL,
    control_label = control_drug, log_transform = FALSE, n_perm = n_perm,
    alpha = alpha, min_amplitude = min_amplitude, seed = seed), error = function(e) NULL)
  if (is.null(diag_df) || nrow(diag_df) == 0L) {
    return(list(df = sub_df, n_flagged = 0L, flagged = empty_flagged))
  }

  flag_ok <- !is.na(diag_df$Flag) & diag_df$Flag
  flagged_df <- diag_df[flag_ok, , drop = FALSE]
  flagged_plates <- unique(flagged_df$Plate)
  detrend_plates <- if (trigger == "diagnostic") flagged_plates else
    unique(as.character(sub_df$Plate[sub_df$Drug != control_drug]))
  df_fraction <- stats::setNames(numeric(0), character(0))
  if (length(detrend_plates) == 0L) {
    return(list(df = sub_df, n_flagged = 0L, flagged = empty_flagged, df_fraction = df_fraction))
  }

  out_df <- sub_df
  for (pl in detrend_plates) {
    p_idx <- which(out_df$Plate == pl)
    if (length(p_idx) < 20L) next
    sub_p <- out_df[p_idx, , drop = FALSE]
    r_idx <- .chime_coord_index(sub_p$Row)
    c_idx <- .chime_coord_index(sub_p$Column)
    if (any(!is.finite(r_idx)) || any(!is.finite(c_idx))) next

    # Difference the plate against the control plates of its own batch (and
    # replicate, when there is one), so that strain effects cancel and only
    # the spatial field is fitted.
    pl_batch <- sub_p$Batch[1]
    ctrl_mask <- out_df$Drug == control_drug & out_df$Batch == pl_batch
    if ("Replicate" %in% names(out_df) && "Replicate" %in% names(sub_p)) {
      ctrl_rep_mask <- ctrl_mask & out_df$Replicate == sub_p$Replicate[1]
      if (any(ctrl_rep_mask)) ctrl_mask <- ctrl_rep_mask
    }
    if (any(ctrl_mask)) {
      ctrl_p <- out_df[ctrl_mask, c("Gene", "y_norm"), drop = FALSE] %>%
        dplyr::group_by(Gene) %>%
        dplyr::summarise(y_ctrl = stats::median(y_norm, na.rm = TRUE), .groups = "drop")
      m_vals <- dplyr::left_join(sub_p[, c("Gene", "y_norm"), drop = FALSE], ctrl_p, by = "Gene")
      field <- m_vals$y_norm - m_vals$y_ctrl
    } else {
      field <- sub_p$y_norm
    }

    # A smooth surface in row, column and distance from the edge, fitted with
    # Tukey bisquare so that real hits, which are outliers, do not bend it.
    r_sc <- (r_idx - mean(r_idx)) / max(stats::sd(r_idx), 1e-6)
    c_sc <- (c_idx - mean(c_idx)) / max(stats::sd(c_idx), 1e-6)
    edge_d <- pmin(r_idx - min(r_idx), max(r_idx) - r_idx,
                   c_idx - min(c_idx), max(c_idx) - c_idx)
    edge_sc <- (edge_d - mean(edge_d)) / max(stats::sd(edge_d), 1e-6)
    ok <- is.finite(field)
    if (sum(ok) < 20L) next

    surf_df <- data.frame(f = field[ok], r = r_sc[ok], c = c_sc[ok], r2 = r_sc[ok]^2,
                          c2 = c_sc[ok]^2, rc = r_sc[ok] * c_sc[ok], ed = edge_sc[ok])
    new_df <- data.frame(r = r_sc, c = c_sc, r2 = r_sc^2, c2 = c_sc^2,
                         rc = r_sc * c_sc, ed = edge_sc)
    pred_all <- NULL
    edf <- 0
    p_surf <- NA_real_
    if (surface == "tps") {
      tp <- tryCatch(.chime_tps_surface(surf_df, new_df, edge_term), error = function(e) NULL)
      if (!is.null(tp)) { pred_all <- tp$pred; edf <- tp$edf; p_surf <- tp$p_value }
    } else {
      form <- if (edge_term) f ~ r + c + r2 + c2 + rc + ed else f ~ r + c + r2 + c2 + rc
      fit_surf <- tryCatch(MASS::rlm(form, data = surf_df, psi = MASS::psi.bisquare, maxit = 50),
                           error = function(e) NULL)
      if (!is.null(fit_surf)) {
        pred_all <- stats::predict(fit_surf, newdata = new_df)
        edf <- length(stats::coef(fit_surf)) - 1
        if (trigger == "surface_test") {
          surf_df$.w <- fit_surf$w
          fs <- summary(stats::lm(form, data = surf_df, weights = .w))$fstatistic
          p_surf <- stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE)
        }
      }
    }
    if (trigger == "surface_test" && !isTRUE(p_surf < surface_alpha)) next
    if (!is.null(pred_all)) {
      # How much of the plate's residual information the surface consumed.
      if (!(surface == "polynomial" && trigger == "diagnostic" && edge_term)) {
        df_fraction[as.character(pl)] <- edf / sum(ok)
      }
      pred_all <- pred_all - stats::median(pred_all, na.rm = TRUE)
      out_df$y_norm[p_idx] <- out_df$y_norm[p_idx] - pred_all
    }
  }

  list(df = out_df, n_flagged = length(flagged_plates), flagged = flagged_df,
       df_fraction = df_fraction)
}

# Carry the surface's degrees of freedom over to the collapsed plates. A
# collapsed (Batch, Drug) column is the weighted mean of its technical
# replicate plates, so its fraction is the same weighted mean of theirs, with
# 0 for a plate that was not detrended. With equal weights and equally many
# plates per cell, the charge is the one an uncollapsed fit would have paid.
.chime_collapse_df_fraction <- function(df_fraction, plate, cell, weights) {
  if (length(df_fraction) == 0L) return(df_fraction)
  frac <- unname(df_fraction[plate])
  frac[is.na(frac)] <- 0
  w <- unname(weights[plate])
  w[!is.finite(w)] <- 1
  num <- tapply(w * frac, cell, sum)
  den <- tapply(w, cell, sum)
  stats::setNames(as.numeric(num / den), names(num))
}

# Charge the surface's degrees of freedom to the residual df of the fit.
.chime_charge_surface_df <- function(fit, plate_names, df_fraction) {
  if (length(df_fraction) == 0L) return(fit)
  frac <- df_fraction[plate_names]
  frac[is.na(frac)] <- 0
  fit$df.residual <- fit$df.residual * (1 - mean(frac))
  fit
}
