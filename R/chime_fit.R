# The CHIME model fit, over a long table of well values.
#
# Ported from the reference implementation; the statistics are
# unchanged. chime_score() builds the table and dresses the result.

.chime_score_table <- function(df, metric = "Value",
                               control_drug = chime_options()$control_label,
                               centering = "mutant_median", wt_col = "WT_Value",
                               weight_mode = c("gated_mad", "raw_aw", "shrunk_aw", "none"),
                               shrink_tau = 0.15, gate_mad_ratio = 1.35,
                               eb_trend = FALSE, robust_eb = FALSE, treat_lfc = 0.0,
                               spatial_mode = c("conditional_surface", "none"),
                               flagged_treat_lfc = 0.10,
                               treat_scope = c("flagged_plate", "global"),
                               joint_model = FALSE, eps = 1e-4, fdr_alpha = 0.05,
                               obs_weight = c("none", "huber", "bisquare"), obs_c0 = 3.5,
                               spatial_surface = c("tps", "polynomial"),
                               spatial_trigger = c("diagnostic", "always", "surface_test"),
                               spatial_edge_term = TRUE, spatial_n_perm = 499L,
                               spatial_alpha = 0.01, spatial_min_amplitude = 0.15,
                               spatial_seed = 20261202L,
                               vst = c("glog", "log2"),
                               error_stratum = c("screen", "plate"),
                               collapse = c("weighted", "mean"),
                               shrink = c("eb_normal", "none")) {
  obs_weight <- match.arg(obs_weight)
  spatial_surface <- match.arg(spatial_surface)
  spatial_trigger <- match.arg(spatial_trigger)
  weight_mode <- match.arg(weight_mode)
  spatial_mode <- match.arg(spatial_mode)
  treat_scope <- match.arg(treat_scope)
  vst <- match.arg(vst)
  error_stratum <- match.arg(error_stratum)
  collapse <- match.arg(collapse)
  shrink <- match.arg(shrink)
  df_fraction <- stats::setNames(numeric(0), character(0))
  n_obs_down <- 0L

  # Fail loudly instead of silently degrading TPS detrending to a no-op.
  if (identical(spatial_mode, "conditional_surface") &&
      identical(spatial_surface, "tps") &&
      !requireNamespace("mgcv", quietly = TRUE)) {
    stop("spatial_surface = 'tps' requires the 'mgcv' package, which is not ",
         "installed in this R runtime. Install 'mgcv' or pass ",
         "spatial_surface = 'polynomial'.", call. = FALSE)
  }

  d <- .chime_prep_log_table(df, metric = metric, centering = centering,
                             wt_col = wt_col, eps = eps, vst = vst)

  n_spatial_flagged <- 0L
  flagged_df <- data.frame()
  if (spatial_mode == "conditional_surface") {
    sp_res <- .chime_spatial_detrend(d, control_drug = control_drug,
                                     surface = spatial_surface, trigger = spatial_trigger,
                                     edge_term = spatial_edge_term, n_perm = spatial_n_perm,
                                     alpha = spatial_alpha, min_amplitude = spatial_min_amplitude,
                                     seed = spatial_seed)
    if (!is.null(sp_res$df_fraction)) df_fraction <- sp_res$df_fraction
    d <- sp_res$df
    n_spatial_flagged <- sp_res$n_flagged
    flagged_df <- sp_res$flagged
  }
  flagged_drugs <- if (nrow(flagged_df) > 0L && "Condition" %in% names(flagged_df)) {
    unique(as.character(flagged_df$Condition))
  } else character(0)

  # Screen error-stratum collapse for nested designs (technical replicate
  # plates inside each (Batch, Drug) cell). Uses gated_mad plate-level weights
  # before averaging so degraded plates are isolated prior to collapse.
  collapse_info <- list(applied = FALSE)
  if (identical(error_stratum, "screen")) {
    dec <- .chime_collapse_decision(d, control_drug = control_drug)
    collapse_info <- c(dec, list(applied = isTRUE(dec$ok), collapse = collapse))
    if (isTRUE(dec$ok)) {
      w_plate <- .chime_plate_level_weights(
        d, weight_mode = if (identical(collapse, "weighted")) weight_mode else "none",
        gate_mad_ratio = gate_mad_ratio
      )
      d$.w <- w_plate[as.character(d$Plate)]
      d$.w[!is.finite(d$.w)] <- 1
      d <- d %>%
        dplyr::group_by(Gene, Batch, Drug) %>%
        dplyr::mutate(
          .wsum = sum(.w[is.finite(y_norm)], na.rm = TRUE),
          y_norm = sum(y_norm * .w, na.rm = TRUE) / .wsum,
          y_raw = sum(y_raw * .w, na.rm = TRUE) / .wsum
        ) %>%
        dplyr::ungroup() %>%
        as.data.frame()
      d$.w <- NULL
      d$.wsum <- NULL
      collapse_info$plate_weights <- data.frame(
        Plate = names(w_plate),
        Plate_Weight = as.numeric(w_plate),
        stringsAsFactors = FALSE
      )
      cells <- unique(d[, c("Plate", "Batch", "Drug"), drop = FALSE])
      df_fraction <- .chime_collapse_df_fraction(
        df_fraction, plate = as.character(cells$Plate),
        cell = paste(cells$Batch, cells$Drug, sep = "|"), weights = w_plate
      )
      d$Plate <- paste(d$Batch, d$Drug, sep = "|")
      plate_ref2 <- d %>%
        dplyr::group_by(Plate) %>%
        dplyr::summarise(.ref2 = stats::median(y_norm, na.rm = TRUE), .groups = "drop")
      d <- dplyr::left_join(d, plate_ref2, by = "Plate")
      d$y_norm <- d$y_norm - d$.ref2
      d$.ref2 <- NULL
    }
  }

  agg <- d %>%
    dplyr::group_by(Gene, Drug, Batch, Plate) %>%
    dplyr::summarise(y_norm = stats::median(y_norm, na.rm = TRUE),
                     y_raw = stats::median(y_raw, na.rm = TRUE), .groups = "drop")

  drugs <- unique(agg$Drug[agg$Drug != control_drug])
  out_frames <- list()
  weight_frames <- list()

  if (isTRUE(joint_model) && length(drugs) >= 2L) {
    # Every arm in one model, so the residual variance is pooled across all
    # of them. This matters most on small screens with several treatments.
    sub <- agg
    plates <- unique(sub[, c("Plate", "Drug", "Batch"), drop = FALSE])
    plates <- plates[order(plates$Drug, plates$Batch, plates$Plate), , drop = FALSE]
    genes <- sort(unique(sub$Gene))

    mat <- matrix(NA_real_, nrow = length(genes), ncol = nrow(plates),
                  dimnames = list(genes, plates$Plate))
    mat_raw <- mat
    idx_pair <- cbind(match(sub$Gene, genes), match(sub$Plate, plates$Plate))
    mat[idx_pair] <- sub$y_norm
    mat_raw[idx_pair] <- sub$y_raw

    keep <- rowSums(is.finite(mat[, plates$Drug == control_drug, drop = FALSE])) >= 2L
    mat <- mat[keep, , drop = FALSE]
    mat_raw <- mat_raw[keep, , drop = FALSE]
    if (nrow(mat) > 0L) {
      g_keep <- rownames(mat)
      all_levels <- c(control_drug, sort(drugs))
      batch_f <- factor(plates$Batch)
      safe_names <- make.names(all_levels)
      names(safe_names) <- all_levels
      drug_safe <- factor(safe_names[as.character(plates$Drug)], levels = safe_names)
      design_block <- if (nlevels(batch_f) >= 2L) {
        stats::model.matrix(~ 0 + drug_safe + batch_f)
      } else {
        stats::model.matrix(~ 0 + drug_safe)
      }
      colnames(design_block)[seq_along(safe_names)] <- safe_names

      aw <- .chime_plate_weights(mat, design_block = design_block, weight_mode = weight_mode,
                                 shrink_tau = shrink_tau, gate_mad_ratio = gate_mad_ratio)
      cw <- .chime_combine_weights(mat, design_block, aw, obs_weight, obs_c0)
      fit_w <- cw$w
      n_obs_down <- n_obs_down + cw$n_down

      cor_est <- 0.0
      rep_block <- interaction(plates$Batch, plates$Drug, drop = TRUE)
      if (any(table(rep_block) > 1L)) {
        dc <- tryCatch(limma::duplicateCorrelation(mat, design = design_block,
                                                   block = rep_block, weights = fit_w),
                       error = function(e) list(consensus.correlation = 0.0))
        cor_est <- dc$consensus.correlation
        if (!is.finite(cor_est)) cor_est <- 0.0
        cor_est <- max(min(cor_est, 0.99), 0.0)
        fit0 <- limma::lmFit(mat, design = design_block, block = rep_block,
                             correlation = cor_est, weights = fit_w)
      } else {
        fit0 <- limma::lmFit(mat, design = design_block, weights = fit_w)
      }

      ctrl_safe <- safe_names[[control_drug]]
      contrast_strs <- vapply(sort(drugs),
                              function(dr) paste0(safe_names[[dr]], " - ", ctrl_safe),
                              character(1))
      cm <- limma::makeContrasts(contrasts = contrast_strs, levels = design_block)
      fit_c <- limma::contrasts.fit(fit0, cm)
      fit_c <- .chime_charge_surface_df(fit_c, plates$Plate, df_fraction)
      fit_c$Amean <- rowMeans(mat_raw, na.rm = TRUE)

      fit_eb <- limma::eBayes(fit_c, trend = eb_trend, robust = robust_eb)
      fit_treat_base <- if (is.finite(treat_lfc) && treat_lfc > 0.0) {
        limma::treat(fit_c, lfc = treat_lfc, trend = eb_trend, robust = robust_eb)
      } else NULL

      sorted_drugs <- sort(drugs)
      use_treat_vec <- if (treat_scope == "global") {
        rep(n_spatial_flagged > 0L, length(sorted_drugs))
      } else sorted_drugs %in% flagged_drugs
      flagged_floor <- if (is.finite(treat_lfc)) max(treat_lfc, flagged_treat_lfc) else flagged_treat_lfc
      fit_treat_flagged <- if (any(use_treat_vec) && is.finite(flagged_floor) && flagged_floor > 0.0) {
        limma::treat(fit_c, lfc = flagged_floor, trend = eb_trend, robust = robust_eb)
      } else NULL
      want_flat <- isTRUE(eb_trend) && !identical(shrink, "none")
      fit_eb_flat <- if (want_flat) limma::eBayes(fit_c, trend = FALSE, robust = robust_eb) else fit_eb
      fit_treat_base_flat <- if (want_flat && !is.null(fit_treat_base)) {
        limma::treat(fit_c, lfc = treat_lfc, trend = FALSE, robust = robust_eb)
      } else fit_treat_base
      fit_treat_flagged_flat <- if (want_flat && !is.null(fit_treat_flagged)) {
        limma::treat(fit_c, lfc = flagged_floor, trend = FALSE, robust = robust_eb)
      } else fit_treat_flagged

      for (j in seq_along(sorted_drugs)) {
        dr <- sorted_drugs[j]
        has_arm <- rowSums(is.finite(mat[, plates$Drug == dr, drop = FALSE])) >= 2L
        if (isTRUE(use_treat_vec[j]) && !is.null(fit_treat_flagged)) {
          fit_use <- fit_treat_flagged
          fit_flat <- fit_treat_flagged_flat
        } else if (is.finite(treat_lfc) && treat_lfc > 0.0 && !is.null(fit_treat_base)) {
          fit_use <- fit_treat_base
          fit_flat <- fit_treat_base_flat
        } else {
          fit_use <- fit_eb
          fit_flat <- fit_eb_flat
        }
        eff <- as.numeric(fit_use$coefficients[, j])
        t_stat <- as.numeric(fit_use$t[, j])
        pvals <- as.numeric(fit_use$p.value[, j])
        ok_g <- has_arm & is.finite(pvals)          # BH over the arm's own strains
        qvals <- rep(NA_real_, length(pvals))
        if (any(ok_g)) qvals[ok_g] <- stats::p.adjust(pvals[ok_g], method = "BH")
        s2_raw <- as.numeric(fit_use$sigma)^2
        s2_post <- as.numeric(fit_use$s2.post)
        se <- as.numeric(fit_use$stdev.unscaled[, j]) * sqrt(s2_post)
        se_shrink <- as.numeric(fit_flat$stdev.unscaled[, j]) *
          sqrt(as.numeric(fit_flat$s2.post))
        out_frames[[length(out_frames) + 1L]] <- data.frame(
          Gene = g_keep[ok_g], Drug = dr, effect_size = eff[ok_g], score = t_stat[ok_g],
          se = se[ok_g], se_shrink = se_shrink[ok_g],
          s2 = s2_raw[ok_g], s2_post = s2_post[ok_g],
          p_value = pvals[ok_g], q_value = qvals[ok_g],
          Is_Significant = ifelse(qvals[ok_g] < fdr_alpha, "Y", "N"),
          Spatial_Plates_Detrended = n_spatial_flagged,
          df_residual = as.numeric(fit_use$df.residual)[ok_g],
          df_total = as.numeric(fit_use$df.total)[ok_g], stringsAsFactors = FALSE)
      }
      weight_frames[[1L]] <- data.frame(Drug = plates$Drug, Plate = plates$Plate,
                                        Plate_Weight = aw, stringsAsFactors = FALSE)
    }

    return(list(scores = .chime_finalize_scores(dplyr::bind_rows(out_frames), shrink),
                plate_weights = dplyr::bind_rows(weight_frames),
                n_obs_downweighted = n_obs_down,
                n_spatial_flagged = n_spatial_flagged, spatial = flagged_df,
                profiles = as.data.frame(agg),
                collapse = collapse_info))
  }

  for (drug in drugs) {
    sub <- agg[agg$Drug %in% c(control_drug, drug), , drop = FALSE]
    plates <- unique(sub[, c("Plate", "Drug", "Batch"), drop = FALSE])
    plates <- plates[order(plates$Drug, plates$Batch, plates$Plate), , drop = FALSE]
    genes <- sort(unique(sub$Gene))

    mat <- matrix(NA_real_, nrow = length(genes), ncol = nrow(plates),
                  dimnames = list(genes, plates$Plate))
    mat_raw <- mat
    idx_pair <- cbind(match(sub$Gene, genes), match(sub$Plate, plates$Plate))
    mat[idx_pair] <- sub$y_norm
    mat_raw[idx_pair] <- sub$y_raw

    keep <- rowSums(is.finite(mat[, plates$Drug == drug, drop = FALSE])) >= 2L &
      rowSums(is.finite(mat[, plates$Drug == control_drug, drop = FALSE])) >= 2L
    mat <- mat[keep, , drop = FALSE]
    mat_raw <- mat_raw[keep, , drop = FALSE]
    if (nrow(mat) == 0L) next
    g_keep <- rownames(mat)

    drug_f <- factor(plates$Drug, levels = c(control_drug, drug))
    batch_f <- factor(plates$Batch)
    design_drug <- stats::model.matrix(~ drug_f)
    design_block <- if (nlevels(batch_f) >= 2L) stats::model.matrix(~ drug_f + batch_f) else design_drug
    coef_idx <- 2L

    aw <- .chime_plate_weights(mat, design_block = design_block, weight_mode = weight_mode,
                               shrink_tau = shrink_tau, gate_mad_ratio = gate_mad_ratio)
    cw <- .chime_combine_weights(mat, design_block, aw, obs_weight, obs_c0)
    fit_w <- cw$w
    n_obs_down <- n_obs_down + cw$n_down

    cor_est <- 0.0
    rep_block <- interaction(plates$Batch, plates$Drug, drop = TRUE)
    if (any(table(rep_block) > 1L)) {
      dc <- tryCatch(limma::duplicateCorrelation(mat, design = design_block,
                                                 block = rep_block, weights = fit_w),
                     error = function(e) list(consensus.correlation = 0.0))
      cor_est <- dc$consensus.correlation
      if (!is.finite(cor_est)) cor_est <- 0.0
      cor_est <- max(min(cor_est, 0.99), 0.0)
      fit0 <- limma::lmFit(mat, design = design_block, block = rep_block,
                           correlation = cor_est, weights = fit_w)
    } else {
      fit0 <- limma::lmFit(mat, design = design_block, weights = fit_w)
    }
    fit0 <- .chime_charge_surface_df(fit0, plates$Plate, df_fraction)
    fit0$Amean <- rowMeans(mat_raw, na.rm = TRUE)   # baseline for trended moderation

    use_treat <- if (treat_scope == "global") n_spatial_flagged > 0L else drug %in% flagged_drugs
    eff_treat_lfc <- if (use_treat) {
      if (is.finite(treat_lfc)) max(treat_lfc, flagged_treat_lfc) else flagged_treat_lfc
    } else treat_lfc

    fit <- if (is.finite(eff_treat_lfc) && eff_treat_lfc > 0.0) {
      limma::treat(fit0, lfc = eff_treat_lfc, trend = eb_trend, robust = robust_eb)
    } else {
      limma::eBayes(fit0, trend = eb_trend, robust = robust_eb)
    }
    fit_flat <- if (isTRUE(eb_trend) && !identical(shrink, "none")) {
      if (is.finite(eff_treat_lfc) && eff_treat_lfc > 0.0) {
        limma::treat(fit0, lfc = eff_treat_lfc, trend = FALSE, robust = robust_eb)
      } else {
        limma::eBayes(fit0, trend = FALSE, robust = robust_eb)
      }
    } else {
      fit
    }

    eff <- as.numeric(fit$coefficients[, coef_idx])
    t_stat <- as.numeric(fit$t[, coef_idx])
    pvals <- as.numeric(fit$p.value[, coef_idx])
    qvals <- stats::p.adjust(pvals, method = "BH")
    s2_raw <- as.numeric(fit$sigma)^2
    s2_post <- as.numeric(fit$s2.post)
    se <- as.numeric(fit$stdev.unscaled[, coef_idx]) * sqrt(s2_post)
    se_shrink <- as.numeric(fit_flat$stdev.unscaled[, coef_idx]) *
      sqrt(as.numeric(fit_flat$s2.post))

    out_frames[[length(out_frames) + 1L]] <- data.frame(
      Gene = g_keep, Drug = drug, effect_size = eff, score = t_stat, se = se,
      se_shrink = se_shrink, s2 = s2_raw, s2_post = s2_post,
      p_value = pvals, q_value = qvals,
      Is_Significant = ifelse(qvals < fdr_alpha, "Y", "N"),
      Spatial_Plates_Detrended = n_spatial_flagged,
      df_residual = as.numeric(fit$df.residual),
      df_total = as.numeric(fit$df.total), stringsAsFactors = FALSE)

    weight_frames[[length(weight_frames) + 1L]] <- data.frame(
      Drug = plates$Drug, Plate = plates$Plate, Plate_Weight = aw, stringsAsFactors = FALSE)
  }

  list(scores = .chime_finalize_scores(dplyr::bind_rows(out_frames), shrink),
       plate_weights = dplyr::bind_rows(weight_frames),
       n_obs_downweighted = n_obs_down,
       n_spatial_flagged = n_spatial_flagged, spatial = flagged_df,
       profiles = as.data.frame(agg),
       collapse = collapse_info)
}
