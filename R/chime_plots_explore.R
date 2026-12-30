# Exploration plots for chime_dataset objects: plate maps with QC highlights,
# growth curves, volcano and strain profiles. All return ggplot objects; the
# app renders them through plotly (each layer carries a `text` tooltip).

.chime_col <- list(
  ink = "#191919", ink2 = "#666666", grid = "#e7e7e7", muted = "#c4c4c4",
  blue = "#257de0", orange = "#f47230", aqua = "#00b894",
  sensitive = "#ec4647", resistant = "#257de0", critical = "#dc3c3d",
  seq = c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"),
  type = c(Blank = "#666666", WT_Control = "#257de0", Mutant = "#c4c4c4", Reference = "#00b894", Empty = "#ffffff")
)

#' ggplot theme for the exploration plots
#' @param base_size Base font size.
#' @return A ggplot2 theme.
#' @examples
#' ep <- chime_endpoints(chime_example_dataset(), plates = "P1")
#' ggplot2::ggplot(ep, ggplot2::aes(Type, Growth_AUC)) +
#'   ggplot2::geom_boxplot() +
#'   chime_theme()
#' @export
chime_theme <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = .chime_col$ink),
      axis.text = ggplot2::element_text(colour = .chime_col$ink2),
      axis.title = ggplot2::element_text(colour = .chime_col$ink2),
      plot.subtitle = ggplot2::element_text(colour = .chime_col$ink2),
      legend.text = ggplot2::element_text(colour = .chime_col$ink2),
      legend.title = ggplot2::element_text(colour = .chime_col$ink2),
      panel.grid.major = ggplot2::element_line(colour = .chime_col$grid, linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = .chime_col$ink, face = "bold", hjust = 0),
      legend.position = "top"
    )
}

#' Plate map with QC highlights
#'
#' Draws one plate as a grid of wells, filled by a well endpoint or by well
#' type. Wells with a QC flag are outlined and crossed, so flags read without
#' relying on colour.
#'
#' @param ds A [chime_dataset()].
#' @param plate One plate ID.
#' @param value What fills the wells: `"Growth_AUC"` (default),
#'   `"Growth_Max_OD"`, `"Growth_Delta_OD"`, `"Biofilm_Stain_OD"` or `"Type"`.
#' @param endpoints Optional precomputed [chime_endpoints()] (saves time in
#'   loops and in the app).
#' @return A ggplot object.
#' @examples
#' ds <- chime_example_dataset()
#' plot_chime_plate_map(ds, "P3")
#' @export
plot_chime_plate_map <- function(ds, plate, value = "Growth_AUC", endpoints = NULL) {
  .chime_check_dataset(ds)
  value <- match.arg(value, c(.chime_quick_endpoints, "Type"))
  if (length(plate) != 1) stop("Give exactly one plate", call. = FALSE)
  info <- ds$plates[ds$plates$Plate_ID == plate, , drop = FALSE]
  if (!nrow(info)) stop("Unknown plate: ", plate, call. = FALSE)
  w <- ds$wells[ds$wells$Plate_ID == plate, , drop = FALSE]
  w <- .chime_add_flags(w, ds$well_flags)
  if (info$Has_Growth) {
    ep <- if (is.null(endpoints)) chime_endpoints(ds, plate) else endpoints[endpoints$Plate_ID == plate, , drop = FALSE]
    w <- merge(w, ep[c("Well", .chime_quick_endpoints)], by = "Well", all.x = TRUE)
  } else {
    for (e in .chime_quick_endpoints) w[[e]] <- NA_real_
  }
  rows <- rev(sort(unique(c(LETTERS[seq_len(if (max(w$Col) > 12) 16 else 8)], w$Row))))
  w$RowF <- factor(w$Row, levels = rows)
  fmt <- function(x) ifelse(is.finite(x), formatC(x, digits = 3, format = "g"), "NA")
  w$text <- sprintf("%s  %s (%s)<br>AUC %s \u00b7 max OD %s \u00b7 stain %s<br>QC: %s",
                    w$Well, w$Gene, w$Type, fmt(w$Growth_AUC), fmt(w$Growth_Max_OD),
                    fmt(w$Biofilm_Stain_OD), w$QC_Flag)
  sub <- sprintf("%s \u00b7 %s \u00b7 rep %s%s \u00b7 %d flagged well(s)", info$Media, info$Drug, info$Bio_Rep,
                 if (info$QC_Passed) "" else " \u00b7 FAILED plate QC", sum(!w$QC_OK))
  g <- ggplot2::ggplot(w, ggplot2::aes(x = Col, y = RowF, text = text))
  if (value == "Type") {
    g <- g + ggplot2::geom_tile(ggplot2::aes(fill = Type), colour = "white", linewidth = 0.6) +
      ggplot2::scale_fill_manual(values = .chime_col$type, name = NULL)
  } else {
    g <- g + ggplot2::geom_tile(ggplot2::aes(fill = .data[[value]]), colour = "white", linewidth = 0.6) +
      ggplot2::scale_fill_gradientn(colours = .chime_col$seq, na.value = "#efefef", name = value)
  }
  fl <- w[!w$QC_OK, , drop = FALSE]
  if (nrow(fl)) {
    g <- g + ggplot2::geom_tile(data = fl, fill = NA, colour = .chime_col$critical, linewidth = 1) +
      ggplot2::geom_point(data = fl, shape = 4, size = 2.5, stroke = 1, colour = .chime_col$critical)
  }
  g + ggplot2::scale_x_continuous(breaks = sort(unique(w$Col)), expand = c(0, 0), position = "top") +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = NULL, y = NULL, title = info$Label, subtitle = sub) +
    chime_theme() + ggplot2::theme(panel.grid.major = ggplot2::element_blank(), legend.position = "right")
}

#' Growth curves with QC highlights
#'
#' Blank-corrected growth curves of the wells of one or more plates. Library strains
#' are drawn in grey, wild type in blue, flagged wells in red and dashed, and
#' up to three chosen strains in their own colours.
#'
#' @param ds A [chime_dataset()].
#' @param plates Plate IDs or a [chime_selection][chime_select()].
#' @param genes Optional strains to highlight (at most three get a colour).
#' @param only_genes If `TRUE`, draw only the highlighted strains (plus wild type).
#' @param blank_corrected Use blank-corrected OD (default) or raw OD.
#' @return A ggplot object, one panel per plate.
#' @examples
#' ds <- chime_example_dataset()
#' plot_chime_growth_curves(ds, c("P1", "P3"), genes = "g01")
#' @export
plot_chime_growth_curves <- function(ds, plates, genes = NULL, only_genes = FALSE, blank_corrected = TRUE) {
  .chime_check_dataset(ds)
  pid <- .chime_plate_ids(ds, plates)
  pid <- intersect(pid, ds$plates$Plate_ID[ds$plates$Has_Growth])
  if (!length(pid)) stop("None of the plates has growth reads", call. = FALSE)
  k <- chime_kinetic_df(ds, pid)
  k <- k[k$Type != "Empty", , drop = FALSE]
  if (blank_corrected) {
    k <- as.data.frame(chime_blank_correct(k, ds$stain[0, ])$kinetic_df)
    k$Y <- k$OD_BlankSub
  } else {
    k$Y <- k$OD
  }
  k <- .chime_add_flags(k, ds$well_flags)
  genes <- utils::head(genes, 3)
  k$Group <- ifelse(!k$QC_OK, "Flagged",
                    ifelse(k$Gene %in% genes, k$Gene,
                           ifelse(k$Type == "WT_Control", "Wild type",
                                  ifelse(k$Type == "Blank", "Blank", "Other strains"))))
  if (only_genes && length(genes)) k <- k[k$Group %in% c(genes, "Wild type") | (k$Gene %in% genes), , drop = FALSE]
  lab <- ds$plates[match(k$Plate_ID, ds$plates$Plate_ID), ]
  k$Panel <- sprintf("%s\n%s \u00b7 %s \u00b7 rep %s", k$Plate_ID, lab$Media, lab$Drug, lab$Bio_Rep)
  k$Trace <- paste(k$Plate_ID, k$Well)
  k$text <- sprintf("%s %s (%s)<br>%.1f h \u00b7 OD %.3f<br>QC: %s", k$Well, k$Gene, k$Type, k$Time_Hr, k$Y, k$QC_Flag)
  hl <- c(.chime_col$orange, .chime_col$aqua, "#6a4ce2")[seq_along(genes)]
  cols <- c("Other strains" = .chime_col$muted, "Blank" = .chime_col$ink2, "Wild type" = .chime_col$blue,
            stats::setNames(hl, genes), "Flagged" = .chime_col$critical)
  lvl <- c("Other strains", "Blank", "Wild type", genes, "Flagged")
  k$Group <- factor(k$Group, levels = lvl)
  k <- k[order(k$Group, k$Trace, k$Time_Hr), , drop = FALSE]
  ggplot2::ggplot(k, ggplot2::aes(x = Time_Hr, y = Y, group = Trace, colour = Group, text = text)) +
    ggplot2::geom_line(ggplot2::aes(linetype = Group == "Flagged", linewidth = Group %in% c("Other strains", "Blank"))) +
    ggplot2::scale_colour_manual(values = cols[lvl], drop = TRUE, name = NULL) +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
    ggplot2::scale_linewidth_manual(values = c(`FALSE` = 0.9, `TRUE` = 0.3), guide = "none") +
    ggplot2::facet_wrap(~ Panel) +
    ggplot2::labs(x = "Time (h)", y = if (blank_corrected) "OD (blank-corrected)" else "OD (raw)") +
    chime_theme()
}

#' Volcano plot of a scoring result
#'
#' @param result A scoring result such as [chime_score_quick()].
#' @param media,drug The medium and treatment to show; default the first.
#' @param label_top Number of hits labelled by name (default 10).
#' @return A ggplot object.
#' @examples
#' res <- chime_score_quick(chime_example_dataset())
#' plot_chime_volcano(res)
#' @export
plot_chime_volcano <- function(result, media = NULL, drug = NULL, label_top = 10) {
  s <- result$scores
  if (!nrow(s)) stop("Nothing was scored", call. = FALSE)
  if (is.null(media)) media <- s$Media[1]
  if (is.null(drug)) drug <- s$Drug[s$Media == media][1]
  s <- s[s$Media == media & s$Drug == drug & is.finite(s$P_Value), , drop = FALSE]
  if (!nrow(s)) stop("No scores for ", media, " / ", drug, call. = FALSE)
  s$Class <- ifelse(s$Hit, ifelse(s$Score < 0, "Sensitive hit", "Resistant hit"),
                    ifelse(s$Type == "Mutant", "Not a hit", s$Type))
  s$Class <- factor(s$Class, levels = c("Not a hit", "WT_Control", "Reference", "Sensitive hit", "Resistant hit"))
  s$y <- -log10(s$P_Value)
  s$text <- sprintf("%s (%s)<br>score %.2f [%.2f, %.2f]<br>p %.2g \u00b7 q %s<br>n = %d control / %d treated",
                    s$Gene, s$Type, s$Score, s$CI_Low, s$CI_High, s$P_Value,
                    ifelse(is.na(s$Q_Value), "NA", formatC(s$Q_Value, digits = 2, format = "g")),
                    s$N_Control, s$N_Treated)
  cols <- c("Not a hit" = .chime_col$muted, WT_Control = .chime_col$ink2, Reference = .chime_col$aqua,
            "Sensitive hit" = .chime_col$sensitive, "Resistant hit" = .chime_col$resistant)
  st <- result$settings
  lab <- utils::head(s[s$Hit, , drop = FALSE][order(s$P_Value[s$Hit]), , drop = FALSE], label_top)
  g <- ggplot2::ggplot(s, ggplot2::aes(x = Score, y = y, colour = Class, text = text, key = Gene)) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * st$min_score, colour = .chime_col$grid, linetype = "22") +
    ggplot2::geom_vline(xintercept = 0, colour = .chime_col$ink2, linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(size = Hit), alpha = 0.85) +
    ggplot2::scale_size_manual(values = c(`FALSE` = 1.4, `TRUE` = 2.6), guide = "none") +
    ggplot2::scale_colour_manual(values = cols, drop = TRUE, name = NULL) +
    ggplot2::labs(x = "Score (log2, treated vs untreated, relative to library)", y = "-log10 p",
                  title = sprintf("%s \u00b7 %s", media, drug),
                  subtitle = sprintf("%s \u00b7 %d hits (q < %g, |score| >= %g)", st$endpoint, sum(s$Hit), st$q_alpha, st$min_score)) +
    chime_theme()
  if (nrow(lab) && requireNamespace("ggrepel", quietly = TRUE)) {
    g <- g + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = Gene), colour = .chime_col$ink,
                                      size = 3, show.legend = FALSE, min.segment.length = 0)
  } else if (nrow(lab)) {
    g <- g + ggplot2::geom_text(data = lab, ggplot2::aes(label = Gene), colour = .chime_col$ink,
                                size = 3, vjust = -0.8, show.legend = FALSE)
  }
  g
}

#' Profile of one strain across the plates of a scoring result
#'
#' Shows the normalised value of a strain on every plate used in the result,
#' by treatment and medium, so a score can be traced back to its plates.
#'
#' @param result A scoring result such as [chime_score_quick()].
#' @param gene One strain.
#' @return A ggplot object.
#' @examples
#' res <- chime_score_quick(chime_example_dataset())
#' plot_chime_profile(res, "g01")
#' @export
plot_chime_profile <- function(result, gene) {
  pr <- result$profiles
  pr <- pr[pr$Gene == gene, , drop = FALSE]
  if (!nrow(pr)) stop("Strain not in the result: ", gene, call. = FALSE)
  ctrl <- result$settings$control_label
  pr$Role <- ifelse(pr$Drug %in% ctrl, "Untreated", "Treated")
  pr$Drug <- factor(pr$Drug, levels = c(ctrl, sort(setdiff(unique(pr$Drug), ctrl))))
  pr$text <- sprintf("%s<br>%s \u00b7 %s \u00b7 rep %s<br>batch %s<br>normalised log2 %.2f",
                     pr$Plate_ID, pr$Media, pr$Drug, pr$Bio_Rep, pr$Batch_ID, pr$Norm)
  ggplot2::ggplot(pr, ggplot2::aes(x = Drug, y = Norm, colour = Role, text = text)) +
    ggplot2::geom_hline(yintercept = 0, colour = .chime_col$ink2, linewidth = 0.3) +
    ggplot2::geom_point(size = 2.6, position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1)) +
    ggplot2::scale_colour_manual(values = c(Untreated = .chime_col$ink2, Treated = .chime_col$orange), name = NULL) +
    ggplot2::facet_wrap(~ Media, scales = "free_x") +
    ggplot2::labs(x = NULL, y = "log2 relative to plate's library median", title = gene,
                  subtitle = result$settings$endpoint) +
    chime_theme()
}

utils::globalVariables(c("RowF", "text", "Y", "Trace", "Group", "Class", "y", "Panel", "Role", ".data"))
