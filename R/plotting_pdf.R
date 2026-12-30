#' @import ggplot2
NULL

#' Long-format growth curves of the selected plates, one panel per plate
#'
#' @param ds chime_dataset
#' @param pid plate IDs, all with growth reads
#' @param mode "raw" (OD as read) or "corrected" (OD minus the plate's blank
#'   median at that read)
#' @return data.frame with Panel_Title (factor), Gene, Type, Well, Time_Hr, OD_Plot
#' @noRd
build_growth_curve_data <- function(ds, pid, mode = c("raw", "corrected")) {
  mode <- match.arg(mode)
  kin <- chime_kinetic_df(ds, pid)
  if (mode == "corrected") {
    no_stain <- ds$stain[0, , drop = FALSE]
    kin <- as.data.frame(chime_blank_correct(kin, no_stain)$kinetic_df)
    # not OD_BlankSub, which is floored at 0: a report shows what was measured
    kin$OD_Plot <- kin$OD - kin$Blank_Med_OD
  } else {
    kin$OD_Plot <- kin$OD
  }
  p <- ds$plates[match(pid, ds$plates$Plate_ID), , drop = FALSE]
  # untreated control plates first (see ?chime_conventions)
  p <- p[order(!p$Drug %in% chime_options()$control_label, p$Drug, p$Batch_ID, p$Bio_Rep, p$Plate_ID), ]
  p$Panel <- paste0(p$Batch_ID, " ", p$Drug, " R", p$Bio_Rep, "\n",
                    ifelse(is.na(p$Start_Date), "", paste0(p$Start_Date, " ")), "(", p$Label, ")")
  p$Panel <- make.unique(p$Panel, sep = " #")
  kin$Panel_Title <- factor(p$Panel[match(kin$Plate_ID, p$Plate_ID)], levels = p$Panel)
  kin[c("Panel_Title", "Gene", "Type", "Well", "Time_Hr", "OD_Plot")]
}

#' Order strains: controls first, then the library alphabetically
#' @noRd
order_growth_curve_strains <- function(gene, type) {
  d <- unique(data.frame(gene = gene, type = type, stringsAsFactors = FALSE))
  rank <- match(d$type, c("WT_Control", "Blank", "Reference", "Empty", "Mutant"))
  unique(d$gene[order(rank, d$gene)])
}

#' Pick facet columns and page size from panel count (matches reference report layout)
#' @noRd
growth_curve_page_dims <- function(n_panels) {
  if (n_panels <= 2)       list(ncol = 2, w = 9.5,  h = 5.5)
  else if (n_panels <= 8)  list(ncol = 4, w = 11.5, h = 7.5)
  else if (n_panels <= 12) list(ncol = 4, w = 12,   h = 8.5)
  else if (n_panels <= 16) list(ncol = 4, w = 12.5, h = 10)
  else                     list(ncol = 6, w = 15.5, h = 10.5)
}

#' Growth curves of every strain, as a multi-page PDF
#'
#' Writes one page per strain: controls first, then the library strains
#' alphabetically. Each page has one panel per plate and one line per well.
#'
#' @param ds A [chime_dataset()].
#' @param file Path of the PDF to write.
#' @param selection A [chime_selection][chime_select()], plate IDs, or `NULL`
#'   for every plate with growth reads. Use
#'   `chime_select(ds, batches = "...")` for one batch.
#' @param mode `"raw"` (OD as read) or `"corrected"` (OD minus the plate's
#'   blank median at each read, with no floor). Values are never rescaled. All
#'   wells, blanks included, are drawn in both modes; stain reads are not.
#' @param strains Optional strain names, to draw only some of them.
#' @param progress Optional `function(i, n, strain)`, called after each page.
#' @return The number of pages written, invisibly.
#' @seealso [plot_chime_growth_curves()] for one figure
#' @examples
#' ds <- chime_example_dataset()
#' file <- tempfile(fileext = ".pdf")
#' pages <- export_batch_growth_curves_pdf(ds, file, chime_select(ds, batches = "B1"),
#'                                         strains = c("WT", "g01"))
#' pages
#' unlink(file)
#' @export
export_batch_growth_curves_pdf <- function(ds, file, selection = NULL,
                                           mode = c("raw", "corrected"),
                                           strains = NULL, progress = NULL) {
  .chime_check_dataset(ds)
  mode <- match.arg(mode)
  pid <- .chime_plate_ids(ds, selection)
  pid <- intersect(pid, ds$plates$Plate_ID[ds$plates$Has_Growth])
  if (!length(pid)) stop("None of the plates has growth reads", call. = FALSE)

  df <- build_growth_curve_data(ds, pid, mode = mode)
  gene_splits <- split(df, df$Gene)
  ordered <- order_growth_curve_strains(df$Gene, df$Type)
  if (!is.null(strains)) ordered <- ordered[ordered %in% strains]
  if (length(ordered) == 0) stop("No strains to plot.", call. = FALSE)

  p <- ds$plates[ds$plates$Plate_ID %in% pid, , drop = FALSE]
  media <- paste(sort(unique(p$Media)), collapse = "/")
  batches <- paste(sort(unique(p$Batch_ID)), collapse = ", ")
  mode_title <- if (mode == "raw") "Optical density, as read" else "Optical density, blank-corrected"

  all_panels <- levels(df$Panel_Title)
  dims <- growth_curve_page_dims(length(all_panels))
  dummy_df <- data.frame(Panel_Title = factor(all_panels, levels = all_panels),
                         Time_Hr = 0, OD_Plot = NA_real_)
  x_max <- max(df$Time_Hr, na.rm = TRUE)
  x_step <- if (x_max > 72) 12 else 6
  x_breaks <- seq(0, ceiling(x_max / x_step) * x_step, by = x_step)

  theme_cg <- theme_bw(base_size = 8.5) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
      plot.subtitle = element_text(size = 8.5, hjust = 0.5, color = "grey30"),
      strip.background = element_rect(fill = "#f0f4f8", color = "#cbd5e1"),
      strip.text = element_text(face = "bold", size = 7.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#f1f5f9", linewidth = 0.35),
      axis.title = element_text(size = 8, face = "bold"),
      axis.text = element_text(size = 7),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 7.5),
      legend.text = element_text(size = 7),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.margin = margin(t = -2, b = 2)
    )

  grDevices::pdf(file, width = dims$w, height = dims$h, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)

  n <- length(ordered)
  for (idx in seq_along(ordered)) {
    strain <- ordered[idx]
    s_df <- gene_splits[[strain]]
    finite_od <- s_df$OD_Plot[is.finite(s_df$OD_Plot)]
    max_od <- if (length(finite_od)) max(finite_od) else 0
    min_od <- if (length(finite_od)) min(finite_od) else 0

    n_wells <- length(unique(s_df$Well))
    well_note <- if (n_wells > 1) sprintf("%d wells per layout", n_wells) else "one well per plate"

    # Dynamic per-page y-axis range fitted to strain's own data range
    # Add a comfortable 5% margin or small round-up so data doesn't clip
    if (length(finite_od) > 0) {
      span <- max_od - min_od
      padding <- if (span > 0) span * 0.08 else 0.05
      y_min <- if (mode == "raw") max(0, min_od - padding) else (min_od - padding)
      y_max <- max_od + padding
    } else {
      y_min <- 0
      y_max <- 1.0
    }

    g <- ggplot() +
      geom_blank(data = dummy_df, aes(x = Time_Hr, y = OD_Plot)) +
      geom_line(data = s_df, aes(x = Time_Hr, y = OD_Plot, color = Well,
                                 group = interaction(Panel_Title, Well)),
                linewidth = 0.75, alpha = 0.85, na.rm = TRUE) +
      geom_point(data = s_df, aes(x = Time_Hr, y = OD_Plot, color = Well),
                 size = 0.6, alpha = 0.7, na.rm = TRUE) +
      facet_wrap(~ Panel_Title, ncol = dims$ncol, drop = FALSE) +
      scale_y_continuous(limits = c(y_min, y_max), expand = expansion(mult = c(0.02, 0.05))) +
      scale_x_continuous(breaks = x_breaks, expand = expansion(mult = c(0.02, 0.02))) +
      labs(
        title = sprintf("Strain: %s | Medium: %s", strain, media),
        subtitle = sprintf("Batch: %s | %s | Max OD: %.3f", batches, well_note, max_od),
        x = "Time since first read (h)", y = mode_title, color = "Well"
      ) +
      theme_cg +
      guides(color = guide_legend(nrow = if (n_wells > 10) 2 else 1, byrow = TRUE,
                                  override.aes = list(linewidth = 1.2, size = 1.8)))
    print(g)
    if (is.function(progress)) progress(idx, n, strain)
  }
  invisible(n)
}
