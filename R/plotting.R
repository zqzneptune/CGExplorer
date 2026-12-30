#' @import ggplot2
NULL

#' Interactive plate map of one metric
#'
#' Draws one plate, coloured by a well metric, with a hover label on every
#' well. For a static map with the QC flags marked, see
#' [plot_chime_plate_map()].
#'
#' @param metrics A data.frame with one row per well of **one** plate: `Row`,
#'   `Column` (or `Col`), `Gene`, `Type` and the metric. The output of
#'   [extract_growth_metrics()], or one plate of [chime_endpoints()].
#' @param metric Name of the column to draw.
#' @param colorscale Colour scale: `"plasma"` (default), `"magma"`,
#'   `"inferno"`, `"cividis"`, `"greens"`, `"blues"`, `"growth_heatmap"` or
#'   `"staining_purple"`.
#' @param cmin,cmax Ends of the colour scale; the range of the metric when
#'   `NULL`.
#' @return A plotly object.
#' @details Blank wells are drawn as 0, except for raw readings, so that noise
#'   around an empty reading does not look like growth.
#' @examples
#' ep <- chime_endpoints(chime_example_dataset(), plates = "P3")
#' plot_plate_qc_layout(ep, metric = "Growth_AUC")
#' @export
plot_plate_qc_layout <- function(metrics, metric = "Growth_Endpoint_OD", colorscale = "plasma",
                                 cmin = NULL, cmax = NULL) {
  df <- as.data.frame(metrics, stringsAsFactors = FALSE)
  if (!"Column" %in% names(df) && "Col" %in% names(df)) df$Column <- df$Col
  .chime_need(df, c("Row", "Column", "Gene", "Type"), "metrics")
  if (!metric %in% names(df)) stop("No column named ", metric, call. = FALSE)
  if (!colorscale %in% names(.plate_map_palettes)) {
    stop("colorscale must be one of ", paste(names(.plate_map_palettes), collapse = ", "), call. = FALSE)
  }
  df$Column <- as.integer(df$Column)
  if (anyDuplicated(df[c("Row", "Column")])) {
    stop("metrics names the same well twice: give one plate at a time", call. = FALSE)
  }
  pal <- .plate_map_palettes[[colorscale]]
  if (!grepl("_Raw$", metric)) df[[metric]][df$Type == "Blank"] <- 0

  df$Row_Num <- .chime_row_index(df$Row)
  dims <- .chime_plate_dims(df$Row, df$Column)
  r_ticks <- seq_len(dims[["n_rows"]])
  c_ticks <- seq_len(dims[["n_cols"]])

  # square for a blank, triangle for the wild type, circle for a strain
  df$Well_Type <- "Strain"
  df$Well_Type[df$Type == "Blank"] <- "Blank"
  df$Well_Type[grepl("^WT", df$Type)] <- "WT"
  symbols_map <- c(Blank = "square", WT = "triangle-up", Strain = "circle")
  df$HoverText <- sprintf("<b>%s</b><br>Well: %s%d<br>Type: %s<br>Value: %.3f",
                          df$Gene, df$Row, df$Column, df$Well_Type, df[[metric]])

  vals <- df[[metric]][is.finite(df[[metric]])]
  val_min <- if (!is.null(cmin) && !is.na(cmin)) cmin else if (length(vals)) min(vals) else 0
  val_max <- if (!is.null(cmax) && !is.na(cmax)) cmax else if (length(vals)) max(vals) else 1

  p <- plotly::plot_ly()
  for (wt in names(symbols_map)) {
    sub_df <- df[df$Well_Type == wt, , drop = FALSE]
    if (!nrow(sub_df)) next
    p <- plotly::add_trace(
      p, data = sub_df, x = ~Column, y = ~Row_Num,
      color = stats::as.formula(paste0("~", metric)), colors = pal,
      marker = list(size = 14, line = list(color = "rgba(0,0,0,0.5)", width = 1),
                    symbol = symbols_map[[wt]]),
      name = wt, text = ~HoverText, hoverinfo = "text",
      type = "scatter", mode = "markers", showlegend = TRUE
    )
  }
  p <- plotly::layout(
    p,
    yaxis = list(title = "", tickvals = r_ticks, ticktext = .chime_row_letters(length(r_ticks)),
                 autorange = "reversed", zeroline = FALSE, showgrid = FALSE),
    xaxis = list(title = "", tickvals = c_ticks, side = "top", zeroline = FALSE, showgrid = FALSE),
    plot_bgcolor = "#f9f9f9",
    margin = list(t = 40, b = 20, l = 40, r = 20)
  )
  plotly::colorbar(p, title = metric, limits = c(val_min, val_max))
}

# Colour vectors, not palette names: plotly passes a single name on to
# RColorBrewer, which has none of the viridis family.
.plate_map_palettes <- list(
  staining_purple = c("#E0E0E0", "#9C27B0", "#4A148C"),
  growth_heatmap = c("#313695", "#E0F3F8", "#FEE090", "#A50026"),
  greens = c("#F7FCF5", "#74C476", "#00441B"),
  blues = c("#F7FBFF", "#6BAED6", "#08306B"),
  plasma = c("#0D0887", "#7E03A8", "#CC4678", "#F89441", "#F0F921"),
  magma = c("#000004", "#51127C", "#B63679", "#FB8861", "#FCFDBF"),
  inferno = c("#000004", "#56106E", "#BB3754", "#F98C0A", "#FCFFA4"),
  cividis = c("#00204D", "#414D6B", "#7C7B78", "#BCAF6F", "#FFEA46")
)

#' Plot Multi-Strain Growth Curves
#'
#' @param df data.frame containing Time_Hours, OD_Corrected, OD_Raw, Gene, Type, Rep_Suffix, Row, Column
#' @param selected_genes character vector of selected genes/strains
#' @param use_raw_od logical. TRUE for OD_Raw, FALSE for OD_Corrected
#' @param color_by character. "strain", "replicate", or "type"
#' @return plotly object
#' @examples
#' curves <- expand.grid(Time_Hours = 0:4, Gene = c("WT", "g001"),
#'                       stringsAsFactors = FALSE)
#' curves$Row <- "A"
#' curves$Column <- ifelse(curves$Gene == "WT", "01", "02")
#' curves$Type <- ifelse(curves$Gene == "WT", "WT_Control", "Mutant")
#' curves$Rep_Suffix <- "Rep_01"
#' curves$OD_Corrected <- ifelse(curves$Gene == "WT", 0.2, 0.1) * curves$Time_Hours
#' plot_multi_strain_growth_curves(curves, selected_genes = c("WT", "g001"))
#' @export
plot_multi_strain_growth_curves <- function(df, selected_genes = NULL, use_raw_od = FALSE, color_by = "strain") {
  if (is.null(df) || nrow(df) == 0) {
    return(plotly::plot_ly() %>% plotly::add_annotations(text = "No growth data available", showarrow = FALSE))
  }
  
  y_col <- if (use_raw_od && "OD_Raw" %in% names(df)) "OD_Raw" else if ("OD_Corrected" %in% names(df)) "OD_Corrected" else "OD"
  
  if (is.null(selected_genes) || length(selected_genes) == 0) {
    avail_genes <- sort(unique(df$Gene[!is.na(df$Gene) & nzchar(df$Gene)]))
    if (length(avail_genes) > 0) {
      selected_genes <- avail_genes[1]
    }
  }
  
  if (!is.null(selected_genes) && length(selected_genes) > 0) {
    df <- df %>% dplyr::filter(Gene %in% selected_genes | Type %in% selected_genes)
  }
  
  if (nrow(df) == 0) {
    return(plotly::plot_ly() %>% plotly::add_annotations(text = "No data for selected strains", showarrow = FALSE))
  }
  
  if (!"Well" %in% names(df)) df$Well <- paste0(df$Row, df$Column)
  if (!"Plate_Label" %in% names(df) && "label" %in% names(df)) df$Plate_Label <- df$label
  if (!"Plate_Label" %in% names(df)) df$Plate_Label <- "Plate"
  
  if (color_by == "replicate") {
    df$Group_Var <- paste(df$Plate_Label, ifelse("Rep_Suffix" %in% names(df), df$Rep_Suffix, ""), sep = " ")
  } else if (color_by == "type") {
    df$Group_Var <- df$Type
  } else {
    df$Group_Var <- df$Gene
  }
  
  df$Trace_ID <- paste(df$Plate_Label, df$Gene, df$Well, sep = " - ")
  
  p <- plotly::plot_ly()
  
  groups <- sort(unique(df$Group_Var))
  n_g <- length(groups)
  pal_colors <- if (n_g <= 8) {
    RColorBrewer::brewer.pal(max(3, n_g), "Set1")[1:n_g]
  } else {
    grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set1"))(n_g)
  }
  colors_map <- setNames(pal_colors, groups)
  
  for (g in groups) {
    sub_df <- df %>% dplyr::filter(Group_Var == g)
    traces <- unique(sub_df$Trace_ID)
    
    first_trace <- TRUE
    for (tr in traces) {
      tr_df <- sub_df %>% dplyr::filter(Trace_ID == tr) %>% dplyr::arrange(Time_Hours)
      
      p <- p %>% plotly::add_trace(
        data = tr_df,
        x = ~Time_Hours,
        y = stats::as.formula(paste0("~", y_col)),
        type = "scatter",
        mode = "lines+markers",
        name = g,
        legendgroup = g,
        showlegend = first_trace,
        line = list(color = colors_map[[g]], width = 2),
        marker = list(color = colors_map[[g]], size = 4),
        text = ~paste0("<b>Strain: </b>", Gene, 
                      "<br><b>Well: </b>", Well, 
                      "<br><b>Plate: </b>", Plate_Label,
                      "<br><b>Time: </b>", round(Time_Hours, 1), " h",
                      "<br><b>OD: </b>", round(get(y_col), 3)),
        hoverinfo = "text"
      )
      first_trace <- FALSE
    }
  }
  
  p %>% plotly::layout(
    xaxis = list(title = "Time (hours)", zeroline = FALSE),
    yaxis = list(title = if (y_col == "OD_Raw") "Raw OD" else "Corrected OD", zeroline = FALSE),
    legend = list(title = list(text = paste("Grouped by", color_by)), orientation = "h", x = 0, y = 1.15),
    margin = list(l = 50, r = 20, t = 40, b = 50)
  )
}

#' Plot Replicate Growth Curves
#'
#' @param replicate_data data.frame containing Time_Hours, OD_Raw or OD_Corrected, Row, Column, Gene, Rep_Suffix
#' @param stain_hr numeric staining hour threshold
#' @return plotly object
#' @examples
#' curves <- expand.grid(Time_Hours = 0:4, Column = c("01", "02"),
#'                       stringsAsFactors = FALSE)
#' curves$Row <- "A"
#' curves$Gene <- "g001"
#' curves$Rep_Suffix <- ifelse(curves$Column == "01", "Rep_01", "Rep_02")
#' curves$OD_Raw <- 0.1 + ifelse(curves$Column == "01", 0.10, 0.12) * curves$Time_Hours
#' plot_replicate_growth_curves(curves, stain_hr = 4)
#' @export
plot_replicate_growth_curves <- function(replicate_data, stain_hr = 26) {
  if (is.null(replicate_data) || nrow(replicate_data) == 0) {
    return(plotly::plot_ly() %>%
      plotly::add_annotations(text = "No replicate data available", showarrow = FALSE) %>%
      plotly::config(displayModeBar = FALSE))
  }

  if (!"Well" %in% names(replicate_data)) {
    replicate_data <- replicate_data %>%
      dplyr::mutate(Well = paste0(Row, Column))
  }
  replicate_data <- replicate_data %>% dplyr::arrange(Well, Time_Hours)

  y_col <- if ("OD_Raw" %in% names(replicate_data)) "OD_Raw" else if ("OD_Corrected" %in% names(replicate_data)) "OD_Corrected" else if ("OD" %in% names(replicate_data)) "OD" else NULL
  if (is.null(y_col) || !y_col %in% names(replicate_data)) {
    return(plotly::plot_ly() %>%
      plotly::add_annotations(text = "No valid OD column for growth curves", showarrow = FALSE) %>%
      plotly::config(displayModeBar = FALSE))
  }

  wells <- unique(replicate_data$Well)
  colors_list <- c("#2EC4B6", "#FF9F1C", "#E71D36", "#9C27B0", "#4CAF50", "#00BCD4", "#3F51B5", "#FFEB3B")

  p <- plotly::plot_ly()

  for (idx in seq_along(wells)) {
    w <- wells[idx]
    w_data <- replicate_data %>% dplyr::filter(Well == w)
    color_val <- colors_list[(idx - 1) %% length(colors_list) + 1]
    rep_lbl <- if ("Rep_Suffix" %in% names(w_data)) w_data$Rep_Suffix[1] else if ("Plate_UUID" %in% names(w_data)) w_data$Plate_UUID[1] else ""

    p <- p %>% plotly::add_trace(
      data = w_data,
      x = ~Time_Hours, y = stats::as.formula(paste0("~", y_col)),
      type = "scatter", mode = "lines+markers",
      name = paste0(w, ifelse(nzchar(rep_lbl), paste0(" (", rep_lbl, ")"), "")),
      line = list(color = color_val, width = 2),
      marker = list(color = color_val, size = 6),
      text = ~ paste0("Well: ", Well, "<br>Time: ", Time_Hours, "h<br>OD: ", round(get(y_col), 3)),
      hoverinfo = "text"
    )
  }

  if (!is.null(stain_hr) && !is.na(stain_hr)) {
    max_od <- max(replicate_data[[y_col]], na.rm = TRUE)

    p <- p %>%
      plotly::add_segments(
        x = stain_hr, xend = stain_hr,
        y = 0, yend = max_od * 1.1,
        line = list(color = "#7B1FA2", dash = "dash", width = 1.5),
        name = paste0("Staining (", stain_hr, "h)"),
        showlegend = TRUE,
        inherit = FALSE
      )
  }

  p %>%
    plotly::layout(
      xaxis = list(title = "Time (hours)", zeroline = FALSE),
      yaxis = list(title = if (y_col == "OD_Raw") "OD (raw)" else "OD", zeroline = FALSE),
      legend = list(orientation = "h", x = 0, y = -0.15),
      margin = list(l = 60, r = 20, t = 40, b = 60)
    ) %>%
    plotly::config(displayModeBar = TRUE)
}

