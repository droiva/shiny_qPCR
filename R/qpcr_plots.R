# R/qpcr_plots.R
# Interactive QC/outlier plots (plotly) and publication-ready expression plots (ggplot2).

#' Return a colorblind-safe or publication palette of length `n`.
#'
#' @param palette_name One of `"okabe_ito"`, `"publication"`, `"viridis"`, `"greyscale"`.
#' @param n Number of colors required.
#' @return Character vector of hex colors.
get_qpcr_palette <- function(palette_name = c("okabe_ito", "publication", "viridis", "greyscale"), n = 4L) {
  palette_name <- match.arg(palette_name)
  n <- max(1L, as.integer(n))

  base_cols <- switch(
    palette_name,
    okabe_ito = c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#F0E442", "#333333"),
    publication = c("#0F766E", "#DC2626", "#2563EB", "#D97706", "#7C3AED", "#059669", "#DB2777", "#475569"),
    viridis = viridisLite::viridis(max(n, 4L), end = 0.90),
    greyscale = grDevices::gray.colors(n, start = 0.25, end = 0.80)
  )

  if (n <= length(base_cols)) {
    base_cols[seq_len(n)]
  } else {
    grDevices::colorRampPalette(base_cols)(n)
  }
}

#' Interactive plotly chart of reference (endogenous) gene Ct stability across groups.
#'
#' @param endo_data Tibble from `compute_expression()$endo_data`.
#' @return A `plotly` htmlwidget object.
plot_endogenous_plotly <- function(endo_data) {
  df <- endo_data %>%
    dplyr::filter(!is.na(.data$avgCt)) %>%
    dplyr::mutate(
      Status = ifelse(.data$excluded_bio, "Excluded", "Active"),
      hover_txt = sprintf(
        "<b>%s</b><br>Gene: %s<br>Group: %s<br>Mean Ct: %.2f<br>Tech SD: %s<br>Status: %s",
        .data$Sample,
        .data$Detector,
        as.character(.data$Group),
        .data$avgCt,
        ifelse(is.na(.data$sdCt), "NA", sprintf("%.3f", .data$sdCt)),
        .data$Status
      )
    )

  if (nrow(df) == 0L) {
    return(plotly::plotly_empty(type = "scatter", mode = "markers") %>%
      plotly::layout(title = list(text = "No valid reference gene Ct values")))
  }

  mean_df <- df %>%
    dplyr::filter(!.data$excluded_bio) %>%
    dplyr::group_by(.data$Detector) %>%
    dplyr::summarise(overall_mean = mean(.data$avgCt, na.rm = TRUE), .groups = "drop")

  n_grps <- length(unique(df$Group))
  pal <- get_qpcr_palette("okabe_ito", n_grps)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Group, y = .data$avgCt)) +
    ggplot2::geom_hline(
      data = mean_df,
      ggplot2::aes(yintercept = .data$overall_mean),
      linetype = "dashed",
      color = "#64748B",
      linewidth = 0.5
    ) +
    ggplot2::geom_boxplot(
      ggplot2::aes(fill = .data$Group),
      alpha = 0.22,
      outlier.shape = NA,
      width = 0.55,
      color = "#475569",
      linewidth = 0.45
    ) +
    suppressWarnings(
      ggplot2::geom_jitter(
        ggplot2::aes(color = .data$Group, shape = .data$Status, text = .data$hover_txt),
        width = 0.16,
        height = 0,
        size = 2.6,
        alpha = 0.9
      )
    ) +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_shape_manual(values = c("Active" = 16, "Excluded" = 4)) +
    ggplot2::labs(
      x = NULL,
      y = "Mean Ct",
      title = "Reference Gene Stability Across Samples"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
      legend.position = "none",
      strip.text = ggplot2::element_text(face = "bold")
    )

  if (length(unique(df$Detector)) > 1L) {
    p <- p + ggplot2::facet_wrap(~ Detector, scales = "free_y")
  }

  suppressWarnings(
    plotly::ggplotly(p, tooltip = "text") %>%
      plotly::layout(margin = list(t = 50, b = 55))
  )
}

#' Interactive plotly scatter plot for inspecting biological outliers.
#'
#' @param sample_data_all Tibble from `compute_expression()$sample_data_all`.
#' @param y_metric `"FoldChange"` or `"deltaCt"`.
#' @return A `plotly` htmlwidget object.
plot_outliers_plotly <- function(sample_data_all, y_metric = c("FoldChange", "deltaCt")) {
  y_metric <- match.arg(y_metric)

  df <- sample_data_all %>%
    dplyr::filter(!is.na(.data[[y_metric]])) %>%
    dplyr::mutate(
      Status = ifelse(.data$excluded_bio, "Excluded", "Active"),
      y_val = .data[[y_metric]],
      hover_txt = sprintf(
        "<b>%s</b><br>Gene: %s<br>Group: %s<br>ΔCt: %.3f<br>Fold Change: %.3f<br>Status: %s",
        .data$Sample,
        .data$Detector,
        as.character(.data$Group),
        .data$deltaCt,
        .data$FoldChange,
        .data$Status
      )
    )

  if (nrow(df) == 0L) {
    return(plotly::plotly_empty(type = "scatter", mode = "markers") %>%
      plotly::layout(title = list(text = "No valid observations to display")))
  }

  n_grps <- length(unique(df$Group))
  pal <- get_qpcr_palette("okabe_ito", n_grps)
  y_lab <- if (y_metric == "FoldChange") "Fold Change (Relative Expression)" else "ΔCt (Ct_target - Ct_ref)"

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Group, y = .data$y_val)) +
    suppressWarnings(
      ggplot2::geom_jitter(
        ggplot2::aes(color = .data$Group, shape = .data$Status, alpha = .data$Status, text = .data$hover_txt),
        width = 0.18,
        height = 0,
        size = 2.6
      )
    ) +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::scale_shape_manual(values = c("Active" = 16, "Excluded" = 4)) +
    ggplot2::scale_alpha_manual(values = c("Active" = 0.9, "Excluded" = 0.45)) +
    ggplot2::facet_wrap(~ Detector, scales = "free_y") +
    ggplot2::labs(
      x = NULL,
      y = y_lab,
      title = "Sample-Level Distribution for Outlier Inspection"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      legend.position = "bottom",
      strip.text = ggplot2::element_text(face = "bold")
    )

  suppressWarnings(
    plotly::ggplotly(p, tooltip = "text") %>%
      plotly::layout(margin = list(t = 55, b = 60))
  )
}

#' Publication-ready relative expression plot using ggplot2.
#'
#' @param group_summary Tibble from `compute_expression()$group_summary`.
#' @param sample_data Active sample-level tibble from `compute_expression()$sample_data`.
#' @param pairwise_stats Pairwise comparison tibble from `run_qpcr_stats()$pairwise`.
#' @param control_group Name of the control group (used for significance labels vs control).
#' @param geom_type `"bar_points"`, `"box_points"`, or `"bar_only"`.
#' @param y_scale `"linear"` (Fold Change) or `"log2"` (log2 Fold Change).
#' @param layout_mode `"faceted"` or `"grouped"`.
#' @param free_y Logical; free Y-axis scales when `layout_mode == "faceted"`.
#' @param palette Palette name passed to `get_qpcr_palette()`.
#' @param show_signif Logical; annotate pairwise significance stars vs `control_group`.
#' @param base_size Base font size for `theme_classic()`.
#' @return A `ggplot` object.
plot_expression_pub <- function(group_summary,
                                sample_data,
                                pairwise_stats = NULL,
                                control_group = NULL,
                                geom_type = c("bar_points", "box_points", "bar_only"),
                                y_scale = c("linear", "log2"),
                                layout_mode = c("faceted", "grouped"),
                                free_y = TRUE,
                                palette = "okabe_ito",
                                show_signif = TRUE,
                                base_size = 13) {
  geom_type <- match.arg(geom_type)
  y_scale <- match.arg(y_scale)
  layout_mode <- match.arg(layout_mode)

  if (nrow(group_summary) == 0L || nrow(sample_data) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::labs(title = "No expression data available to plot")
    )
  }

  sum_df <- group_summary %>%
    dplyr::mutate(
      y_mean = if (y_scale == "linear") .data$mean_FC else .data$mean_log2FC,
      y_sem = if (y_scale == "linear") dplyr::coalesce(.data$sem_FC, 0) else dplyr::coalesce(.data$sem_log2FC, 0),
      ymin = if (y_scale == "linear") pmax(0, .data$y_mean - .data$y_sem) else .data$y_mean - .data$y_sem,
      ymax = .data$y_mean + .data$y_sem
    )

  pts_df <- sample_data %>%
    dplyr::mutate(
      y_val = if (y_scale == "linear") .data$FoldChange else .data$log2FC
    ) %>%
    dplyr::filter(!is.na(.data$y_val))

  n_grps <- length(levels(sum_df$Group))
  pal <- get_qpcr_palette(palette, n_grps)
  ref_line <- if (y_scale == "linear") 1 else 0
  y_label <- if (y_scale == "linear") "Relative Expression (Fold Change)" else expression(log[2]("Fold Change"))

  dodge_w <- 0.8

  # Build base aesthetic mapping depending on layout_mode
  if (layout_mode == "faceted") {
    p <- ggplot2::ggplot(sum_df, ggplot2::aes(x = .data$Group, y = .data$y_mean, fill = .data$Group))
  } else {
    p <- ggplot2::ggplot(sum_df, ggplot2::aes(x = .data$Detector, y = .data$y_mean, fill = .data$Group))
  }

  p <- p + ggplot2::geom_hline(yintercept = ref_line, linetype = "dashed", color = "#64748B", linewidth = 0.5)

  if (geom_type == "bar_only") {
    if (layout_mode == "faceted") {
      p <- p +
        ggplot2::geom_col(width = 0.68, color = "#1E293B", linewidth = 0.35, alpha = 0.88) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax), width = 0.22, linewidth = 0.5)
    } else {
      p <- p +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = dodge_w), width = 0.72, color = "#1E293B", linewidth = 0.35, alpha = 0.88) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
          position = ggplot2::position_dodge(width = dodge_w),
          width = 0.22,
          linewidth = 0.5
        )
    }
  } else if (geom_type == "bar_points") {
    if (layout_mode == "faceted") {
      p <- p +
        ggplot2::geom_col(width = 0.68, color = "#1E293B", linewidth = 0.35, alpha = 0.75) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax), width = 0.22, linewidth = 0.5) +
        ggplot2::geom_jitter(
          data = pts_df,
          ggplot2::aes(x = .data$Group, y = .data$y_val, fill = .data$Group),
          shape = 21, color = "#0F172A", size = 2.0, stroke = 0.4, width = 0.14, height = 0, alpha = 0.88,
          inherit.aes = FALSE
        )
    } else {
      p <- p +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = dodge_w), width = 0.72, color = "#1E293B", linewidth = 0.35, alpha = 0.75) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
          position = ggplot2::position_dodge(width = dodge_w),
          width = 0.22,
          linewidth = 0.5
        ) +
        ggplot2::geom_point(
          data = pts_df,
          ggplot2::aes(x = .data$Detector, y = .data$y_val, fill = .data$Group, group = .data$Group),
          position = ggplot2::position_jitterdodge(jitter.width = 0.12, dodge.width = dodge_w),
          shape = 21, color = "#0F172A", size = 1.9, stroke = 0.4, alpha = 0.88,
          inherit.aes = FALSE
        )
    }
  } else {
    # box_points
    if (layout_mode == "faceted") {
      p <- p +
        ggplot2::geom_boxplot(
          data = pts_df,
          ggplot2::aes(x = .data$Group, y = .data$y_val, fill = .data$Group),
          width = 0.60, outlier.shape = NA, alpha = 0.65, color = "#1E293B", linewidth = 0.45,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_jitter(
          data = pts_df,
          ggplot2::aes(x = .data$Group, y = .data$y_val, fill = .data$Group),
          shape = 21, color = "#0F172A", size = 2.0, stroke = 0.4, width = 0.14, height = 0, alpha = 0.9,
          inherit.aes = FALSE
        )
    } else {
      p <- p +
        ggplot2::geom_boxplot(
          data = pts_df,
          ggplot2::aes(x = .data$Detector, y = .data$y_val, fill = .data$Group),
          position = ggplot2::position_dodge(width = dodge_w),
          width = 0.65, outlier.shape = NA, alpha = 0.65, color = "#1E293B", linewidth = 0.45,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_point(
          data = pts_df,
          ggplot2::aes(x = .data$Detector, y = .data$y_val, fill = .data$Group, group = .data$Group),
          position = ggplot2::position_jitterdodge(jitter.width = 0.12, dodge.width = dodge_w),
          shape = 21, color = "#0F172A", size = 1.9, stroke = 0.4, alpha = 0.9,
          inherit.aes = FALSE
        )
    }
  }

  # Optional significance stars vs control_group
  if (isTRUE(show_signif) && !is.null(pairwise_stats) && nrow(pairwise_stats) > 0L && !is.null(control_group) && nzchar(control_group)) {
    ctrl_pw <- pairwise_stats %>%
      dplyr::filter(.data$group1 == control_group | .data$group2 == control_group) %>%
      dplyr::mutate(
        target_group = ifelse(.data$group1 == control_group, as.character(.data$group2), as.character(.data$group1)),
        star_lbl = ifelse(.data$signif %in% c("*", "**", "***", "****"), .data$signif, "")
      ) %>%
      dplyr::select("Detector", Group_chr = "target_group", "star_lbl") %>%
      dplyr::distinct(.data$Detector, .data$Group_chr, .keep_all = TRUE)

    pts_max <- pts_df %>%
      dplyr::group_by(.data$Detector, .data$Group) %>%
      dplyr::summarise(pts_top = max(.data$y_val, na.rm = TRUE), .groups = "drop")

    gene_spans <- pts_df %>%
      dplyr::group_by(.data$Detector) %>%
      dplyr::summarise(
        span = max(c(.data$y_val, ref_line), na.rm = TRUE) - min(c(.data$y_val, ref_line), na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(span = ifelse(.data$span <= 0 | !is.finite(.data$span), 1, .data$span))

    # Keep every (Detector, Group) slot so position_dodge aligns stars accurately in grouped mode
    signif_df <- sum_df %>%
      dplyr::mutate(Group_chr = as.character(.data$Group)) %>%
      dplyr::left_join(pts_max, by = c("Detector", "Group")) %>%
      dplyr::left_join(gene_spans, by = "Detector") %>%
      dplyr::left_join(ctrl_pw, by = c("Detector", "Group_chr")) %>%
      dplyr::mutate(
        star_lbl = dplyr::coalesce(.data$star_lbl, ""),
        top_ref = if (geom_type == "bar_only") {
          pmax(.data$ymax, ref_line, na.rm = TRUE)
        } else {
          pmax(.data$ymax, .data$pts_top, ref_line, na.rm = TRUE)
        },
        y_pos = .data$top_ref + 0.06 * dplyr::coalesce(.data$span, 1)
      )

    if (any(nzchar(signif_df$star_lbl))) {
      if (layout_mode == "faceted") {
        p <- p + ggplot2::geom_text(
          data = signif_df,
          ggplot2::aes(x = .data$Group, y = .data$y_pos, label = .data$star_lbl),
          size = max(3.5, base_size * 0.34),
          fontface = "bold",
          color = "#0F172A",
          vjust = 0,
          inherit.aes = FALSE
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = signif_df,
          ggplot2::aes(x = .data$Detector, y = .data$y_pos, label = .data$star_lbl, group = .data$Group),
          position = ggplot2::position_dodge(width = dodge_w),
          size = max(3.5, base_size * 0.34),
          fontface = "bold",
          color = "#0F172A",
          vjust = 0,
          inherit.aes = FALSE
        )
      }
    }
  }

  p <- p +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.16))) +
    ggplot2::labs(
      x = NULL,
      y = y_label,
      fill = "Group",
      title = "Relative Gene Expression",
      caption = if (isTRUE(show_signif) && !is.null(control_group) && nzchar(control_group)) {
        sprintf("Stars indicate significance vs %s (* p < 0.05, ** p < 0.01, *** p < 0.001, **** p < 0.0001)", control_group)
      } else {
        NULL
      }
    ) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.caption = ggplot2::element_text(color = "#475569", size = base_size * 0.78),
      panel.grid.major.y = ggplot2::element_line(color = "#E2E8F0", linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.4),
      strip.text = ggplot2::element_text(face = "bold", color = "#0F172A"),
      axis.text.x = ggplot2::element_text(angle = 28, hjust = 1),
      legend.position = if (layout_mode == "faceted") "none" else "top"
    )

  if (layout_mode == "faceted") {
    p <- p + ggplot2::facet_wrap(~ Detector, scales = if (isTRUE(free_y)) "free_y" else "fixed")
  }

  p
}
