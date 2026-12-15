# R/qpcr_math.R
# Technical replicate QC filtering, alert generation, and ΔCt / ΔΔCt / RQ normalization.

#' Filter technical replicate outliers using a configurable SD threshold.
#'
#' Only intervenes when a (Sample, Detector) group has >= 3 valid replicates AND
#' its initial SD exceeds `sd_threshold`. In that case, discards the single replicate
#' farthest from the group median.
#'
#' @param raw_df Standardized qPCR tibble with Sample, Detector, Ct.
#' @param sd_threshold Maximum acceptable technical SD (cycles) before discarding 1 outlier.
#' @return A list with `annotated_raw`, `discarded_table`, and `summary_ct`.
filter_technical_replicates <- function(raw_df, sd_threshold = 0.5) {
  if (is.null(raw_df) || nrow(raw_df) == 0L) {
    stop("Cannot filter technical replicates on an empty dataset.")
  }

  df <- raw_df %>%
    dplyr::mutate(.row_id = dplyr::row_number()) %>%
    dplyr::group_by(.data$Sample, .data$Detector) %>%
    dplyr::group_modify(function(grp, keys) {
      valid_idx <- which(!is.na(grp$Ct))
      n_valid <- length(valid_idx)
      init_mean <- if (n_valid > 0L) mean(grp$Ct[valid_idx]) else NA_real_
      init_sd <- if (n_valid >= 2L) stats::sd(grp$Ct[valid_idx]) else NA_real_
      med_ct <- if (n_valid > 0L) stats::median(grp$Ct[valid_idx]) else NA_real_

      grp$initial_mean <- init_mean
      grp$initial_sd <- init_sd
      grp$excluded_tech <- FALSE
      grp$Ct_clean <- grp$Ct
      grp$discard_reason <- NA_character_

      if (n_valid >= 3L && !is.na(init_sd) && init_sd > sd_threshold) {
        dists <- abs(grp$Ct[valid_idx] - med_ct)
        # which.max breaks ties by selecting the first occurrence
        worst_pos <- valid_idx[which.max(dists)]
        grp$excluded_tech[worst_pos] <- TRUE
        grp$Ct_clean[worst_pos] <- NA_real_
        grp$discard_reason[worst_pos] <- sprintf(
          "Initial SD = %.3f > %.2f (farthest from median %.2f)",
          init_sd, sd_threshold, med_ct
        )
      }
      grp
    }) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(.data$.row_id)

  discarded_table <- df %>%
    dplyr::filter(.data$excluded_tech) %>%
    dplyr::select(
      "Sample", "Detector", "Ct",
      "initial_mean", "initial_sd", "discard_reason"
    )

  summary_ct <- df %>%
    dplyr::group_by(.data$Sample, .data$Detector) %>%
    dplyr::summarise(
      avgCt = {
        vals <- .data$Ct_clean[!is.na(.data$Ct_clean)]
        if (length(vals) > 0L) mean(vals) else NA_real_
      },
      sdCt = {
        vals <- .data$Ct_clean[!is.na(.data$Ct_clean)]
        if (length(vals) >= 2L) stats::sd(vals) else NA_real_
      },
      n_reps = sum(!is.na(.data$Ct_clean)),
      n_discarded = sum(.data$excluded_tech),
      initial_sd = dplyr::first(.data$initial_sd),
      .groups = "drop"
    )

  annotated_raw <- dplyr::select(df, -".row_id")

  list(
    annotated_raw = annotated_raw,
    discarded_table = discarded_table,
    summary_ct = summary_ct
  )
}

#' Compute quality-control alerts across NTC/blank wells, technical SD, replicate count, and reference genes.
#'
#' @param raw_df Standardized raw qPCR tibble.
#' @param summary_ct Summary Ct tibble from `filter_technical_replicates()`.
#' @param design_df Standardized design tibble.
#' @param endo_genes Character vector of selected reference genes.
#' @param ntc_ct_threshold Alert threshold for NTC Ct values (default 35).
#' @param sd_threshold Technical SD threshold used for QC checks (default 0.5).
#' @return List with `alerts`, `n_undetermined`, `n_ntc_alerts`, `n_high_sd`.
compute_qc_alerts <- function(raw_df, summary_ct, design_df, endo_genes,
                              ntc_ct_threshold = 35, sd_threshold = 0.5) {
  n_undetermined <- attr(raw_df, "n_undetermined")
  if (is.null(n_undetermined)) {
    n_undetermined <- sum(is.na(raw_df$Ct))
  }

  ntc_regex <- "^(blanco|blank|ntc|water|h2o)([ _-].*)?$"
  design_blank_samples <- design_df$Sample[is.na(design_df$Group) | !nzchar(design_df$Group)]
  bio_samples <- design_df$Sample[!is.na(design_df$Group) & nzchar(design_df$Group)]

  merged <- summary_ct %>%
    dplyr::mutate(
      is_ntc = (.data$Sample %in% design_blank_samples) |
        (!(.data$Sample %in% design_df$Sample) & grepl(ntc_regex, .data$Sample, ignore.case = TRUE)),
      is_bio = .data$Sample %in% bio_samples
    )

  # 1. NTC amplification alerts
  ntc_hits <- merged %>%
    dplyr::filter(.data$is_ntc, !is.na(.data$avgCt), .data$avgCt < ntc_ct_threshold) %>%
    dplyr::transmute(
      Severity = "Warning",
      Category = "NTC Amplification",
      Sample = .data$Sample,
      Detector = .data$Detector,
      Detail = sprintf("Blank/NTC amplified at Ct = %.2f (< %.1f)", .data$avgCt, ntc_ct_threshold)
    )

  # 2. High residual technical SD alerts
  high_sd_hits <- merged %>%
    dplyr::filter(.data$is_bio, !is.na(.data$sdCt), .data$sdCt > sd_threshold) %>%
    dplyr::transmute(
      Severity = "Warning",
      Category = "High Technical SD",
      Sample = .data$Sample,
      Detector = .data$Detector,
      Detail = sprintf("Post-filter SD = %.3f > %.2f (n = %d)", .data$sdCt, sd_threshold, .data$n_reps)
    )

  # 3. Low replicate count alerts
  low_rep_hits <- merged %>%
    dplyr::filter(.data$is_bio, .data$n_reps < 2L) %>%
    dplyr::transmute(
      Severity = "Info",
      Category = "Low Replicate Count",
      Sample = .data$Sample,
      Detector = .data$Detector,
      Detail = sprintf("Only %d valid technical replicate(s)", .data$n_reps)
    )

  # 4. Reference gene stability across biological samples
  endo_stability_hits <- dplyr::tibble(
    Severity = character(), Category = character(),
    Sample = character(), Detector = character(), Detail = character()
  )
  if (length(endo_genes) > 0L) {
    endo_stats <- merged %>%
      dplyr::filter(.data$is_bio, .data$Detector %in% endo_genes, !is.na(.data$avgCt)) %>%
      dplyr::group_by(.data$Detector) %>%
      dplyr::summarise(
        endo_sd = if (dplyr::n() >= 2L) stats::sd(.data$avgCt) else NA_real_,
        .groups = "drop"
      ) %>%
      dplyr::filter(!is.na(.data$endo_sd), .data$endo_sd > 1.0)

    if (nrow(endo_stats) > 0L) {
      endo_stability_hits <- endo_stats %>%
        dplyr::transmute(
          Severity = "Warning",
          Category = "Reference Stability",
          Sample = "All biological samples",
          Detector = .data$Detector,
          Detail = sprintf("Reference gene SD across samples = %.2f (> 1.00 cycles)", .data$endo_sd)
        )
    }
  }

  alerts <- dplyr::bind_rows(ntc_hits, high_sd_hits, low_rep_hits, endo_stability_hits)

  list(
    alerts = alerts,
    n_undetermined = as.integer(n_undetermined),
    n_ntc_alerts = nrow(ntc_hits),
    n_high_sd = nrow(high_sd_hits)
  )
}

#' Compute normalized gene expression (ΔCt, ΔΔCt, Fold Change, log2FC) and group summaries.
#'
#' Supports multiple reference genes (arithmetic mean of reference Cts, equivalent to
#' geometric mean on the linear 2^-Ct scale) and both Livak (2^-ΔΔCt) and v1 (RQ / control mean RQ).
#'
#' @param summary_ct Summary Ct tibble from `filter_technical_replicates()`.
#' @param design_df Standardized design tibble.
#' @param endo_genes Character vector of reference gene names.
#' @param control_group Name of the calibrator/control group.
#' @param method Normalization method: `"livak"` or `"v1_rq"`.
#' @param excluded_samples Character vector of biological sample names to exclude.
#' @param group_order Optional character vector defining Group factor level order.
#' @return List with `sample_data`, `sample_data_all`, `group_summary`, and `endo_data`.
compute_expression <- function(summary_ct,
                               design_df,
                               endo_genes,
                               control_group,
                               method = c("livak", "v1_rq"),
                               excluded_samples = character(0),
                               group_order = NULL) {
  method <- match.arg(method)

  if (length(endo_genes) == 0L || all(!nzchar(endo_genes))) {
    stop("Please select at least one reference (endogenous) gene.")
  }

  bio_design <- design_df %>%
    dplyr::filter(!is.na(.data$Group) & nzchar(.data$Group))

  if (nrow(bio_design) == 0L) {
    stop("No biological samples with a valid Group found in the design table.")
  }

  bio_ct <- dplyr::inner_join(summary_ct, bio_design, by = "Sample")
  if (nrow(bio_ct) == 0L) {
    stop("No sample names match between the qPCR data and the design table.")
  }

  available_endo <- intersect(endo_genes, unique(bio_ct$Detector))
  if (length(available_endo) == 0L) {
    stop("Selected reference gene(s) were not found in the matched biological samples.")
  }

  # Reference normalization factor per Sample: mean of reference Cts (MIQE geometric mean on 2^-Ct)
  endo_per_sample <- bio_ct %>%
    dplyr::filter(.data$Detector %in% available_endo) %>%
    dplyr::group_by(.data$Sample) %>%
    dplyr::summarise(
      EndoCt = {
        vals <- .data$avgCt[!is.na(.data$avgCt)]
        if (length(vals) > 0L) mean(vals) else NA_real_
      },
      .groups = "drop"
    )

  # Build group factor levels (control_group first by default)
  observed_groups <- unique(bio_design$Group)
  if (!is.null(group_order) && length(group_order) > 0L) {
    valid_order <- intersect(group_order, observed_groups)
    remaining <- setdiff(observed_groups, valid_order)
    final_levels <- c(valid_order, remaining)
  } else {
    final_levels <- c(intersect(control_group, observed_groups), setdiff(observed_groups, control_group))
  }

  endo_data <- bio_ct %>%
    dplyr::filter(.data$Detector %in% available_endo) %>%
    dplyr::mutate(
      excluded_bio = .data$Sample %in% excluded_samples,
      Group = factor(.data$Group, levels = final_levels)
    )

  target_ct <- bio_ct %>%
    dplyr::filter(!(.data$Detector %in% available_endo))

  if (nrow(target_ct) == 0L) {
    stop("No target genes remain after excluding the selected reference gene(s).")
  }

  target_with_endo <- target_ct %>%
    dplyr::left_join(endo_per_sample, by = "Sample") %>%
    dplyr::mutate(
      deltaCt = .data$avgCt - .data$EndoCt,
      raw_RQ = 2^(-.data$deltaCt),
      excluded_bio = .data$Sample %in% excluded_samples
    )

  active_ctrl_rows <- target_with_endo %>%
    dplyr::filter(.data$Group == control_group, !.data$excluded_bio, !is.na(.data$deltaCt))

  if (nrow(active_ctrl_rows) == 0L) {
    stop(sprintf("Control group '%s' has no valid non-excluded biological samples.", control_group))
  }

  ctrl_refs <- target_with_endo %>%
    dplyr::filter(.data$Group == control_group, !.data$excluded_bio) %>%
    dplyr::group_by(.data$Detector) %>%
    dplyr::summarise(
      ctrl_mean_dCt = {
        vals <- .data$deltaCt[!is.na(.data$deltaCt)]
        if (length(vals) > 0L) mean(vals) else NA_real_
      },
      ctrl_mean_RQ = {
        vals <- .data$raw_RQ[!is.na(.data$raw_RQ)]
        if (length(vals) > 0L) mean(vals) else NA_real_
      },
      .groups = "drop"
    )

  sample_data_all <- target_with_endo %>%
    dplyr::left_join(ctrl_refs, by = "Detector") %>%
    dplyr::mutate(
      ddCt = .data$deltaCt - .data$ctrl_mean_dCt,
      FoldChange = if (method == "livak") {
        2^(-.data$ddCt)
      } else {
        .data$raw_RQ / .data$ctrl_mean_RQ
      },
      log2FC = if (method == "livak") {
        -.data$ddCt
      } else {
        ifelse(!is.na(.data$FoldChange) & .data$FoldChange > 0, log2(.data$FoldChange), NA_real_)
      },
      Group = factor(.data$Group, levels = final_levels)
    ) %>%
    dplyr::select(-"ctrl_mean_dCt", -"ctrl_mean_RQ")

  sample_data <- sample_data_all %>%
    dplyr::filter(!.data$excluded_bio)

  sem_fn <- function(x) {
    vals <- x[!is.na(x)]
    if (length(vals) >= 2L) stats::sd(vals) / sqrt(length(vals)) else NA_real_
  }

  group_summary <- sample_data %>%
    dplyr::group_by(.data$Detector, .data$Group) %>%
    dplyr::summarise(
      n = sum(!is.na(.data$deltaCt)),
      mean_dCt = if (sum(!is.na(.data$deltaCt)) > 0L) mean(.data$deltaCt, na.rm = TRUE) else NA_real_,
      sd_dCt = if (sum(!is.na(.data$deltaCt)) >= 2L) stats::sd(.data$deltaCt, na.rm = TRUE) else NA_real_,
      mean_FC = if (sum(!is.na(.data$FoldChange)) > 0L) mean(.data$FoldChange, na.rm = TRUE) else NA_real_,
      sd_FC = if (sum(!is.na(.data$FoldChange)) >= 2L) stats::sd(.data$FoldChange, na.rm = TRUE) else NA_real_,
      sem_FC = sem_fn(.data$FoldChange),
      mean_log2FC = if (sum(!is.na(.data$log2FC)) > 0L) mean(.data$log2FC, na.rm = TRUE) else NA_real_,
      sd_log2FC = if (sum(!is.na(.data$log2FC)) >= 2L) stats::sd(.data$log2FC, na.rm = TRUE) else NA_real_,
      sem_log2FC = sem_fn(.data$log2FC),
      .groups = "drop"
    )

  list(
    sample_data = sample_data,
    sample_data_all = sample_data_all,
    group_summary = group_summary,
    endo_data = endo_data
  )
}
