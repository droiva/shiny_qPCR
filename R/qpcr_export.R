# R/qpcr_export.R
# Multi-sheet Excel workbook export (with ZIP-of-CSVs fallback if openxlsx is unavailable).

#' Check whether the openxlsx package is available.
#' @return Logical.
has_openxlsx <- function() {
  requireNamespace("openxlsx", quietly = TRUE)
}

#' Export all qPCR results, statistics, QC logs, and analysis metadata.
#'
#' Writes a styled multi-sheet `.xlsx` workbook when `openxlsx` is installed,
#' or a ZIP archive of CSV files otherwise.
#'
#' @param file Output file path.
#' @param expr_res List returned by `compute_expression()`.
#' @param stats_res List returned by `run_qpcr_stats()`.
#' @param qc_res List returned by `compute_qc_alerts()`.
#' @param tech_res List returned by `filter_technical_replicates()`.
#' @param metadata_df Data frame / tibble summarizing analysis parameters.
export_results_workbook <- function(file, expr_res, stats_res, qc_res, tech_res, metadata_df) {
  sheets <- list(
    Group_Summary = expr_res$group_summary,
    Sample_Data = expr_res$sample_data,
    Stats_Omnibus = stats_res$omnibus,
    Stats_Pairwise = stats_res$pairwise,
    Normality = stats_res$normality,
    QC_Discarded = tech_res$discarded_table,
    QC_Alerts = qc_res$alerts,
    Metadata = metadata_df
  )

  if (has_openxlsx()) {
    wb <- openxlsx::createWorkbook()
    header_style <- openxlsx::createStyle(
      fgFill = "#0F766E",
      fontColour = "#FFFFFF",
      textDecoration = "bold",
      halign = "left",
      valign = "center",
      border = "Bottom"
    )

    for (sheet_name in names(sheets)) {
      df <- as.data.frame(sheets[[sheet_name]])
      openxlsx::addWorksheet(wb, sheetName = sheet_name)
      openxlsx::writeData(wb, sheet = sheet_name, x = df, headerStyle = header_style)
      openxlsx::freezePane(wb, sheet = sheet_name, firstRow = TRUE)
      if (ncol(df) > 0L) {
        openxlsx::setColWidths(wb, sheet = sheet_name, cols = seq_len(ncol(df)), widths = "auto")
      }
    }

    openxlsx::saveWorkbook(wb, file = file, overwrite = TRUE)
  } else {
    tmp_dir <- tempfile("qpcr_export_")
    dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

    csv_paths <- character(length(sheets))
    for (i in seq_along(sheets)) {
      nm <- names(sheets)[i]
      p <- file.path(tmp_dir, paste0(nm, ".csv"))
      utils::write.csv(as.data.frame(sheets[[nm]]), file = p, row.names = FALSE)
      csv_paths[i] <- p
    }
    utils::zip(zipfile = file, files = csv_paths, flags = "-j")
  }

  invisible(file)
}
