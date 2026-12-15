# R/qpcr_io.R
# Tabular I/O, column standardization, and example/template datasets for shiny_qPCR v2.

#' Read CSV, TSV, or Excel files with automatic delimiter and decimal detection.
#'
#' @param path File path on disk.
#' @param filename Original filename (used for extension detection with Shiny temp paths).
#' @return A tibble with trimmed column names.
read_tabular_auto <- function(path, filename = basename(path)) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    stop("File does not exist: ", path)
  }

  ext <- tolower(tools::file_ext(filename))

  df <- if (ext %in% c("xlsx", "xls")) {
    readxl::read_excel(path, .name_repair = "minimal")
  } else if (ext %in% c("tsv", "txt")) {
    readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  } else {
    # Inspect the first non-empty lines to distinguish ';' vs ',' CSV exports
    lines <- readLines(path, n = 10L, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    header_sample <- paste(lines[seq_len(min(length(lines), 5L))], collapse = "\n")

    n_semi <- lengths(regmatches(header_sample, gregexpr(";", header_sample, fixed = TRUE)))
    n_comma <- lengths(regmatches(header_sample, gregexpr(",", header_sample, fixed = TRUE)))

    if (n_semi > n_comma) {
      # Use grouping_mark = "" so '.' decimals in a ';'-delimited file stay untouched
      readr::read_delim(
        path,
        delim = ";",
        locale = readr::locale(decimal_mark = ",", grouping_mark = ""),
        show_col_types = FALSE,
        progress = FALSE,
        trim_ws = TRUE
      )
    } else {
      readr::read_csv(
        path,
        show_col_types = FALSE,
        progress = FALSE,
        trim_ws = TRUE
      )
    }
  }

  df <- dplyr::as_tibble(df)
  colnames(df) <- trimws(colnames(df))
  df
}

#' Map a vector of column names case-insensitively against candidate aliases.
#' @keywords internal
match_col_alias <- function(col_names, aliases) {
  norm_cols <- tolower(trimws(col_names))
  idx <- match(tolower(aliases), norm_cols)
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0L) NULL else col_names[idx[1L]]
}

#' Coerce raw Ct values safely, handling European decimals and Undetermined strings.
#' @keywords internal
parse_ct_values <- function(x) {
  if (is.numeric(x)) {
    out <- as.numeric(x)
    out[!is.finite(out)] <- NA_real_
    return(list(values = out, n_undetermined = sum(is.na(out))))
  }

  raw_chr <- trimws(as.character(x))
  is_missing_token <- is.na(raw_chr) |
    !nzchar(raw_chr) |
    tolower(raw_chr) %in% c("undetermined", "n/a", "na", "nan", "-", "null")

  cleaned <- ifelse(is_missing_token, NA_character_, gsub(",", ".", raw_chr, fixed = TRUE))
  parsed <- suppressWarnings(as.numeric(cleaned))
  parsed[!is.finite(parsed)] <- NA_real_

  list(values = parsed, n_undetermined = sum(is.na(parsed)))
}

#' Standardize a raw qPCR data frame to Sample, Detector, Ct (plus optional Group & factor columns).
#'
#' Legacy `Task` / well-level metadata columns are ignored; reference genes are
#' selected directly in the UI.
#'
#' @param df Data frame or tibble read from user input.
#' @return Standardized tibble with attribute `n_undetermined`.
standardize_qpcr_data <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    stop("The qPCR data file is empty.")
  }

  cols <- colnames(df)
  sample_col <- match_col_alias(cols, c("sample", "sample name", "sample_name", "sampleid", "sample_id"))
  detector_col <- match_col_alias(cols, c("detector", "target", "target name", "target_name", "gene", "gene_name"))
  ct_col <- match_col_alias(cols, c("ct", "cq", "c_t", "c_q", "ct mean"))
  group_col <- match_col_alias(cols, c("group", "condition", "treatment"))

  missing <- c(
    if (is.null(sample_col)) "Sample",
    if (is.null(detector_col)) "Detector (or Target/Gene)",
    if (is.null(ct_col)) "Ct (or Cq)"
  )
  if (length(missing) > 0L) {
    stop(
      "Missing required column(s) in raw qPCR data: ",
      paste(missing, collapse = ", "),
      ". Found columns: ",
      paste(cols, collapse = ", ")
    )
  }

  ct_parsed <- parse_ct_values(df[[ct_col]])

  out <- dplyr::tibble(
    Sample = trimws(as.character(df[[sample_col]])),
    Detector = trimws(as.character(df[[detector_col]])),
    Ct = ct_parsed$values
  )

  if (!is.null(group_col)) {
    grp <- trimws(as.character(df[[group_col]]))
    grp[!nzchar(grp)] <- NA_character_
    out$Group <- grp

    ignored_meta <- c(
      "task", "role", "type", "well", "well position", "well_position",
      "plate", "reporter", "quencher", "comments", "notes"
    )
    used_cols <- c(sample_col, detector_col, ct_col, group_col)
    extra_cols <- setdiff(cols, used_cols)
    extra_cols <- extra_cols[!(tolower(trimws(extra_cols)) %in% ignored_meta)]

    for (ecol in extra_cols) {
      val <- df[[ecol]]
      if (is.character(val) || is.factor(val)) {
        val_chr <- trimws(as.character(val))
        val_chr[!nzchar(val_chr)] <- NA_character_
        out[[ecol]] <- val_chr
      } else {
        out[[ecol]] <- val
      }
    }
  }

  # Drop completely blank trailing rows while tracking undetermined Ct count accurately
  keep_rows <- !(
    (is.na(out$Sample) | !nzchar(out$Sample)) &
      (is.na(out$Detector) | !nzchar(out$Detector))
  )
  out <- out[keep_rows, , drop = FALSE]

  attr(out, "n_undetermined") <- sum(is.na(out$Ct))
  out
}

#' Extract sample-level design (Group and constant factor columns) from a combined raw table.
#'
#' @param raw_df Tibble returned by `standardize_qpcr_data()`.
#' @return Standardized design tibble, or `NULL` if `Group` is not present.
extract_design_from_raw <- function(raw_df) {
  if (is.null(raw_df) || !("Group" %in% colnames(raw_df))) {
    return(NULL)
  }

  candidate_cols <- setdiff(colnames(raw_df), c("Sample", "Detector", "Ct", "Group"))
  valid_factors <- character(0)

  for (col in candidate_cols) {
    per_sample_n <- raw_df %>%
      dplyr::filter(!is.na(.data$Sample) & nzchar(.data$Sample)) %>%
      dplyr::group_by(.data$Sample) %>%
      dplyr::summarise(
        n_uniq = {
          v <- .data[[col]]
          v <- v[!is.na(v)]
          if (is.character(v)) v <- v[nzchar(v)]
          length(unique(v))
        },
        .groups = "drop"
      )

    if (nrow(per_sample_n) > 0L && all(per_sample_n$n_uniq <= 1L)) {
      valid_factors <- c(valid_factors, col)
    }
  }

  raw_df %>%
    dplyr::select(dplyr::all_of(c("Sample", "Group", valid_factors))) %>%
    standardize_design_data()
}

#' Standardize a sample design data frame to Sample, Group, plus optional factor columns.
#'
#' @param df Data frame or tibble with sample-to-group mapping.
#' @return Standardized tibble deduplicated by Sample.
standardize_design_data <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    stop("The design file is empty.")
  }

  cols <- colnames(df)
  sample_col <- match_col_alias(cols, c("sample", "sample name", "sample_name", "sampleid", "sample_id"))
  group_col <- match_col_alias(cols, c("group", "condition", "treatment"))

  missing <- c(
    if (is.null(sample_col)) "Sample",
    if (is.null(group_col)) "Group (or Condition/Treatment)"
  )
  if (length(missing) > 0L) {
    stop(
      "Missing required column(s) in design file: ",
      paste(missing, collapse = ", "),
      ". Found columns: ",
      paste(cols, collapse = ", ")
    )
  }

  out <- df
  colnames(out)[colnames(out) == sample_col] <- "Sample"
  colnames(out)[colnames(out) == group_col] <- "Group"

  # Reorder so Sample and Group come first, preserving extra factor columns
  extra_cols <- setdiff(colnames(out), c("Sample", "Group"))
  out <- dplyr::select(out, dplyr::all_of(c("Sample", "Group", extra_cols)))

  out$Sample <- trimws(as.character(out$Sample))
  out$Group <- trimws(as.character(out$Group))
  out$Group[!nzchar(out$Group)] <- NA_character_

  for (col in extra_cols) {
    if (is.character(out[[col]]) || is.factor(out[[col]])) {
      vals <- trimws(as.character(out[[col]]))
      vals[!nzchar(vals)] <- NA_character_
      out[[col]] <- vals
    }
  }

  out <- dplyr::filter(out, !is.na(.data$Sample) & nzchar(.data$Sample))
  out <- dplyr::distinct(out, .data$Sample, .keep_all = TRUE)
  dplyr::as_tibble(out)
}

#' Generate a deterministic 2x2 factorial example dataset (with QC edge cases).
#'
#' @return A list with `raw_data`, `design`, and `default_endo`.
generate_example_data <- function() {
  set.seed(42)

  groups_meta <- dplyr::tribble(
    ~Group,   ~Genotype, ~Diet, ~prefix,
    "WT CD",  "WT",      "CD",  "WT_CD",
    "KO CD",  "KO",      "CD",  "KO_CD",
    "WT HFD", "WT",      "HFD", "WT_HFD",
    "KO HFD", "KO",      "HFD", "KO_HFD"
  )

  samples_list <- lapply(seq_len(nrow(groups_meta)), function(i) {
    g <- groups_meta[i, ]
    dplyr::tibble(
      Sample = sprintf("%s_%02d", g$prefix, 1:5),
      Group = g$Group,
      Genotype = g$Genotype,
      Diet = g$Diet
    )
  })
  bio_design <- dplyr::bind_rows(samples_list)

  # Target log2 fold changes (ddCt = -log2FC) per group relative to WT CD
  # Positive log2FC => lower deltaCt (higher expression)
  gene_specs <- list(
    Actb  = list(is_ref = TRUE,  base = 16.5, eff = c("WT CD" = 0,    "KO CD" = 0.05, "WT HFD" = -0.05, "KO HFD" = 0.02)),
    Gapdh = list(is_ref = TRUE,  base = 17.2, eff = c("WT CD" = 0,    "KO CD" = -0.04,"WT HFD" = 0.06,  "KO HFD" = 0.01)),
    Acadm = list(is_ref = FALSE, base = 20.4, eff = c("WT CD" = 0,    "KO CD" = -0.9, "WT HFD" = 1.1,   "KO HFD" = -0.5)),
    Cpt1a = list(is_ref = FALSE, base = 21.1, eff = c("WT CD" = 0,    "KO CD" = -1.2, "WT HFD" = 1.4,   "KO HFD" = -0.6)),
    Fasn  = list(is_ref = FALSE, base = 22.8, eff = c("WT CD" = 0,    "KO CD" = 0.7,  "WT HFD" = 1.8,   "KO HFD" = 2.6)),
    Scd1  = list(is_ref = FALSE, base = 19.8, eff = c("WT CD" = 0,    "KO CD" = 0.4,  "WT HFD" = 1.5,   "KO HFD" = 2.2)),
    G6pc  = list(is_ref = FALSE, base = 21.5, eff = c("WT CD" = 0,    "KO CD" = -0.3, "WT HFD" = 0.8,   "KO HFD" = 0.2)),
    Fkbp5 = list(is_ref = FALSE, base = 23.4, eff = c("WT CD" = 0,    "KO CD" = 1.2,  "WT HFD" = 0.3,   "KO HFD" = 1.9))
  )

  rows <- vector("list", nrow(bio_design) * length(gene_specs))
  k <- 1L
  for (s_idx in seq_len(nrow(bio_design))) {
    s_name <- bio_design$Sample[s_idx]
    grp <- bio_design$Group[s_idx]
    sample_shift <- stats::rnorm(1, mean = 0, sd = 0.18)

    for (g_name in names(gene_specs)) {
      spec <- gene_specs[[g_name]]
      bio_noise <- stats::rnorm(1, mean = 0, sd = if (spec$is_ref) 0.08 else 0.25)
      true_ct <- spec$base + sample_shift - spec$eff[[grp]] + bio_noise
      tech_cts <- round(true_ct + stats::rnorm(3, mean = 0, sd = 0.08), 4)

      rows[[k]] <- dplyr::tibble(
        Sample = s_name,
        Detector = g_name,
        Ct = as.character(tech_cts)
      )
      k <- k + 1L
    }
  }
  raw_bio <- dplyr::bind_rows(rows)

  # Inject 1 intentional technical outlier well (high SD) to showcase QC filtering
  outlier_idx <- which(raw_bio$Sample == "KO_CD_02" & raw_bio$Detector == "Cpt1a")
  if (length(outlier_idx) == 3L) {
    raw_bio$Ct[outlier_idx[3L]] <- as.character(round(as.numeric(raw_bio$Ct[outlier_idx[1L]]) + 3.4, 4))
  }

  # Inject 1 Undetermined Ct well
  undet_idx <- which(raw_bio$Sample == "WT_HFD_04" & raw_bio$Detector == "Fkbp5")
  if (length(undet_idx) == 3L) {
    raw_bio$Ct[undet_idx[2L]] <- "Undetermined"
  }

  # Add BLANK (NTC) control with 1 mild amplification alert and Undetermined otherwise
  blank_rows <- dplyr::bind_rows(lapply(names(gene_specs), function(g_name) {
    cts <- if (g_name == "Fasn") c("33.5", "Undetermined", "Undetermined") else rep("Undetermined", 3)
    dplyr::tibble(
      Sample = "BLANK",
      Detector = g_name,
      Ct = cts
    )
  }))

  raw_data <- dplyr::bind_rows(raw_bio, blank_rows)
  design <- dplyr::bind_rows(
    bio_design,
    dplyr::tibble(Sample = "BLANK", Group = "", Genotype = NA_character_, Diet = NA_character_)
  )

  list(raw_data = raw_data, design = design, default_endo = c("Actb", "Gapdh"))
}

#' Return minimal CSV templates for two-file and single-file workflows.
#'
#' @return Named list with `raw_template`, `design_template`, and `combined_template`.
get_template_data <- function() {
  raw_template <- dplyr::tribble(
    ~Sample, ~Detector, ~Ct,
    "WT_1",  "Actb",    "16.52",
    "WT_1",  "Actb",    "16.49",
    "WT_1",  "Actb",    "16.55",
    "WT_1",  "TargetA", "21.10",
    "WT_1",  "TargetA", "21.18",
    "WT_1",  "TargetA", "21.14",
    "KO_1",  "Actb",    "16.60",
    "KO_1",  "Actb",    "16.58",
    "KO_1",  "Actb",    "16.63",
    "KO_1",  "TargetA", "19.85",
    "KO_1",  "TargetA", "19.90",
    "KO_1",  "TargetA", "19.82",
    "BLANK", "TargetA", "Undetermined"
  )

  design_template <- dplyr::tribble(
    ~Sample, ~Group, ~Genotype, ~Diet,
    "WT_1",  "WT",   "WT",      "CD",
    "KO_1",  "KO",   "KO",      "CD",
    "BLANK", "",     NA_character_, NA_character_
  )

  combined_template <- dplyr::tribble(
    ~Sample, ~Detector, ~Ct,            ~Group, ~Genotype, ~Diet,
    "WT_1",  "Actb",    "16.52",        "WT",   "WT",      "CD",
    "WT_1",  "Actb",    "16.49",        "WT",   "WT",      "CD",
    "WT_1",  "Actb",    "16.55",        "WT",   "WT",      "CD",
    "WT_1",  "TargetA", "21.10",        "WT",   "WT",      "CD",
    "WT_1",  "TargetA", "21.18",        "WT",   "WT",      "CD",
    "WT_1",  "TargetA", "21.14",        "WT",   "WT",      "CD",
    "KO_1",  "Actb",    "16.60",        "KO",   "KO",      "CD",
    "KO_1",  "Actb",    "16.58",        "KO",   "KO",      "CD",
    "KO_1",  "Actb",    "16.63",        "KO",   "KO",      "CD",
    "KO_1",  "TargetA", "19.85",        "KO",   "KO",      "CD",
    "KO_1",  "TargetA", "19.90",        "KO",   "KO",      "CD",
    "KO_1",  "TargetA", "19.82",        "KO",   "KO",      "CD",
    "BLANK", "TargetA", "Undetermined", "",     NA_character_, NA_character_
  )

  list(
    raw_template = raw_template,
    design_template = design_template,
    combined_template = combined_template
  )
}
