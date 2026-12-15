# R/qpcr_stats.R
# Statistical testing on ΔCt values: normality checks, 1-way/2-way parametric & non-parametric tests, and FDR.

#' Convert numeric p-values into significance star notation.
#'
#' @param p Numeric vector of p-values.
#' @return Character vector (`"****"`, `"***"`, `"**"`, `"*"`, `"ns"`, or `""` for `NA`).
p_to_stars <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.0001 ~ "****",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

#' Run Shapiro-Wilk normality tests per gene and group on ΔCt values.
#'
#' @param sample_data Active biological sample tibble containing Detector, Group, deltaCt.
#' @return Tidy tibble of Shapiro-Wilk results.
run_normality_checks <- function(sample_data) {
  df <- sample_data %>%
    dplyr::filter(!is.na(.data$deltaCt), !is.na(.data$Group))

  if (nrow(df) == 0L) {
    return(dplyr::tibble(
      Detector = character(), Group = character(), n = integer(),
      W = numeric(), p_value = numeric(), normal_pass = logical()
    ))
  }

  df %>%
    dplyr::group_by(.data$Detector, .data$Group) %>%
    dplyr::group_modify(function(sub, keys) {
      vals <- sub$deltaCt[!is.na(sub$deltaCt)]
      n <- length(vals)
      if (n >= 3L && n <= 5000L && length(unique(vals)) > 1L) {
        res <- tryCatch(stats::shapiro.test(vals), error = function(e) NULL)
        if (!is.null(res)) {
          return(dplyr::tibble(
            n = n,
            W = unname(res$statistic),
            p_value = res$p.value,
            normal_pass = res$p.value >= 0.05
          ))
        }
      }
      dplyr::tibble(
        n = n,
        W = NA_real_,
        p_value = NA_real_,
        normal_pass = NA
      )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(Group = as.character(.data$Group))
}

#' Safely split TukeyHSD contrast strings using known group levels.
#' @keywords internal
split_tukey_contrast <- function(contrasts, group_levels) {
  # Build lookup of all possible "lvl1-lvl2" pairs
  pair_map <- list()
  for (g1 in group_levels) {
    for (g2 in group_levels) {
      if (g1 != g2) {
        pair_map[[paste0(g1, "-", g2)]] <- c(g1, g2)
      }
    }
  }

  g1_out <- character(length(contrasts))
  g2_out <- character(length(contrasts))
  for (i in seq_along(contrasts)) {
    hit <- pair_map[[contrasts[i]]]
    if (!is.null(hit)) {
      g1_out[i] <- hit[1L]
      g2_out[i] <- hit[2L]
    } else {
      parts <- strsplit(contrasts[i], "-", fixed = TRUE)[[1L]]
      g1_out[i] <- parts[1L]
      g2_out[i] <- if (length(parts) >= 2L) paste(parts[-1L], collapse = "-") else NA_character_
    }
  }
  list(group1 = g1_out, group2 = g2_out)
}

#' Run statistical comparisons on ΔCt per target gene.
#'
#' @param sample_data Active sample-level tibble with Detector, Group, deltaCt (and optional factor columns).
#' @param design_mode `"one_way"` or `"two_way"`.
#' @param parametric Logical; TRUE for t-test / ANOVA, FALSE for Wilcoxon / Kruskal-Wallis.
#' @param factor1 Column name for first factor in `"two_way"` mode.
#' @param factor2 Column name for second factor in `"two_way"` mode.
#' @param adjust_fdr Logical; apply Benjamini-Hochberg FDR across genes per omnibus term.
#' @return List with `omnibus`, `pairwise`, `normality`, and `test_label`.
run_qpcr_stats <- function(sample_data,
                           design_mode = c("one_way", "two_way"),
                           parametric = TRUE,
                           factor1 = NULL,
                           factor2 = NULL,
                           adjust_fdr = TRUE) {
  design_mode <- match.arg(design_mode)
  normality_tbl <- run_normality_checks(sample_data)

  empty_omnibus <- dplyr::tibble(
    Detector = character(), term = character(), df = numeric(),
    statistic = numeric(), p_value = numeric(), p_adj_fdr = numeric(), signif = character()
  )
  empty_pairwise <- dplyr::tibble(
    Detector = character(), contrast = character(), group1 = character(),
    group2 = character(), estimate = numeric(), conf.low = numeric(),
    conf.high = numeric(), p_adj = numeric(), signif = character()
  )

  valid_df <- sample_data %>%
    dplyr::filter(!is.na(.data$deltaCt), !is.na(.data$Group)) %>%
    dplyr::mutate(Group = droplevels(factor(.data$Group)))

  if (nrow(valid_df) == 0L) {
    return(list(
      omnibus = empty_omnibus,
      pairwise = empty_pairwise,
      normality = normality_tbl,
      test_label = "No valid ΔCt observations for statistical testing"
    ))
  }

  has_enough_reps <- valid_df %>%
    dplyr::count(.data$Detector, .data$Group) %>%
    dplyr::group_by(.data$Detector) %>%
    dplyr::summarise(ok_groups = sum(.data$n >= 2L), .groups = "drop") %>%
    dplyr::filter(.data$ok_groups >= 2L) %>%
    nrow() > 0L

  if (!has_enough_reps) {
    return(list(
      omnibus = empty_omnibus,
      pairwise = empty_pairwise,
      normality = normality_tbl,
      test_label = "Statistical testing skipped: at least 2 groups with >= 2 biological replicates are required"
    ))
  }

  can_two_way <- design_mode == "two_way" &&
    !is.null(factor1) && !is.null(factor2) &&
    nzchar(factor1) && nzchar(factor2) &&
    factor1 != factor2 &&
    all(c(factor1, factor2) %in% colnames(valid_df))

  if (design_mode == "two_way" && !can_two_way) {
    design_mode <- "one_way"
  }

  genes <- unique(valid_df$Detector)
  omnibus_list <- list()
  pairwise_list <- list()
  n_groups_observed <- integer(0)

  for (g in genes) {
    sub <- valid_df %>% dplyr::filter(.data$Detector == g)
    sub$Group <- droplevels(factor(sub$Group))
    grps <- levels(sub$Group)
    if (length(grps) < 2L) next

    # Ensure at least 2 groups have >= 2 biological replicates
    grp_counts <- table(sub$Group)
    if (sum(grp_counts >= 2L) < 2L) next
    n_groups_observed <- c(n_groups_observed, length(grps))

    if (design_mode == "two_way") {
      sub[[factor1]] <- droplevels(factor(sub[[factor1]]))
      sub[[factor2]] <- droplevels(factor(sub[[factor2]]))
      if (nlevels(sub[[factor1]]) < 2L || nlevels(sub[[factor2]]) < 2L) next

      f_str <- sprintf("deltaCt ~ `%s` * `%s`", factor1, factor2)
      fit <- tryCatch(stats::aov(stats::as.formula(f_str), data = sub), error = function(e) NULL)
      if (!is.null(fit)) {
        td <- broom::tidy(fit) %>%
          dplyr::filter(.data$term != "Residuals") %>%
          dplyr::mutate(
            Detector = g,
            term = gsub("`", "", .data$term, fixed = TRUE)
          ) %>%
          dplyr::select("Detector", "term", "df", "statistic", p_value = "p.value")
        omnibus_list[[length(omnibus_list) + 1L]] <- td
      }

      fit_grp <- tryCatch(stats::aov(deltaCt ~ Group, data = sub), error = function(e) NULL)
      if (!is.null(fit_grp)) {
        tuk <- tryCatch(broom::tidy(stats::TukeyHSD(fit_grp)), error = function(e) NULL)
        if (!is.null(tuk) && nrow(tuk) > 0L) {
          split_g <- split_tukey_contrast(tuk$contrast, grps)
          pw <- tuk %>%
            dplyr::transmute(
              Detector = g,
              contrast = .data$contrast,
              group1 = split_g$group1,
              group2 = split_g$group2,
              estimate = .data$estimate,
              conf.low = .data$conf.low,
              conf.high = .data$conf.high,
              p_adj = .data$adj.p.value
            )
          pairwise_list[[length(pairwise_list) + 1L]] <- pw
        }
      }
    } else if (length(grps) == 2L) {
      # Two-group comparison
      if (parametric) {
        res <- tryCatch(stats::t.test(deltaCt ~ Group, data = sub), error = function(e) NULL)
        if (!is.null(res)) {
          g1 <- grps[1L]
          g2 <- grps[2L]
          est_diff <- unname(res$estimate[1L] - res$estimate[2L])
          omnibus_list[[length(omnibus_list) + 1L]] <- dplyr::tibble(
            Detector = g,
            term = paste(g1, "vs", g2),
            df = unname(res$parameter),
            statistic = unname(res$statistic),
            p_value = res$p.value
          )
          pairwise_list[[length(pairwise_list) + 1L]] <- dplyr::tibble(
            Detector = g,
            contrast = paste0(g1, "-", g2),
            group1 = g1,
            group2 = g2,
            estimate = est_diff,
            conf.low = res$conf.int[1L],
            conf.high = res$conf.int[2L],
            p_adj = res$p.value
          )
        }
      } else {
        res <- tryCatch(stats::wilcox.test(deltaCt ~ Group, data = sub, exact = FALSE), error = function(e) NULL)
        if (!is.null(res)) {
          g1 <- grps[1L]
          g2 <- grps[2L]
          est_diff <- stats::median(sub$deltaCt[sub$Group == g1], na.rm = TRUE) -
            stats::median(sub$deltaCt[sub$Group == g2], na.rm = TRUE)
          omnibus_list[[length(omnibus_list) + 1L]] <- dplyr::tibble(
            Detector = g,
            term = paste(g1, "vs", g2),
            df = NA_real_,
            statistic = unname(res$statistic),
            p_value = res$p.value
          )
          pairwise_list[[length(pairwise_list) + 1L]] <- dplyr::tibble(
            Detector = g,
            contrast = paste0(g1, "-", g2),
            group1 = g1,
            group2 = g2,
            estimate = est_diff,
            conf.low = NA_real_,
            conf.high = NA_real_,
            p_adj = res$p.value
          )
        }
      }
    } else {
      # >2 groups comparison
      if (parametric) {
        fit <- tryCatch(stats::aov(deltaCt ~ Group, data = sub), error = function(e) NULL)
        if (!is.null(fit)) {
          td <- broom::tidy(fit) %>%
            dplyr::filter(.data$term != "Residuals") %>%
            dplyr::transmute(
              Detector = g,
              term = .data$term,
              df = .data$df,
              statistic = .data$statistic,
              p_value = .data$p.value
            )
          omnibus_list[[length(omnibus_list) + 1L]] <- td

          tuk <- tryCatch(broom::tidy(stats::TukeyHSD(fit)), error = function(e) NULL)
          if (!is.null(tuk) && nrow(tuk) > 0L) {
            split_g <- split_tukey_contrast(tuk$contrast, grps)
            pw <- tuk %>%
              dplyr::transmute(
                Detector = g,
                contrast = .data$contrast,
                group1 = split_g$group1,
                group2 = split_g$group2,
                estimate = .data$estimate,
                conf.low = .data$conf.low,
                conf.high = .data$conf.high,
                p_adj = .data$adj.p.value
              )
            pairwise_list[[length(pairwise_list) + 1L]] <- pw
          }
        }
      } else {
        kres <- tryCatch(stats::kruskal.test(deltaCt ~ Group, data = sub), error = function(e) NULL)
        if (!is.null(kres)) {
          omnibus_list[[length(omnibus_list) + 1L]] <- dplyr::tibble(
            Detector = g,
            term = "Group",
            df = unname(kres$parameter),
            statistic = unname(kres$statistic),
            p_value = kres$p.value
          )
        }
        pw_res <- tryCatch(
          stats::pairwise.wilcox.test(sub$deltaCt, sub$Group, p.adjust.method = "BH", exact = FALSE),
          error = function(e) NULL
        )
        if (!is.null(pw_res) && !is.null(pw_res$p.value)) {
          pmat <- pw_res$p.value
          pw_rows <- list()
          for (r in rownames(pmat)) {
            for (c_name in colnames(pmat)) {
              pv <- pmat[r, c_name]
              if (!is.na(pv)) {
                est_diff <- stats::median(sub$deltaCt[sub$Group == r], na.rm = TRUE) -
                  stats::median(sub$deltaCt[sub$Group == c_name], na.rm = TRUE)
                pw_rows[[length(pw_rows) + 1L]] <- dplyr::tibble(
                  Detector = g,
                  contrast = paste0(r, "-", c_name),
                  group1 = r,
                  group2 = c_name,
                  estimate = est_diff,
                  conf.low = NA_real_,
                  conf.high = NA_real_,
                  p_adj = pv
                )
              }
            }
          }
          if (length(pw_rows) > 0L) {
            pairwise_list[[length(pairwise_list) + 1L]] <- dplyr::bind_rows(pw_rows)
          }
        }
      }
    }
  }

  omnibus_df <- if (length(omnibus_list) > 0L) dplyr::bind_rows(omnibus_list) else empty_omnibus
  pairwise_df <- if (length(pairwise_list) > 0L) dplyr::bind_rows(pairwise_list) else empty_pairwise

  if (nrow(omnibus_df) > 0L) {
    if (isTRUE(adjust_fdr)) {
      omnibus_df <- omnibus_df %>%
        dplyr::group_by(.data$term) %>%
        dplyr::mutate(p_adj_fdr = stats::p.adjust(.data$p_value, method = "BH")) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(signif = p_to_stars(.data$p_adj_fdr))
    } else {
      omnibus_df <- omnibus_df %>%
        dplyr::mutate(
          p_adj_fdr = NA_real_,
          signif = p_to_stars(.data$p_value)
        )
    }
  }

  if (nrow(pairwise_df) > 0L) {
    pairwise_df <- pairwise_df %>%
      dplyr::mutate(signif = p_to_stars(.data$p_adj))
  }

  test_label <- if (design_mode == "two_way") {
    sprintf("Two-way ANOVA (%s * %s) on ΔCt + Tukey HSD", factor1, factor2)
  } else if (length(n_groups_observed) > 0L && all(n_groups_observed == 2L)) {
    if (parametric) "Welch's two-sample t-test on ΔCt" else "Mann-Whitney / Wilcoxon rank-sum test on ΔCt"
  } else {
    if (parametric) "One-way ANOVA on ΔCt + Tukey HSD" else "Kruskal-Wallis on ΔCt + BH-adjusted Wilcoxon"
  }

  list(
    omnibus = omnibus_df,
    pairwise = pairwise_df,
    normality = normality_tbl,
    test_label = test_label
  )
}
