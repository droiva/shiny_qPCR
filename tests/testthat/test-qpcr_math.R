# tests/testthat/test-qpcr_math.R
library(testthat)
library(dplyr)
library(ggplot2)
library(plotly)

# Source R modules relative to project root
proj_root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
for (f in sort(list.files(file.path(proj_root, "R"), pattern = "\\.R$", full.names = TRUE))) {
  source(f)
}

test_that("technical replicate filter preserves tight triplicates and removes true outliers", {
  raw <- tibble(
    Sample = c(rep("S1", 3), rep("S2", 3)),
    Detector = c(rep("Cpt1a", 3), rep("Cpt1a", 3)),
    Ct = c(17.937, 17.952, 17.962, 17.9, 18.0, 21.5)
  )

  res <- filter_technical_replicates(raw, sd_threshold = 0.5)

  # S1 has SD ~ 0.0125 <= 0.5 -> nothing discarded
  s1_sum <- res$summary_ct %>% filter(Sample == "S1")
  expect_equal(s1_sum$n_reps, 3L)
  expect_equal(s1_sum$n_discarded, 0L)
  expect_equal(s1_sum$avgCt, mean(c(17.937, 17.952, 17.962)), tolerance = 1e-6)

  # S2 has initial SD > 0.5 -> 21.5 discarded
  s2_sum <- res$summary_ct %>% filter(Sample == "S2")
  expect_equal(s2_sum$n_reps, 2L)
  expect_equal(s2_sum$n_discarded, 1L)
  expect_equal(s2_sum$avgCt, mean(c(17.9, 18.0)), tolerance = 1e-6)

  expect_equal(nrow(res$discarded_table), 1L)
  expect_equal(res$discarded_table$Sample, "S2")
  expect_equal(res$discarded_table$Ct, 21.5)
})

test_that("multi-endogenous normalization averages reference Cts without duplicating rows", {
  summary_ct <- tibble(
    Sample = rep(c("WT1", "WT2", "KO1", "KO2"), each = 3),
    Detector = rep(c("Actb", "Gapdh", "GeneA"), times = 4),
    avgCt = c(
      16.0, 18.0, 20.0, # WT1: EndoCt = 17.0, dCt = 3.0
      16.4, 17.6, 20.0, # WT2: EndoCt = 17.0, dCt = 3.0
      16.0, 18.0, 19.0, # KO1: EndoCt = 17.0, dCt = 2.0
      16.2, 17.8, 19.0  # KO2: EndoCt = 17.0, dCt = 2.0
    ),
    sdCt = 0.05,
    n_reps = 3L,
    n_discarded = 0L,
    initial_sd = 0.05
  )

  design <- tibble(
    Sample = c("WT1", "WT2", "KO1", "KO2"),
    Group = c("WT", "WT", "KO", "KO")
  )

  res <- compute_expression(
    summary_ct = summary_ct,
    design_df = design,
    endo_genes = c("Actb", "Gapdh"),
    control_group = "WT",
    method = "livak"
  )

  # Exactly 4 rows (1 per sample for GeneA) - no duplication
  expect_equal(nrow(res$sample_data), 4L)
  expect_true(all(res$sample_data$EndoCt == 17.0))

  ko_fc <- res$sample_data %>% filter(Group == "KO") %>% pull(FoldChange)
  expect_equal(ko_fc, c(2, 2), tolerance = 1e-6)
})

test_that("livak and v1_rq methods produce expected hand-verified values", {
  summary_ct <- tibble(
    Sample = c("C1", "C1", "C2", "C2", "T1", "T1", "T2", "T2"),
    Detector = rep(c("Ref", "GeneX"), 4),
    avgCt = c(
      15.0, 18.0, # C1 dCt = 3
      15.0, 20.0, # C2 dCt = 5 -> mean dCt = 4; raw_RQ = 2^-3=0.125, 2^-5=0.03125 -> mean RQ = 0.078125
      15.0, 17.0, # T1 dCt = 2 -> ddCt = -2 -> livak FC = 4; raw_RQ = 0.25 -> v1_rq = 0.25/0.078125 = 3.2
      15.0, 17.0  # T2 dCt = 2
    ),
    sdCt = 0.05, n_reps = 3L, n_discarded = 0L, initial_sd = 0.05
  )
  design <- tibble(Sample = c("C1", "C2", "T1", "T2"), Group = c("Ctrl", "Ctrl", "Trt", "Trt"))

  livak_res <- compute_expression(summary_ct, design, "Ref", "Ctrl", method = "livak")
  v1_res <- compute_expression(summary_ct, design, "Ref", "Ctrl", method = "v1_rq")

  expect_equal(livak_res$sample_data %>% filter(Sample == "T1") %>% pull(FoldChange), 4.0, tolerance = 1e-6)
  expect_equal(livak_res$sample_data %>% filter(Sample == "T1") %>% pull(log2FC), 2.0, tolerance = 1e-6)
  expect_equal(v1_res$sample_data %>% filter(Sample == "T1") %>% pull(FoldChange), 3.2, tolerance = 1e-6)
})

test_that("sample exclusion removes biological outlier from stats/summary and control calibrator", {
  ex <- generate_example_data()
  raw <- standardize_qpcr_data(ex$raw_data)
  des <- standardize_design_data(ex$design)
  tech <- filter_technical_replicates(raw, sd_threshold = 0.5)

  res <- compute_expression(
    summary_ct = tech$summary_ct,
    design_df = des,
    endo_genes = c("Actb", "Gapdh"),
    control_group = "WT CD",
    excluded_samples = c("WT_CD_01", "KO_CD_03")
  )

  expect_false("WT_CD_01" %in% res$sample_data$Sample)
  expect_false("KO_CD_03" %in% res$sample_data$Sample)
  expect_true("WT_CD_01" %in% res$sample_data_all$Sample)
  expect_equal(res$group_summary %>% filter(Group == "WT CD", Detector == "Acadm") %>% pull(n), 4L)
})

test_that("QC alerts detect NTC amplification and Undetermined Ct coercion", {
  raw_input <- tibble(
    Sample = c("S1", "S1", "S1", "BLANK", "BLANK"),
    Detector = c("Actb", "GeneA", "GeneB", "GeneA", "GeneB"),
    Ct = c("16.5", "20.1", "Undetermined", "32.4", "Undetermined")
  )
  raw <- standardize_qpcr_data(raw_input)
  expect_equal(attr(raw, "n_undetermined"), 2L)

  des <- standardize_design_data(tibble(Sample = c("S1", "BLANK"), Group = c("WT", "")))
  tech <- filter_technical_replicates(raw, sd_threshold = 0.5)
  qc <- compute_qc_alerts(raw, tech$summary_ct, des, endo_genes = "Actb", ntc_ct_threshold = 35)

  expect_equal(qc$n_undetermined, 2L)
  expect_equal(qc$n_ntc_alerts, 1L)
  expect_true(any(qc$alerts$Category == "NTC Amplification" & qc$alerts$Detector == "GeneA"))
})

test_that("CSV auto-detection handles semicolon/comma-decimal and comma/dot-decimal formats", {
  tmp_eu <- tempfile(fileext = ".csv")
  tmp_us <- tempfile(fileext = ".csv")
  on.exit(unlink(c(tmp_eu, tmp_us)), add = TRUE)

  writeLines(c(
    "Sample;Detector;Task;Ct",
    "WT_1;Actb;ENDO;16,52",
    "WT_1;Acadm;Target;21,15"
  ), tmp_eu)

  writeLines(c(
    "Sample,Detector,Task,Ct",
    "WT_1,Actb,ENDO,16.52",
    "WT_1,Acadm,Target,21.15"
  ), tmp_us)

  eu_df <- standardize_qpcr_data(read_tabular_auto(tmp_eu, "eu_export.csv"))
  us_df <- standardize_qpcr_data(read_tabular_auto(tmp_us, "us_export.csv"))

  expect_equal(eu_df$Ct, c(16.52, 21.15), tolerance = 1e-6)
  expect_equal(us_df$Ct, c(16.52, 21.15), tolerance = 1e-6)
})

test_that("legacy Task column is ignored and single-file combined uploads preserve factorial design columns", {
  ex <- generate_example_data()
  # Simulate legacy file with Task column AND combined single-file with Group, Genotype, Diet
  combined <- ex$raw_data %>%
    mutate(Task = ifelse(Detector %in% c("Actb", "Gapdh"), "ENDO", "Target")) %>%
    left_join(ex$design, by = "Sample")

  std_raw <- standardize_qpcr_data(combined)
  expect_false("Task" %in% colnames(std_raw))
  expect_true(all(c("Group", "Genotype", "Diet") %in% colnames(std_raw)))

  extracted_design <- extract_design_from_raw(std_raw)
  expect_true(all(c("Sample", "Group", "Genotype", "Diet") %in% colnames(extracted_design)))
  expect_equal(nrow(extracted_design), nrow(ex$design))

  clean_raw <- std_raw %>% select("Sample", "Detector", "Ct")
  tech <- filter_technical_replicates(clean_raw, sd_threshold = 0.5)
  expr <- compute_expression(tech$summary_ct, extracted_design, c("Actb", "Gapdh"), "WT CD")
  s_2way <- run_qpcr_stats(
    expr$sample_data,
    design_mode = "two_way",
    parametric = TRUE,
    factor1 = "Genotype",
    factor2 = "Diet"
  )
  expect_true(all(c("Genotype", "Diet", "Genotype:Diet") %in% s_2way$omnibus$term))
})

test_that("statistical tests cover 1-way (2 & >2 groups), non-parametric, and 2-way ANOVA", {
  ex <- generate_example_data()
  raw <- standardize_qpcr_data(ex$raw_data)
  des <- standardize_design_data(ex$design)
  tech <- filter_technical_replicates(raw, sd_threshold = 0.5)
  expr <- compute_expression(tech$summary_ct, des, c("Actb", "Gapdh"), "WT CD")

  # 1-way >2 groups parametric & non-parametric
  s1_p <- run_qpcr_stats(expr$sample_data, design_mode = "one_way", parametric = TRUE)
  s1_np <- run_qpcr_stats(expr$sample_data, design_mode = "one_way", parametric = FALSE)
  expect_true(nrow(s1_p$omnibus) == 6L)
  expect_true(nrow(s1_p$pairwise) > 0L)
  expect_true(nrow(s1_np$omnibus) == 6L)
  expect_true(nrow(s1_np$pairwise) > 0L)

  # 1-way 2 groups parametric & non-parametric
  two_grp_df <- expr$sample_data %>% filter(Group %in% c("WT CD", "KO CD"))
  s2_p <- run_qpcr_stats(two_grp_df, design_mode = "one_way", parametric = TRUE)
  s2_np <- run_qpcr_stats(two_grp_df, design_mode = "one_way", parametric = FALSE)
  expect_true(grepl("t-test", s2_p$test_label))
  expect_true(grepl("Wilcoxon", s2_np$test_label))
  expect_equal(nrow(s2_p$pairwise), 6L)
  expect_equal(nrow(s2_np$pairwise), 6L)

  # 2-way ANOVA (Genotype * Diet)
  s_2way <- run_qpcr_stats(
    expr$sample_data,
    design_mode = "two_way",
    parametric = TRUE,
    factor1 = "Genotype",
    factor2 = "Diet"
  )
  expect_true(all(c("Genotype", "Diet", "Genotype:Diet") %in% s_2way$omnibus$term))
  expect_true(nrow(s_2way$normality) > 0L)
})

test_that("publication and interactive plots render cleanly across all layout/geom/scale options", {
  ex <- generate_example_data()
  raw <- standardize_qpcr_data(ex$raw_data)
  des <- standardize_design_data(ex$design)
  tech <- filter_technical_replicates(raw, sd_threshold = 0.5)
  expr <- compute_expression(tech$summary_ct, des, c("Actb", "Gapdh"), "WT CD", excluded_samples = "KO_CD_01")
  stats <- run_qpcr_stats(expr$sample_data, design_mode = "one_way", parametric = TRUE)

  for (gm in c("bar_points", "box_points", "bar_only")) {
    for (ys in c("linear", "log2")) {
      for (lm in c("faceted", "grouped")) {
        p <- plot_expression_pub(
          group_summary = expr$group_summary,
          sample_data = expr$sample_data,
          pairwise_stats = stats$pairwise,
          control_group = "WT CD",
          geom_type = gm,
          y_scale = ys,
          layout_mode = lm,
          palette = "okabe_ito",
          show_signif = TRUE
        )
        expect_s3_class(p, "ggplot")
        # Build plot data to confirm no ggplot2 layer/aesthetic errors
        expect_no_error(ggplot2::ggplot_build(p))
      }
    }
  }

  p_endo <- plot_endogenous_plotly(expr$endo_data)
  p_out <- plot_outliers_plotly(expr$sample_data_all, y_metric = "FoldChange")
  expect_s3_class(p_endo, "plotly")
  expect_s3_class(p_out, "plotly")
})

test_that("n=1 biological replicate per group skips stats cleanly and still plots", {
  summary_ct <- tibble(
    Sample = rep(c("S1", "S2", "S3"), each = 2),
    Detector = rep(c("Actb", "GeneA"), times = 3),
    avgCt = c(16.0, 20.0, 16.2, 19.0, 16.1, 21.0),
    sdCt = 0.05,
    n_reps = 3L,
    n_discarded = 0L,
    initial_sd = 0.05
  )
  design <- tibble(
    Sample = c("S1", "S2", "S3"),
    Group = c("Ctrl", "Trt1", "Trt2")
  )

  expr <- compute_expression(summary_ct, design, endo_genes = "Actb", control_group = "Ctrl")
  stats <- run_qpcr_stats(expr$sample_data, design_mode = "one_way", parametric = TRUE)

  expect_equal(nrow(stats$omnibus), 0L)
  expect_equal(nrow(stats$pairwise), 0L)
  expect_true(grepl("at least 2 groups with >= 2 biological replicates", stats$test_label))

  p <- plot_expression_pub(
    group_summary = expr$group_summary,
    sample_data = expr$sample_data,
    pairwise_stats = stats$pairwise,
    control_group = "Ctrl"
  )
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})
