# app.R
# shiny_qPCR v2: Modern, lightweight Shiny application for qPCR QC, normalization, statistics, and publication plots.

library(shiny)
library(bslib)
library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(ggplot2)
library(plotly)
library(broom)

for (r_file in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  source(r_file, local = FALSE)
}

has_dt <- requireNamespace("DT", quietly = TRUE)

render_table_ui <- function(output_id) {
  if (has_dt) {
    DT::DTOutput(output_id)
  } else {
    suppressWarnings(shiny::dataTableOutput(output_id))
  }
}

render_table_server <- function(df_expr, round_digits = 4L) {
  if (has_dt) {
    DT::renderDT({
      df <- df_expr()
      num_cols <- names(df)[vapply(df, is.numeric, logical(1L))]
      # Keep integer columns unrounded
      int_cols <- names(df)[vapply(df, is.integer, logical(1L))]
      round_cols <- setdiff(num_cols, int_cols)

      dt <- DT::datatable(
        df,
        rownames = FALSE,
        filter = "top",
        options = list(
          pageLength = 15,
          scrollX = TRUE,
          autoWidth = FALSE,
          dom = "tip"
        )
      )
      if (length(round_cols) > 0L) {
        dt <- DT::formatRound(dt, columns = round_cols, digits = round_digits)
      }
      dt
    })
  } else {
    suppressWarnings(shiny::renderDataTable({
      df_expr()
    }, options = list(pageLength = 15, scrollX = TRUE)))
  }
}

app_css <- "
.card-header {
  font-weight: 600;
  display: flex;
  align-items: center;
  justify-content: space-between;
}
.bslib-value-box .value-box-value {
  font-size: 1.65rem;
  font-weight: 700;
}
.qpcr-welcome-card {
  max-width: 780px;
  margin: 2.5rem auto;
}
.qpcr-step-pill {
  display: inline-block;
  padding: 0.15rem 0.55rem;
  border-radius: 999px;
  font-size: 0.78rem;
  font-weight: 600;
  background-color: rgba(15, 118, 110, 0.14);
  color: #0F766E;
  margin-right: 0.45rem;
}
.qpcr-toolbar {
  display: flex;
  flex-wrap: wrap;
  gap: 0.75rem;
  align-items: flex-end;
}
"

ui <- bslib::page_navbar(
  id = "main_nav",
  title = span(icon("dna"), "shiny_qPCR", span("v2", class = "badge bg-secondary ms-1")),
  theme = bslib::bs_theme(
    version = 5,
    preset = "shiny",
    primary = "#0F766E"
  ),
  header = tags$head(tags$style(HTML(app_css))),
  sidebar = bslib::sidebar(
    width = 315,
    open = "desktop",
    bslib::accordion(
      id = "sidebar_acc",
      open = c("Data Input", "qPCR Settings"),
      bslib::accordion_panel(
        title = "Data Input",
        icon = icon("file-import"),
        fileInput(
          "raw_file",
          "qPCR Data (.csv, .tsv, .xlsx)",
          accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")
        ),
        fileInput(
          "design_file",
          "Design File (optional)",
          accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")
        ),
        p(
          class = "small text-muted mb-2",
          "Design is optional if your Data file already includes ",
          code("Group"),
          " (and any factor columns like ",
          code("Genotype"), ", ", code("Diet"), ")."
        ),
        actionButton(
          "load_example",
          "Load Example Dataset",
          icon = icon("flask"),
          class = "btn-outline-primary w-100 mb-2"
        ),
        div(
          class = "d-flex flex-column gap-1 small",
          downloadLink("dl_combined_template", "Single-file CSV template (Data + Design)"),
          div(
            class = "d-flex justify-content-between",
            downloadLink("dl_raw_template", "Raw CSV template"),
            downloadLink("dl_design_template", "Design CSV template")
          )
        )
      ),
      bslib::accordion_panel(
        title = "qPCR Settings",
        icon = icon("sliders"),
        selectizeInput(
          "endo_genes",
          "Reference (Endogenous) Gene(s)",
          choices = NULL,
          multiple = TRUE,
          options = list(placeholder = "Select reference gene(s)...")
        ),
        selectInput(
          "control_group",
          "Control / Calibrator Group",
          choices = NULL
        ),
        selectizeInput(
          "group_order",
          "Group Display Order (drag to reorder)",
          choices = NULL,
          multiple = TRUE,
          options = list(plugins = list("drag_drop", "remove_button"))
        ),
        radioButtons(
          "calc_method",
          "Normalization Method",
          choices = c(
            "Livak (2^-ΔΔCt)" = "livak",
            "Linear RQ / Control Mean (v1)" = "v1_rq"
          ),
          selected = "livak"
        )
      ),
      bslib::accordion_panel(
        title = "QC Thresholds",
        icon = icon("shield-halved"),
        numericInput(
          "sd_threshold",
          "Max technical SD (cycles)",
          value = 0.5,
          min = 0.05,
          max = 3.0,
          step = 0.05
        ),
        numericInput(
          "ntc_threshold",
          "NTC alert threshold (Ct <)",
          value = 35,
          min = 20,
          max = 45,
          step = 1
        )
      )
    )
  ),

  # Tab 1: Overview & QC
  bslib::nav_panel(
    title = "Overview & QC",
    icon = icon("heart-pulse"),
    uiOutput("overview_ui")
  ),

  # Tab 2: Outliers
  bslib::nav_panel(
    title = "Outliers",
    icon = icon("magnifying-glass-chart"),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header(
        span("Biological Outlier Inspection"),
        div(
          class = "d-flex gap-2 align-items-center",
          radioButtons(
            "outlier_metric",
            label = NULL,
            choices = c("Fold Change" = "FoldChange", "ΔCt" = "deltaCt"),
            selected = "FoldChange",
            inline = TRUE
          )
        )
      ),
      bslib::card_body(
        div(
          class = "qpcr-toolbar mb-3",
          div(
            style = "flex: 1 1 360px;",
            selectizeInput(
              "excluded_samples",
              "Exclude biological samples from analysis",
              choices = NULL,
              multiple = TRUE,
              width = "100%",
              options = list(placeholder = "Click or type sample IDs to exclude...")
            )
          ),
          actionButton(
            "reset_excluded",
            "Reset Exclusions",
            icon = icon("rotate-left"),
            class = "btn-outline-secondary mb-3"
          )
        ),
        plotly::plotlyOutput("outlier_plot", height = "600px")
      )
    )
  ),

  # Tab 3: Expression Plot
  bslib::nav_panel(
    title = "Expression Plot",
    icon = icon("chart-column"),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header(
        span("Relative Gene Expression"),
        div(
          class = "d-flex align-items-center gap-2",
          bslib::popover(
            actionButton("plot_opts_btn", "Plot Style", icon = icon("gear"), class = "btn-sm btn-outline-secondary"),
            title = "Plot Customization",
            placement = "left",
            selectInput(
              "geom_type",
              "Geometry",
              choices = c(
                "Bars + Individual Points" = "bar_points",
                "Boxplot + Individual Points" = "box_points",
                "Bars + SEM Only" = "bar_only"
              ),
              selected = "bar_points"
            ),
            radioButtons(
              "y_scale",
              "Y-Axis Scale",
              choices = c("Linear (Fold Change)" = "linear", "log2 (Fold Change)" = "log2"),
              selected = "linear",
              inline = TRUE
            ),
            radioButtons(
              "layout_mode",
              "Layout",
              choices = c("Faceted by Gene" = "faceted", "Grouped in Single Panel" = "grouped"),
              selected = "faceted",
              inline = TRUE
            ),
            checkboxInput("free_y", "Free Y-axis scales (faceted)", value = TRUE),
            selectInput(
              "palette",
              "Color Palette",
              choices = c(
                "Okabe-Ito (Colorblind-safe)" = "okabe_ito",
                "Publication Teal/Red" = "publication",
                "Viridis" = "viridis",
                "Greyscale" = "greyscale"
              ),
              selected = "okabe_ito"
            ),
            checkboxInput("show_signif", "Show significance stars vs control", value = TRUE),
            selectizeInput(
              "gene_filter",
              "Target Genes to Display",
              choices = NULL,
              multiple = TRUE,
              options = list(placeholder = "All target genes")
            ),
            sliderInput("plot_base_size", "Base font size", min = 9, max = 20, value = 13, step = 1)
          )
        )
      ),
      bslib::card_body(
        plotOutput("expression_plot", height = "620px")
      ),
      bslib::card_footer(
        class = "d-flex flex-wrap align-items-center justify-content-between gap-2",
        div(
          class = "d-flex flex-wrap align-items-center gap-2",
          numericInput("export_w", "Width (cm)", value = 24, min = 8, max = 60, width = "110px"),
          numericInput("export_h", "Height (cm)", value = 16, min = 8, max = 60, width = "110px"),
          numericInput("export_dpi", "DPI", value = 300, min = 72, max = 600, step = 50, width = "100px")
        ),
        div(
          class = "d-flex gap-2",
          downloadButton("dl_plot_png", "PNG", class = "btn-sm btn-primary"),
          downloadButton("dl_plot_pdf", "PDF", class = "btn-sm btn-outline-primary"),
          downloadButton("dl_plot_svg", "SVG", class = "btn-sm btn-outline-primary")
        )
      )
    )
  ),

  # Tab 4: Statistics
  bslib::nav_panel(
    title = "Statistics",
    icon = icon("calculator"),
    bslib::card(
      class = "mb-3",
      bslib::card_body(
        div(
          class = "qpcr-toolbar",
          radioButtons(
            "design_mode",
            "Statistical Design (computed on ΔCt)",
            choices = c("One-way (by Group)" = "one_way", "Two-way Factorial" = "two_way"),
            selected = "one_way",
            inline = TRUE
          ),
          uiOutput("two_way_selectors_ui"),
          radioButtons(
            "stat_parametric",
            "Test Family",
            choices = c("Parametric (t-test / ANOVA)" = "parametric", "Non-parametric (Wilcoxon / Kruskal)" = "nonparametric"),
            selected = "parametric",
            inline = TRUE
          ),
          checkboxInput("adjust_fdr", "BH FDR across genes", value = TRUE)
        ),
        div(
          class = "small text-muted mt-1",
          textOutput("active_test_label")
        )
      )
    ),
    bslib::navset_card_tab(
      bslib::nav_panel("Omnibus Tests", render_table_ui("stats_omnibus_tbl")),
      bslib::nav_panel("Pairwise Comparisons", render_table_ui("stats_pairwise_tbl")),
      bslib::nav_panel("Normality (Shapiro-Wilk)", render_table_ui("stats_normality_tbl"))
    )
  ),

  # Tab 5: Data & Export
  bslib::nav_panel(
    title = "Data & Export",
    icon = icon("table"),
    bslib::card(
      class = "mb-3",
      bslib::card_body(
        class = "d-flex flex-wrap gap-2 align-items-center justify-content-between",
        span(class = "fw-semibold", "Export Processed Results & Audit Logs"),
        div(
          class = "d-flex flex-wrap gap-2",
          downloadButton(
            "dl_excel",
            if (has_openxlsx()) "Download Full Excel Report (.xlsx)" else "Download All Tables (.zip)",
            class = "btn-primary"
          ),
          downloadButton("dl_csv_summary", "Group Summary (.csv)", class = "btn-outline-secondary"),
          downloadButton("dl_csv_samples", "Sample Data (.csv)", class = "btn-outline-secondary")
        )
      )
    ),
    bslib::navset_card_tab(
      bslib::nav_panel("Group Summary", render_table_ui("group_summary_tbl")),
      bslib::nav_panel("Sample-Level Data", render_table_ui("sample_data_tbl"))
    )
  ),

  bslib::nav_spacer(),
  bslib::nav_item(bslib::input_dark_mode(id = "dark_mode", mode = "light"))
)

server <- function(input, output, session) {
  data_state <- reactiveValues(
    raw_data = NULL,
    design = NULL,
    default_endo = character(0),
    source_label = NULL
  )

  # Load built-in 2x2 example dataset from either sidebar or welcome button
  load_example_fn <- function() {
    ex <- generate_example_data()
    data_state$raw_data <- standardize_qpcr_data(ex$raw_data)
    data_state$design <- standardize_design_data(ex$design)
    data_state$default_endo <- ex$default_endo
    data_state$source_label <- "Built-in 2x2 Example Dataset (WT/KO x CD/HFD)"
    showNotification("Loaded example 2x2 dataset (2 reference genes, 6 target genes).", type = "message")
  }

  observeEvent(input$load_example, { load_example_fn() })
  observeEvent(input$load_example_welcome, { load_example_fn() })

  # Load user-uploaded raw qPCR file (and optional separate design file)
  observeEvent(list(input$raw_file, input$design_file), {
    req(input$raw_file)

    raw_df <- tryCatch(
      {
        df <- read_tabular_auto(input$raw_file$datapath, input$raw_file$name)
        standardize_qpcr_data(df)
      },
      error = function(e) {
        showNotification(paste("Raw file error:", e$message), type = "error", duration = 8)
        NULL
      }
    )
    req(raw_df)

    design_df <- if (!is.null(input$design_file)) {
      tryCatch(
        {
          df <- read_tabular_auto(input$design_file$datapath, input$design_file$name)
          standardize_design_data(df)
        },
        error = function(e) {
          showNotification(paste("Design file error:", e$message), type = "error", duration = 8)
          NULL
        }
      )
    } else {
      extract_design_from_raw(raw_df)
    }

    # Strip Group/factor columns from raw_data so summary_ct joins cleanly with design
    n_undet <- attr(raw_df, "n_undetermined")
    clean_raw <- dplyr::select(raw_df, "Sample", "Detector", "Ct")
    attr(clean_raw, "n_undetermined") <- n_undet

    data_state$raw_data <- clean_raw
    data_state$design <- design_df
    data_state$default_endo <- character(0)
    data_state$source_label <- input$raw_file$name
  })

  # Sync dynamic sidebar/plot/stats selectors whenever raw_data or design changes
  observeEvent(list(data_state$raw_data, data_state$design), {
    req(data_state$raw_data)
    raw_df <- data_state$raw_data
    detectors <- unique(raw_df$Detector)

    default_endo <- intersect(data_state$default_endo, detectors)
    updateSelectizeInput(session, "endo_genes", choices = detectors, selected = default_endo)

    target_choices <- setdiff(detectors, default_endo)
    updateSelectizeInput(session, "gene_filter", choices = target_choices, selected = target_choices)

    if (!is.null(data_state$design)) {
      des <- data_state$design
      bio_groups <- unique(des$Group[!is.na(des$Group) & nzchar(des$Group)])
      bio_samples <- unique(des$Sample[!is.na(des$Group) & nzchar(des$Group)])

      if (length(bio_groups) > 0L) {
        ctrl_default <- if ("WT CD" %in% bio_groups) "WT CD" else if ("WT" %in% bio_groups) "WT" else bio_groups[1L]
        ordered_default <- c(ctrl_default, setdiff(bio_groups, ctrl_default))
        updateSelectInput(session, "control_group", choices = bio_groups, selected = ctrl_default)
        updateSelectizeInput(session, "group_order", choices = bio_groups, selected = ordered_default)
      }
      updateSelectizeInput(session, "excluded_samples", choices = bio_samples, selected = character(0))
    }
  })

  # Keep target gene filter synced if the user adds/removes reference genes
  observeEvent(input$endo_genes, {
    req(data_state$raw_data)
    detectors <- unique(data_state$raw_data$Detector)
    target_choices <- setdiff(detectors, input$endo_genes)
    current_sel <- intersect(input$gene_filter, target_choices)
    if (length(current_sel) == 0L) current_sel <- target_choices
    updateSelectizeInput(session, "gene_filter", choices = target_choices, selected = current_sel)
  }, ignoreInit = TRUE)

  observeEvent(input$reset_excluded, {
    req(data_state$design)
    bio_samples <- unique(data_state$design$Sample[!is.na(data_state$design$Group) & nzchar(data_state$design$Group)])
    updateSelectizeInput(session, "excluded_samples", choices = bio_samples, selected = character(0))
  })

  # Core reactive pipeline
  tech_res <- reactive({
    validate(need(!is.null(data_state$raw_data),"Upload a raw qPCR file or load the example dataset to begin."))
    sd_thr <- if (is.null(input$sd_threshold) || is.na(input$sd_threshold)) 0.5 else input$sd_threshold
    filter_technical_replicates(data_state$raw_data, sd_threshold = sd_thr)
  })

  qc_res <- reactive({
    req(tech_res())
    validate(need(!is.null(data_state$design), "Please upload a Design file mapping each Sample to a Group."))
    ntc_thr <- if (is.null(input$ntc_threshold) || is.na(input$ntc_threshold)) 35 else input$ntc_threshold
    sd_thr <- if (is.null(input$sd_threshold) || is.na(input$sd_threshold)) 0.5 else input$sd_threshold
    compute_qc_alerts(
      raw_df = data_state$raw_data,
      summary_ct = tech_res()$summary_ct,
      design_df = data_state$design,
      endo_genes = input$endo_genes,
      ntc_ct_threshold = ntc_thr,
      sd_threshold = sd_thr
    )
  })

  expr_res <- reactive({
    req(tech_res())
    validate(need(!is.null(data_state$design), "Please upload a Design file mapping each Sample to a Group."))
    validate(need(length(input$endo_genes) > 0L, "Select at least one reference (endogenous) gene in qPCR Settings."))
    validate(need(!is.null(input$control_group) && nzchar(input$control_group), "Select a Control / Calibrator group in qPCR Settings."))

    tryCatch(
      compute_expression(
        summary_ct = tech_res()$summary_ct,
        design_df = data_state$design,
        endo_genes = input$endo_genes,
        control_group = input$control_group,
        method = input$calc_method %||% "livak",
        excluded_samples = input$excluded_samples %||% character(0),
        group_order = input$group_order
      ),
      error = function(e) {
        validate(need(FALSE, e$message))
      }
    )
  })

  extra_factor_cols <- reactive({
    req(data_state$design)
    setdiff(colnames(data_state$design), c("Sample", "Group"))
  })

  output$two_way_selectors_ui <- renderUI({
    req(input$design_mode == "two_way")
    factors <- extra_factor_cols()
    if (length(factors) < 2L) {
      return(div(
        class = "text-warning small",
        "Two-way ANOVA requires at least 2 extra factor columns (e.g., Genotype, Diet) in the design file."
      ))
    }
    div(
      class = "d-flex gap-2",
      selectInput("stat_factor1", "Factor 1", choices = factors, selected = factors[1L], width = "140px"),
      selectInput("stat_factor2", "Factor 2", choices = factors, selected = factors[2L], width = "140px")
    )
  })

  stats_res <- reactive({
    er <- expr_res()
    parametric <- (input$stat_parametric %||% "parametric") == "parametric"
    d_mode <- input$design_mode %||% "one_way"
    f1 <- input$stat_factor1
    f2 <- input$stat_factor2

    run_qpcr_stats(
      sample_data = er$sample_data,
      design_mode = d_mode,
      parametric = parametric,
      factor1 = f1,
      factor2 = f2,
      adjust_fdr = isTRUE(input$adjust_fdr)
    )
  })

  # Overview & QC UI (switches cleanly between onboarding welcome card and live dashboard)
  output$overview_ui <- renderUI({
    if (is.null(data_state$raw_data)) {
      return(
        bslib::card(
          class = "qpcr-welcome-card shadow-sm",
          bslib::card_header(span(icon("dna"), " Welcome to shiny_qPCR v2")),
          bslib::card_body(
            p("Analyze quantitative PCR experiments with MIQE-aligned technical QC, multi-reference normalization, interactive outlier inspection, and publication-ready plots."),
            tags$ul(
              class = "list-unstyled mb-4",
              tags$li(
                class = "mb-2",
                span(class = "qpcr-step-pill", "Option A · Single File"),
                "Upload one ", code(".csv/.tsv/.xlsx"), " file combining qPCR data and design columns: ",
                code("Sample"), ", ", code("Detector"), ", ", code("Ct"), ", ", code("Group"),
                " (plus optional factorial columns like ", code("Genotype"), ", ", code("Diet"), ")."
              ),
              tags$li(
                class = "mb-2",
                span(class = "qpcr-step-pill", "Option B · Two Files"),
                "Upload a raw qPCR file (", code("Sample"), ", ", code("Detector"), ", ", code("Ct"),
                ") together with a separate Design file (", code("Sample"), ", ", code("Group"), ", plus optional factors)."
              ),
              tags$li(
                class = "mb-2",
                span(class = "qpcr-step-pill", "Next"),
                "Choose your reference (endogenous) gene(s) and control group in ", strong("qPCR Settings"),
                " on the left sidebar, then inspect QC, outliers, statistics (ΔCt), and export results."
              )
            ),
            actionButton(
              "load_example_welcome",
              "Load Example 2x2 Dataset",
              icon = icon("flask"),
              class = "btn-primary btn-lg"
            )
          )
        )
      )
    }

    if (is.null(data_state$design)) {
      return(
        bslib::card(
          class = "qpcr-welcome-card border-warning",
          bslib::card_header("Design Mapping Required"),
          bslib::card_body(
            p("qPCR data loaded (", strong(data_state$source_label), "), but no ", code("Group"), " column was found."),
            p("Either upload a separate Design file (", code("Sample"), ", ", code("Group"), ") in the sidebar, or include ", code("Group"), " directly in your qPCR Data file.")
          )
        )
      )
    }

    if (length(input$endo_genes) == 0L) {
      n_det <- length(unique(data_state$raw_data$Detector))
      n_smp <- length(unique(data_state$design$Sample[!is.na(data_state$design$Group) & nzchar(data_state$design$Group)]))
      return(
        bslib::card(
          class = "qpcr-welcome-card border-primary",
          bslib::card_header(span(icon("sliders"), " Select Reference (Endogenous) Gene(s)")),
          bslib::card_body(
            p(
              "Loaded ", strong(data_state$source_label), " (", n_smp, " biological samples, ",
              n_det, " genes)."
            ),
            p(
              "Please choose one or more reference (housekeeping) genes under ",
              strong("qPCR Settings → Reference (Endogenous) Gene(s)"),
              " in the left sidebar to compute ΔCt normalization, QC alerts, and plots."
            )
          )
        )
      )
    }

    tagList(
      bslib::layout_columns(
        col_widths = c(3, 3, 3, 3),
        bslib::value_box(
          title = "Biological Samples",
          value = textOutput("kpi_samples", inline = TRUE),
          showcase = icon("vial"),
          theme = "primary"
        ),
        bslib::value_box(
          title = "Target Genes",
          value = textOutput("kpi_genes", inline = TRUE),
          showcase = icon("dna"),
          theme = "info"
        ),
        bslib::value_box(
          title = "Discarded Tech Reps",
          value = textOutput("kpi_tech_discarded", inline = TRUE),
          showcase = icon("filter"),
          theme = "secondary"
        ),
        bslib::value_box(
          title = "QC Alerts",
          value = textOutput("kpi_qc_alerts", inline = TRUE),
          showcase = icon("triangle-exclamation"),
          theme = "warning"
        )
      ),
      bslib::layout_columns(
        col_widths = c(6, 6),
        bslib::card(
          full_screen = TRUE,
          bslib::card_header("Reference Gene Ct Stability"),
          bslib::card_body(
            plotly::plotlyOutput("endo_plot", height = "460px")
          )
        ),
        bslib::navset_card_tab(
          full_screen = TRUE,
          bslib::nav_panel("QC Alerts", render_table_ui("qc_alerts_tbl")),
          bslib::nav_panel("Discarded Tech Replicates", render_table_ui("qc_discarded_tbl"))
        )
      )
    )
  })

  # KPI outputs
  output$kpi_samples <- renderText({
    er <- expr_res()
    n_active <- length(unique(er$sample_data$Sample))
    n_total <- length(unique(er$sample_data_all$Sample))
    if (n_active == n_total) as.character(n_active) else sprintf("%d / %d", n_active, n_total)
  })

  output$kpi_genes <- renderText({
    er <- expr_res()
    as.character(length(unique(er$sample_data$Detector)))
  })

  output$kpi_tech_discarded <- renderText({
    tr <- tech_res()
    as.character(nrow(tr$discarded_table))
  })

  output$kpi_qc_alerts <- renderText({
    qr <- qc_res()
    sprintf("%d (%d undet.)", nrow(qr$alerts), qr$n_undetermined)
  })

  # Plots
  output$endo_plot <- plotly::renderPlotly({
    er <- expr_res()
    plot_endogenous_plotly(er$endo_data)
  })

  output$outlier_plot <- plotly::renderPlotly({
    er <- expr_res()
    plot_outliers_plotly(er$sample_data_all, y_metric = input$outlier_metric %||% "FoldChange")
  })

  pub_plot_obj <- reactive({
    er <- expr_res()
    sr <- stats_res()

    selected_genes <- input$gene_filter
    sum_df <- er$group_summary
    smp_df <- er$sample_data
    pw_df <- sr$pairwise

    if (!is.null(selected_genes) && length(selected_genes) > 0L) {
      sum_df <- dplyr::filter(sum_df, .data$Detector %in% selected_genes)
      smp_df <- dplyr::filter(smp_df, .data$Detector %in% selected_genes)
      if (!is.null(pw_df) && nrow(pw_df) > 0L) {
        pw_df <- dplyr::filter(pw_df, .data$Detector %in% selected_genes)
      }
    }

    plot_expression_pub(
      group_summary = sum_df,
      sample_data = smp_df,
      pairwise_stats = pw_df,
      control_group = input$control_group,
      geom_type = input$geom_type %||% "bar_points",
      y_scale = input$y_scale %||% "linear",
      layout_mode = input$layout_mode %||% "faceted",
      free_y = isTRUE(input$free_y),
      palette = input$palette %||% "okabe_ito",
      show_signif = isTRUE(input$show_signif),
      base_size = input$plot_base_size %||% 13
    )
  })

  output$expression_plot <- renderPlot({
    pub_plot_obj()
  })

  # Statistics label & tables
  output$active_test_label <- renderText({
    sr <- stats_res()
    paste("Active test:", sr$test_label)
  })

  output$qc_alerts_tbl <- render_table_server(reactive(qc_res()$alerts))
  output$qc_discarded_tbl <- render_table_server(reactive(tech_res()$discarded_table), round_digits = 3L)
  output$stats_omnibus_tbl <- render_table_server(reactive(stats_res()$omnibus), round_digits = 4L)
  output$stats_pairwise_tbl <- render_table_server(reactive(stats_res()$pairwise), round_digits = 4L)
  output$stats_normality_tbl <- render_table_server(reactive(stats_res()$normality), round_digits = 4L)
  output$group_summary_tbl <- render_table_server(reactive(expr_res()$group_summary), round_digits = 4L)
  output$sample_data_tbl <- render_table_server(reactive(expr_res()$sample_data), round_digits = 4L)

  # Template downloads
  output$dl_combined_template <- downloadHandler(
    filename = function() "qpcr_single_file_template.csv",
    content = function(file) {
      utils::write.csv(get_template_data()$combined_template, file, row.names = FALSE)
    }
  )

  output$dl_raw_template <- downloadHandler(
    filename = function() "qpcr_raw_template.csv",
    content = function(file) {
      utils::write.csv(get_template_data()$raw_template, file, row.names = FALSE)
    }
  )

  output$dl_design_template <- downloadHandler(
    filename = function() "qpcr_design_template.csv",
    content = function(file) {
      utils::write.csv(get_template_data()$design_template, file, row.names = FALSE)
    }
  )

  # Plot downloads
  output$dl_plot_png <- downloadHandler(
    filename = function() sprintf("qpcr_expression_%s.png", Sys.Date()),
    content = function(file) {
      ggplot2::ggsave(
        filename = file,
        plot = pub_plot_obj(),
        device = "png",
        width = input$export_w %||% 24,
        height = input$export_h %||% 16,
        units = "cm",
        dpi = input$export_dpi %||% 300
      )
    }
  )

  output$dl_plot_pdf <- downloadHandler(
    filename = function() sprintf("qpcr_expression_%s.pdf", Sys.Date()),
    content = function(file) {
      pdf_dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
      ggplot2::ggsave(
        filename = file,
        plot = pub_plot_obj(),
        device = pdf_dev,
        width = input$export_w %||% 24,
        height = input$export_h %||% 16,
        units = "cm"
      )
    }
  )

  output$dl_plot_svg <- downloadHandler(
    filename = function() sprintf("qpcr_expression_%s.svg", Sys.Date()),
    content = function(file) {
      ggplot2::ggsave(
        filename = file,
        plot = pub_plot_obj(),
        device = grDevices::svg,
        width = input$export_w %||% 24,
        height = input$export_h %||% 16,
        units = "cm"
      )
    }
  )

  # Tabular exports
  output$dl_excel <- downloadHandler(
    filename = function() {
      ext <- if (has_openxlsx()) "xlsx" else "zip"
      sprintf("qpcr_results_%s.%s", Sys.Date(), ext)
    },
    content = function(file) {
      er <- expr_res()
      sr <- stats_res()
      qr <- qc_res()
      tr <- tech_res()

      metadata_df <- dplyr::tibble(
        Parameter = c(
          "Export Date",
          "Data Source",
          "Reference Gene(s)",
          "Control Group",
          "Normalization Method",
          "Max Technical SD (cycles)",
          "NTC Alert Threshold (Ct)",
          "Excluded Biological Samples",
          "Statistical Test",
          "BH FDR Applied"
        ),
        Value = c(
          as.character(Sys.time()),
          data_state$source_label %||% "Unknown",
          paste(input$endo_genes, collapse = ", "),
          input$control_group %||% "",
          input$calc_method %||% "livak",
          as.character(input$sd_threshold %||% 0.5),
          as.character(input$ntc_threshold %||% 35),
          if (length(input$excluded_samples) > 0L) paste(input$excluded_samples, collapse = ", ") else "None",
          sr$test_label,
          as.character(isTRUE(input$adjust_fdr))
        )
      )

      export_results_workbook(
        file = file,
        expr_res = er,
        stats_res = sr,
        qc_res = qr,
        tech_res = tr,
        metadata_df = metadata_df
      )
    }
  )

  output$dl_csv_summary <- downloadHandler(
    filename = function() sprintf("qpcr_group_summary_%s.csv", Sys.Date()),
    content = function(file) {
      utils::write.csv(expr_res()$group_summary, file, row.names = FALSE)
    }
  )

  output$dl_csv_samples <- downloadHandler(
    filename = function() sprintf("qpcr_sample_data_%s.csv", Sys.Date()),
    content = function(file) {
      utils::write.csv(expr_res()$sample_data, file, row.names = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
