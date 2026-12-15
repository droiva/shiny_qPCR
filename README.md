# shiny_qPCR v2

A modern, lightweight Shiny application for quantitative PCR (qPCR) quality control, multi-reference normalization, interactive outlier inspection, statistical testing on $\Delta C_t$, and publication-ready figure export.

## Key Features

- **Flexible Input & Auto-Detection (Single-File or Two-File)**
  - Upload **either a single combined file** (qPCR measurements + `Group` and optional factorial columns in one table) **or two separate files** (raw qPCR data + Design mapping).
  - Reads `.csv` (automatically detecting `,` vs `;` delimiters and `.` vs `,` decimals), `.tsv`, and `.xlsx`/`.xls` files.
  - Safely coerces `"Undetermined"`, `"N/A"`, and blank $C_t$ entries.
  - Includes a built-in **2×2 factorial example dataset** (`WT/KO × CD/HFD`) and downloadable CSV templates.
- **MIQE-Aligned Technical QC**
  - Configurable maximum technical SD threshold (default `0.5` cycles): only intervenes on triplicates/replicates exceeding the threshold, removing the single well farthest from the median and logging every discarded replicate.
  - Automatic QC alerts for **NTC/Blank amplification** ($C_t < 35$), residual high SD, low replicate counts, and reference gene instability.
- **User-Selected Multi-Reference Normalization**
  - No `Task` column required: select one or multiple reference (endogenous) genes directly in **qPCR Settings** (averaged on the $C_t$ scale, equivalent to the geometric mean on the linear $2^{-C_t}$ scale).
  - Supports **Livak ($2^{-\Delta\Delta C_t}$)** and **Linear RQ / Control Mean (v1)** methods.
- **Interactive Outlier Inspection & Exclusion**
  - Interactive `plotly` scatter plots for reference gene stability and biological outlier inspection.
  - Exclude or restore biological samples directly in the UI with instant recalculation.
- **Statistical Analysis on $\Delta C_t$**
  - **One-way designs**: Welch's *t*-test / Mann-Whitney (2 groups) or one-way ANOVA + Tukey HSD / Kruskal-Wallis + BH-adjusted Wilcoxon (>2 groups).
  - **Two-way factorial designs**: `Factor1 * Factor2` ANOVA when extra factor columns (e.g., `Genotype`, `Diet`) are included in the Design table or combined single file.
  - Shapiro-Wilk normality checks per gene/group and Benjamini-Hochberg FDR adjustment across genes.
- **Publication-Ready Plots & Reporting**
  - Bars + individual points, boxplots + points, or bars + SEM; linear Fold Change or $\log_2(\text{Fold Change})$ scale; faceted or grouped layouts; colorblind-safe palettes (Okabe-Ito, Publication, Viridis, Greyscale); significance stars vs control.
  - Export figures in **PNG**, **PDF**, and **SVG** with customizable dimensions and DPI.
  - Export all tables, statistics, QC logs, and analysis metadata in a multi-sheet **Excel workbook (`.xlsx`)** (or `.zip` of CSVs fallback).

## Project Structure

```text
shiny_qPCR/
├── app.R                      # bslib Bootstrap 5 UI & reactive Shiny server
├── R/
│   ├── qpcr_io.R              # File auto-detection, column mapping, example dataset
│   ├── qpcr_math.R            # Technical QC filtering, alerts, ΔCt/ΔΔCt/RQ math
│   ├── qpcr_stats.R           # Normality, 1-way/2-way & non-parametric stats, FDR
│   ├── qpcr_plots.R           # Interactive plotly QC/outliers & ggplot2 publication plots
│   └── qpcr_export.R          # Styled multi-sheet .xlsx / CSV exporter
├── tests/
│   └── testthat/
│       └── test-qpcr_math.R   # Unit tests for QC, math, stats, I/O, and plots
└── README.md
```

## Installation & Running

Install the required CRAN packages:

```r
install.packages(c(
  "shiny", "bslib", "dplyr", "tidyr", "readr",
  "readxl", "ggplot2", "plotly", "broom", "DT", "openxlsx"
))
```

Launch the app from the project root:

```r
shiny::runApp(".")
```

Run the unit test suite:

```r
testthat::test_dir("tests/testthat")
```

## Input Format

You can provide your data in **one combined file** or **two separate files** (`.csv`, `.tsv`, or `.xlsx`). Column names are matched case-insensitively (`Target`/`Gene` work for `Detector`; `Cq` works for `Ct`; `Condition`/`Treatment` work for `Group`).

### Option A: Single Combined File (Data + Design together)
Upload one file under **qPCR Data** and leave **Design File** empty:
- Required columns: `Sample`, `Detector`, `Ct`, `Group` (leave `Group` empty for `BLANK` / `NTC` wells).
- Optional factor columns (constant per sample, e.g., `Genotype`, `Diet`) for two-way ANOVA.

### Option B: Two Separate Files
1. **qPCR Data file**:
   - Required columns: `Sample`, `Detector`, `Ct`.
   - Any legacy `Task` column is safely ignored; you select reference gene(s) directly in the sidebar.
2. **Design file**:
   - Required columns: `Sample`, `Group` (leave `Group` empty for `BLANK` / `NTC` wells).
   - Optional factor columns (e.g., `Genotype`, `Diet`) for two-way ANOVA.

## Running with Docker

Build and run locally:

```bash
docker build -t shiny_qpcr:v2 .
docker run --rm -p 3838:3838 shiny_qpcr:v2
```

Then open [http://localhost:3838](http://localhost:3838) in your browser.

Or pull and run the multi-arch image (`linux/amd64` and `linux/arm64`) published to GitHub Container Registry:

```bash
docker run --rm -p 3838:3838 ghcr.io/<owner>/shiny_qpcr:latest
```
