#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

# ============================================================
# GSE328363 - QC FILTER IMPACT CHECK
#
# Purpose:
#   Test the proposed QC thresholds WITHOUT modifying
#   the original Seurat objects.
#
# Proposed thresholds:
#   nFeature_RNA >= 500
#   percent.mt < 10
#   doublet_class == "singlet"
#
# IMPORTANT:
#   This script does NOT filter or save any RDS objects.
# ============================================================

input_dir <- file.path(project_dir, "data", "GSE328363")

output_file <- file.path(project_dir, "results", "GSE328363_filter_impact.txt")

rds_files <- list.files(
    input_dir,
    pattern = "\\.rds$",
    full.names = TRUE
)

if (length(rds_files) == 0) {
    stop("No RDS files found.")
}

# ------------------------------------------------------------
# Proposed thresholds
# ------------------------------------------------------------

min_features <- 500
max_percent_mt <- 10

# ------------------------------------------------------------
# Start output
# ------------------------------------------------------------

sink(output_file)

cat("====================================================\n")
cat("GSE328363 - QC FILTER IMPACT CHECK\n")
cat("====================================================\n\n")

cat("PROPOSED QC THRESHOLDS\n")
cat("nFeature_RNA >= ", min_features, "\n", sep = "")
cat("percent.mt < ", max_percent_mt, "\n", sep = "")
cat("doublet_class == singlet\n\n")

cat("IMPORTANT:\n")
cat("No cells are filtered by this script.\n")
cat("Original RDS files are not modified.\n\n")

# ------------------------------------------------------------
# Process datasets
# ------------------------------------------------------------

for (path in rds_files) {

    file_name <- basename(path)

    cat("----------------------------------------------------\n")
    cat("FILE: ", file_name, "\n", sep = "")
    cat("----------------------------------------------------\n\n")

    x <- readRDS(path)

    metadata <- x[[]]

    total <- nrow(metadata)

    # --------------------------------------------------------
    # Check required QC columns
    # --------------------------------------------------------

    required_columns <- c(
        "nFeature_RNA",
        "percent.mt",
        "doublet_class"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(metadata)
    )

    if (length(missing_columns) > 0) {

        cat("ERROR: Missing required metadata columns:\n")
        cat(paste(missing_columns, collapse = ", "))
        cat("\n\n")

        rm(x, metadata)
        next
    }

    # --------------------------------------------------------
    # Individual filters
    # --------------------------------------------------------

    fail_features <- metadata$nFeature_RNA < min_features

    fail_mt <- metadata$percent.mt >= max_percent_mt

    fail_doublet <- metadata$doublet_class != "singlet"

    # --------------------------------------------------------
    # Combined filter
    # --------------------------------------------------------

    keep <- (
        metadata$nFeature_RNA >= min_features &
        metadata$percent.mt < max_percent_mt &
        metadata$doublet_class == "singlet"
    )

    remaining <- sum(keep)

    removed <- total - remaining

    percent_remaining <- 100 * remaining / total

    percent_removed <- 100 * removed / total

    # --------------------------------------------------------
    # Report
    # --------------------------------------------------------

    cat("TOTAL CELLS\n")
    cat("  ", total, "\n\n", sep = "")

    cat("FAIL nFeature_RNA < ", min_features, "\n", sep = "")
    cat("  Cells: ", sum(fail_features), "\n", sep = "")
    cat("  Percent: ",
        round(100 * sum(fail_features) / total, 3),
        "%\n\n",
        sep = "")

    cat("FAIL percent.mt >= ", max_percent_mt, "\n", sep = "")
    cat("  Cells: ", sum(fail_mt), "\n", sep = "")
    cat("  Percent: ",
        round(100 * sum(fail_mt) / total, 3),
        "%\n\n",
        sep = "")

    cat("FAIL doublet_class != singlet\n")
    cat("  Cells: ", sum(fail_doublet), "\n", sep = "")
    cat("  Percent: ",
        round(100 * sum(fail_doublet) / total, 3),
        "%\n\n",
        sep = "")

    cat("COMBINED FILTER\n")
    cat("  Remaining cells: ", remaining, "\n", sep = "")
    cat("  Removed cells: ", removed, "\n", sep = "")
    cat("  Remaining: ",
        round(percent_remaining, 3),
        "%\n",
        sep = "")
    cat("  Removed: ",
        round(percent_removed, 3),
        "%\n\n",
        sep = "")

    # --------------------------------------------------------
    # QC distribution around proposed threshold
    # --------------------------------------------------------

    cat("nFeature_RNA DISTRIBUTION\n")
    cat("  Min: ",
        min(metadata$nFeature_RNA, na.rm = TRUE),
        "\n", sep = "")
    cat("  Q1: ",
        quantile(metadata$nFeature_RNA, 0.25, na.rm = TRUE),
        "\n", sep = "")
    cat("  Median: ",
        median(metadata$nFeature_RNA, na.rm = TRUE),
        "\n", sep = "")
    cat("  Q3: ",
        quantile(metadata$nFeature_RNA, 0.75, na.rm = TRUE),
        "\n", sep = "")
    cat("  Max: ",
        max(metadata$nFeature_RNA, na.rm = TRUE),
        "\n\n", sep = "")

    cat("percent.mt DISTRIBUTION\n")
    cat("  Min: ",
        min(metadata$percent.mt, na.rm = TRUE),
        "\n", sep = "")
    cat("  Q1: ",
        quantile(metadata$percent.mt, 0.25, na.rm = TRUE),
        "\n", sep = "")
    cat("  Median: ",
        median(metadata$percent.mt, na.rm = TRUE),
        "\n", sep = "")
    cat("  Q3: ",
        quantile(metadata$percent.mt, 0.75, na.rm = TRUE),
        "\n", sep = "")
    cat("  Max: ",
        max(metadata$percent.mt, na.rm = TRUE),
        "\n\n", sep = "")

    rm(x, metadata)
}

cat("====================================================\n")
cat("Filter impact check finished\n")
cat("====================================================\n")

sink()

cat("Report written to:\n")
cat(output_file, "\n")
