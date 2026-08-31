#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

# ============================================================
# GSE328363 - Inspect cells removed by proposed QC filter
#
# Proposed thresholds:
#   nFeature_RNA >= 500
#   percent.mt < 10
#   doublet_class == "singlet"
#
# IMPORTANT:
#   This script ONLY inspects cells.
#   No cells are removed.
#   No RDS files are modified.
# ============================================================

input_dir <- file.path(project_dir, "data", "GSE328363")

output_file <- file.path(project_dir, "results", "GSE328363_QC_removed_cells.txt")

# ------------------------------------------------------------
# Find RDS files
# ------------------------------------------------------------

rds_files <- list.files(
    input_dir,
    pattern = "\\.rds$",
    full.names = TRUE
)

if (length(rds_files) == 0) {
    stop("No RDS files found in: ", input_dir)
}

# ------------------------------------------------------------
# Start output
# ------------------------------------------------------------

sink(output_file)

cat("====================================================\n")
cat("GSE328363 - QC REMOVED CELL INSPECTION\n")
cat("====================================================\n\n")

cat("PROPOSED QC THRESHOLDS\n")
cat("nFeature_RNA >= 500\n")
cat("percent.mt < 10\n")
cat("doublet_class == singlet\n\n")

cat("IMPORTANT:\n")
cat("This is an inspection only.\n")
cat("No cells are removed.\n")
cat("No input RDS files are modified.\n\n")

# ------------------------------------------------------------
# Process each file
# ------------------------------------------------------------

for (path in rds_files) {

    cat("----------------------------------------------------\n")
    cat("FILE: ", basename(path), "\n", sep = "")
    cat("----------------------------------------------------\n\n")

    x <- readRDS(path)

    metadata <- x[[]]

    # --------------------------------------------------------
    # Identify cells failing QC
    # --------------------------------------------------------

    fail_nFeature <- metadata$nFeature_RNA < 500

    fail_mt <- metadata$percent.mt >= 10

    fail_doublet <- metadata$doublet_class != "singlet"

    fail_any <- fail_nFeature | fail_mt | fail_doublet

    removed <- metadata[fail_any, , drop = FALSE]

    # --------------------------------------------------------
    # Basic summary
    # --------------------------------------------------------

    cat("TOTAL CELLS: ", nrow(metadata), "\n\n", sep = "")

    cat("CELLS FAILING nFeature_RNA < 500: ",
        sum(fail_nFeature), "\n", sep = "")

    cat("CELLS FAILING percent.mt >= 10: ",
        sum(fail_mt), "\n", sep = "")

    cat("CELLS FAILING doublet_class != singlet: ",
        sum(fail_doublet), "\n\n", sep = "")

    cat("TOTAL CELLS REMOVED BY COMBINED FILTER: ",
        sum(fail_any), "\n\n", sep = "")

    # --------------------------------------------------------
    # Detailed inspection
    # --------------------------------------------------------

    if (nrow(removed) == 0) {

        cat("No cells would be removed from this dataset.\n\n")

    } else {

        cat("REMOVED CELLS BY REASON\n")
        cat("-----------------------\n")

        if (sum(fail_nFeature) > 0) {

            cat("\nCells with nFeature_RNA < 500:\n")

            tmp <- metadata[fail_nFeature, , drop = FALSE]

            cat("Count: ", nrow(tmp), "\n", sep = "")

            cat("nFeature_RNA values:\n")
            print(sort(tmp$nFeature_RNA))

            if ("final_annotation" %in% colnames(tmp)) {
                cat("\nCell types:\n")
                print(table(tmp$final_annotation))
            }

            if ("genotype" %in% colnames(tmp)) {
                cat("\nGenotypes:\n")
                print(table(tmp$genotype))
            }

            if ("sex" %in% colnames(tmp)) {
                cat("\nSex:\n")
                print(table(tmp$sex))
            }
        }

        # ----------------------------------------------------
        # Mitochondrial failures
        # ----------------------------------------------------

        if (sum(fail_mt) > 0) {

            cat("\nCells with percent.mt >= 10:\n")

            tmp <- metadata[fail_mt, , drop = FALSE]

            cat("Count: ", nrow(tmp), "\n", sep = "")

            cat("percent.mt values:\n")
            print(sort(tmp$percent.mt))

            if ("final_annotation" %in% colnames(tmp)) {
                cat("\nCell types:\n")
                print(table(tmp$final_annotation))
            }

            if ("genotype" %in% colnames(tmp)) {
                cat("\nGenotypes:\n")
                print(table(tmp$genotype))
            }
        }

        # ----------------------------------------------------
        # Doublet failures
        # ----------------------------------------------------

        if (sum(fail_doublet) > 0) {

            cat("\nCells classified as non-singlet:\n")

            tmp <- metadata[fail_doublet, , drop = FALSE]

            cat("Count: ", nrow(tmp), "\n", sep = "")

            cat("\ndoublet_class:\n")
            print(table(tmp$doublet_class))

            if ("doublet_class_RNA" %in% colnames(tmp)) {
                cat("\ndoublet_class_RNA:\n")
                print(table(tmp$doublet_class_RNA))
            }

            if ("doublet_class_ATAC" %in% colnames(tmp)) {
                cat("\ndoublet_class_ATAC:\n")
                print(table(tmp$doublet_class_ATAC))
            }

            if ("final_annotation" %in% colnames(tmp)) {
                cat("\nCell types:\n")
                print(table(tmp$final_annotation))
            }

            if ("genotype" %in% colnames(tmp)) {
                cat("\nGenotypes:\n")
                print(table(tmp$genotype))
            }
        }

        # ----------------------------------------------------
        # Combined removed cells
        # ----------------------------------------------------

        cat("\nALL REMOVED CELLS\n")
        cat("-----------------\n")

        cat("Number of cells: ", nrow(removed), "\n\n", sep = "")

        cat("Cell types:\n")
        if ("final_annotation" %in% colnames(removed)) {
            print(table(removed$final_annotation))
        }

        cat("\nGenotypes:\n")
        if ("genotype" %in% colnames(removed)) {
            print(table(removed$genotype))
        }

        cat("\nSex:\n")
        if ("sex" %in% colnames(removed)) {
            print(table(removed$sex))
        }
    }

    cat("\n")

    rm(x)
    gc()
}

# ------------------------------------------------------------
# Finish
# ------------------------------------------------------------

cat("====================================================\n")
cat("QC removed-cell inspection finished\n")
cat("====================================================\n")
cat("No cells were removed.\n")
cat("No input RDS files were modified.\n")
cat("Output: ", output_file, "\n", sep = "")

sink()

cat("Inspection finished successfully.\n")
cat("Output: ", output_file, "\n", sep = "")
