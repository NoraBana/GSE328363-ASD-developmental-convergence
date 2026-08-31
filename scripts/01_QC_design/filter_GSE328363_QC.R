#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

# ============================================================
# GSE328363 - QC FILTERING
#
# Purpose:
#   Apply the predefined QC thresholds to the original
#   Seurat objects and create filtered copies.
#
# QC thresholds:
#   nFeature_RNA >= 500
#   percent.mt < 10
#   doublet_class == "singlet"
#
# IMPORTANT:
#   Original RDS files are NOT modified.
#   Filtered objects are saved as new RDS files.
# ============================================================


# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

input_dir <- file.path(project_dir, "data", "GSE328363")

output_dir <- file.path(project_dir, "data", "GSE328363_filtered")

report_file <- file.path(project_dir, "results", "GSE328363_QC_filtering_report.txt")


# ------------------------------------------------------------
# Create output directory if necessary
# ------------------------------------------------------------

if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
}


# ------------------------------------------------------------
# Find input RDS files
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
# Start report
# ------------------------------------------------------------

sink(report_file)

cat("====================================================\n")
cat("GSE328363 - QC FILTERING REPORT\n")
cat("====================================================\n\n")

cat("QC THRESHOLDS\n")
cat("----------------------------------------------------\n")
cat("nFeature_RNA >= 500\n")
cat("percent.mt < 10\n")
cat("doublet_class == singlet\n\n")

cat("IMPORTANT\n")
cat("Original RDS files were NOT modified.\n")
cat("Filtered objects were saved as new RDS files.\n\n")


# ------------------------------------------------------------
# Store summary results
# ------------------------------------------------------------

summary_list <- list()


# ------------------------------------------------------------
# Process each dataset
# ------------------------------------------------------------

for (path in rds_files) {

    file_name <- basename(path)

    cat("----------------------------------------------------\n")
    cat("FILE: ", file_name, "\n", sep = "")
    cat("----------------------------------------------------\n\n")

    # --------------------------------------------------------
    # Read object
    # --------------------------------------------------------

    x <- readRDS(path)

    metadata <- x[[]]

    total_cells <- ncol(x)


    # --------------------------------------------------------
    # QC filters
    # --------------------------------------------------------

    keep <- (
        metadata$nFeature_RNA >= 500 &
        metadata$percent.mt < 10 &
        metadata$doublet_class == "singlet"
    )

    removed <- sum(!keep)
    retained <- sum(keep)

    retention_percent <- retained / total_cells * 100
    removed_percent <- removed / total_cells * 100


    # --------------------------------------------------------
    # Report filtering result
    # --------------------------------------------------------

    cat("INPUT CELLS\n")
    cat("  ", total_cells, "\n\n", sep = "")

    cat("REMOVED CELLS\n")
    cat("  ", removed, "\n", sep = "")

    cat("RETAINED CELLS\n")
    cat("  ", retained, "\n\n", sep = "")

    cat("REMOVED (%)\n")
    cat("  ", round(removed_percent, 3), "%\n\n", sep = "")

    cat("RETAINED (%)\n")
    cat("  ", round(retention_percent, 3), "%\n\n", sep = "")


    # --------------------------------------------------------
    # Cell-type composition before filtering
    # --------------------------------------------------------

    if ("final_annotation" %in% colnames(metadata)) {

        cat("CELL TYPES BEFORE FILTERING\n")
        print(table(metadata$final_annotation))

        cat("\n")
    }


    # --------------------------------------------------------
    # Cell-type composition after filtering
    # --------------------------------------------------------

    filtered_metadata <- metadata[keep, , drop = FALSE]

    if ("final_annotation" %in% colnames(filtered_metadata)) {

        cat("CELL TYPES AFTER FILTERING\n")
        print(table(filtered_metadata$final_annotation))

        cat("\n")
    }


    # --------------------------------------------------------
    # Genotype composition after filtering
    # --------------------------------------------------------

    if ("genotype" %in% colnames(filtered_metadata)) {

        cat("GENOTYPES AFTER FILTERING\n")
        print(table(filtered_metadata$genotype))

        cat("\n")
    }


    # --------------------------------------------------------
    # Apply filter
    # --------------------------------------------------------

    x_filtered <- subset(
        x,
        cells = colnames(x)[keep]
    )


    # --------------------------------------------------------
    # Save filtered object
    # --------------------------------------------------------

    output_file <- file.path(
        output_dir,
        file_name
    )

    saveRDS(
        x_filtered,
        file = output_file
    )

    cat("FILTERED RDS\n")
    cat("  ", output_file, "\n\n", sep = "")


    # --------------------------------------------------------
    # Store summary
    # --------------------------------------------------------

    summary_list[[file_name]] <- data.frame(
        file = file_name,
        input_cells = total_cells,
        removed_cells = removed,
        retained_cells = retained,
        removed_percent = round(removed_percent, 3),
        retained_percent = round(retention_percent, 3),
        stringsAsFactors = FALSE
    )


    # --------------------------------------------------------
    # Free memory
    # --------------------------------------------------------

    rm(x)
    rm(x_filtered)
    rm(metadata)
    rm(filtered_metadata)

    gc()

}


# ------------------------------------------------------------
# Combined summary
# ------------------------------------------------------------

summary_table <- do.call(
    rbind,
    summary_list
)

cat("====================================================\n")
cat("OVERALL FILTERING SUMMARY\n")
cat("====================================================\n\n")

print(summary_table)

cat("\n")


# ------------------------------------------------------------
# Overall cell numbers
# ------------------------------------------------------------

total_input <- sum(summary_table$input_cells)

total_removed <- sum(summary_table$removed_cells)

total_retained <- sum(summary_table$retained_cells)

overall_retention <- total_retained / total_input * 100

overall_removed <- total_removed / total_input * 100


cat("TOTAL INPUT CELLS\n")
cat("  ", total_input, "\n\n", sep = "")

cat("TOTAL REMOVED CELLS\n")
cat("  ", total_removed, "\n\n", sep = "")

cat("TOTAL RETAINED CELLS\n")
cat("  ", total_retained, "\n\n", sep = "")

cat("OVERALL REMOVED\n")
cat("  ", round(overall_removed, 3), "%\n\n", sep = "")

cat("OVERALL RETAINED\n")
cat("  ", round(overall_retention, 3), "%\n\n", sep = "")


# ------------------------------------------------------------
# Final message
# ------------------------------------------------------------

cat("====================================================\n")
cat("QC FILTERING FINISHED SUCCESSFULLY\n")
cat("====================================================\n")

cat("Original RDS files were NOT modified.\n")
cat("Filtered RDS files are stored in:\n")
cat(output_dir, "\n\n")

cat("QC report:\n")
cat(report_file, "\n")

sink()

cat("QC filtering finished successfully.\n")
cat("Report: ", report_file, "\n", sep = "")
cat("Filtered data: ", output_dir, "\n", sep = "")
