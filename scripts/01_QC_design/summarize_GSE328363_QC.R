#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

# ============================================================
# GSE328363 - QC summary
#
# Purpose:
#   Summarize quality-control metrics from all Seurat RDS
#   objects in GSE328363.
#
# IMPORTANT:
#   This script ONLY reads the RDS files.
#   It does NOT filter cells.
#   It does NOT modify the RDS objects.
#
# Input:
#   PATH_TO_PROJECT/data/GSE328363/*.rds
#
# Output:
#   PATH_TO_PROJECT/results/GSE328363_QC_summary.txt
# ============================================================


# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

input_dir <- file.path(project_dir, "data", "GSE328363")

output_file <- file.path(project_dir, "results", "GSE328363_QC_summary.txt")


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
# Helper functions
# ------------------------------------------------------------

write_line <- function(text = "") {
    cat(text, "\n", file = output_file, append = TRUE)
}


write_separator <- function() {
    write_line("----------------------------------------------------")
}


# ------------------------------------------------------------
# Start output file
# ------------------------------------------------------------

if (file.exists(output_file)) {
    file.remove(output_file)
}

write_line("====================================================")
write_line("GSE328363 - QC SUMMARY")
write_line("====================================================")
write_line("")
write_line("This report summarizes QC-related metadata")
write_line("already present in the original Seurat objects.")
write_line("")
write_line("No cells were filtered.")
write_line("No input files were modified.")
write_line("")


# ------------------------------------------------------------
# Process each Seurat object
# ------------------------------------------------------------

for (path in rds_files) {

    file_name <- basename(path)

    write_separator()
    write_line(paste("FILE:", file_name))
    write_separator()
    write_line("")

    cat("Reading:", file_name, "\n")

    x <- readRDS(path)

    metadata <- x[[]]


    # --------------------------------------------------------
    # Basic dataset information
    # --------------------------------------------------------

    write_line("DATASET")
    write_line(paste("Cells:", ncol(x)))
    write_line(paste("Genes:", nrow(x)))
    write_line("")


    # --------------------------------------------------------
    # Biological information
    # --------------------------------------------------------

    write_line("BIOLOGICAL INFORMATION")

    if ("tissue" %in% colnames(metadata)) {
        write_line(
            paste(
                "Tissue:",
                paste(unique(metadata$tissue), collapse = ", ")
            )
        )
    }

    if ("timepoint" %in% colnames(metadata)) {
        write_line(
            paste(
                "Timepoint:",
                paste(unique(metadata$timepoint), collapse = ", ")
            )
        )
    }

    if ("sex" %in% colnames(metadata)) {

        write_line("Sex:")

        sex_table <- table(metadata$sex, useNA = "ifany")

        for (i in seq_along(sex_table)) {
            write_line(
                paste(
                    "  ",
                    names(sex_table)[i],
                    "=",
                    as.integer(sex_table[i])
                )
            )
        }
    }

    write_line("")


    # --------------------------------------------------------
    # Genotype
    # --------------------------------------------------------

    if ("genotype" %in% colnames(metadata)) {

        write_line("GENOTYPE")

        genotype_table <- sort(
            table(metadata$genotype, useNA = "ifany"),
            decreasing = TRUE
        )

        for (i in seq_along(genotype_table)) {

            write_line(
                paste(
                    "  ",
                    names(genotype_table)[i],
                    "=",
                    as.integer(genotype_table[i])
                )
            )
        }

        write_line("")
    }


    # --------------------------------------------------------
    # Cell type
    # --------------------------------------------------------

    if ("final_annotation" %in% colnames(metadata)) {

        write_line("FINAL CELL-TYPE ANNOTATION")

        celltype_table <- sort(
            table(metadata$final_annotation, useNA = "ifany"),
            decreasing = TRUE
        )

        for (i in seq_along(celltype_table)) {

            write_line(
                paste(
                    "  ",
                    names(celltype_table)[i],
                    "=",
                    as.integer(celltype_table[i])
                )
            )
        }

        write_line("")
    }


    # --------------------------------------------------------
    # Doublets
    # --------------------------------------------------------

    write_line("DOUBLET INFORMATION")

    if ("doublet_class" %in% colnames(metadata)) {

        tab <- table(metadata$doublet_class, useNA = "ifany")

        write_line("doublet_class:")

        for (i in seq_along(tab)) {
            write_line(
                paste(
                    "  ",
                    names(tab)[i],
                    "=",
                    as.integer(tab[i])
                )
            )
        }
    }

    if ("doublet_class_RNA" %in% colnames(metadata)) {

        tab <- table(metadata$doublet_class_RNA, useNA = "ifany")

        write_line("doublet_class_RNA:")

        for (i in seq_along(tab)) {
            write_line(
                paste(
                    "  ",
                    names(tab)[i],
                    "=",
                    as.integer(tab[i])
                )
            )
        }
    }

    if ("doublet_class_ATAC" %in% colnames(metadata)) {

        tab <- table(metadata$doublet_class_ATAC, useNA = "ifany")

        write_line("doublet_class_ATAC:")

        for (i in seq_along(tab)) {
            write_line(
                paste(
                    "  ",
                    names(tab)[i],
                    "=",
                    as.integer(tab[i])
                )
            )
        }
    }

    write_line("")


    # --------------------------------------------------------
    # QC metrics
    # --------------------------------------------------------

    write_line("QC METRICS")

    qc_columns <- c(
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt",
        "nCount_ATAC",
        "nFeature_ATAC",
        "nucleosome_signal",
        "nucleosome_percentile",
        "TSS.enrichment",
        "TSS.percentile"
    )

    for (qc in qc_columns) {

        if (qc %in% colnames(metadata)) {

            values <- metadata[[qc]]

            values <- values[is.finite(values)]

            if (length(values) > 0) {

                write_line(paste(qc, ":"))

                write_line(
                    paste(
                        "  N =",
                        length(values)
                    )
                )

                write_line(
                    paste(
                        "  Min =",
                        signif(min(values), 5)
                    )
                )

                write_line(
                    paste(
                        "  Q1 =",
                        signif(quantile(values, 0.25), 5)
                    )
                )

                write_line(
                    paste(
                        "  Median =",
                        signif(median(values), 5)
                    )
                )

                write_line(
                    paste(
                        "  Mean =",
                        signif(mean(values), 5)
                    )
                )

                write_line(
                    paste(
                        "  Q3 =",
                        signif(quantile(values, 0.75), 5)
                    )
                )

                write_line(
                    paste(
                        "  Max =",
                        signif(max(values), 5)
                    )
                )
            }

        } else {

            write_line(
                paste(
                    qc,
                    ": NOT AVAILABLE"
                )
            )
        }

        write_line("")
    }


    # --------------------------------------------------------
    # Missing values
    # --------------------------------------------------------

    write_line("MISSING VALUES IN QC METRICS")

    for (qc in qc_columns) {

        if (qc %in% colnames(metadata)) {

            missing <- sum(
                is.na(metadata[[qc]])
            )

            write_line(
                paste(
                    "  ",
                    qc,
                    "=",
                    missing
                )
            )
        }
    }

    write_line("")


    # --------------------------------------------------------
    # Finish dataset
    # --------------------------------------------------------

    rm(x)
    rm(metadata)

    invisible(gc())
}


# ------------------------------------------------------------
# Final message
# ------------------------------------------------------------

write_line("====================================================")
write_line("QC summary finished successfully")
write_line("====================================================")
write_line("")
write_line(paste("Files processed:", length(rds_files)))
write_line(paste("Output:", output_file))
write_line("")
write_line("IMPORTANT:")
write_line("No cells were filtered.")
write_line("No input RDS files were modified.")
write_line("QC thresholds have NOT been chosen yet.")
write_line("")


cat("\n====================================================\n")
cat("QC summary finished successfully\n")
cat("====================================================\n")
cat("Files processed:", length(rds_files), "\n")
cat("Output:", output_file, "\n")
cat("No input files were modified.\n")
cat("====================================================\n")
