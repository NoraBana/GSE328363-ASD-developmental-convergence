#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

# ============================================================
# GSE328363 - Seurat object inventory
#
# Purpose:
#   Summarize the structure and biological metadata of all
#   Seurat RDS objects from GSE328363.
#
# Input:
#   PATH_TO_PROJECT/data/GSE328363/*.rds
#
# Output:
#   PATH_TO_PROJECT/results/GSE328363_inventory.tsv
#
# IMPORTANT:
#   This script only reads the RDS files.
#   It does NOT modify them.
# ============================================================


input_dir <- file.path(project_dir, "data", "GSE328363")

output_file <- file.path(project_dir, "results", "GSE328363_inventory.tsv")


# ============================================================
# Find RDS files
# ============================================================

rds_files <- list.files(
    input_dir,
    pattern = "\\.rds$",
    full.names = TRUE
)

if (length(rds_files) == 0) {
    stop("No RDS files found in: ", input_dir)
}

cat("\n")
cat("============================================================\n")
cat(" GSE328363 - Seurat object inventory\n")
cat("============================================================\n")
cat("\n")
cat("Input directory:\n")
cat(" ", input_dir, "\n\n")
cat("RDS files found:", length(rds_files), "\n")
cat("\n")


# ============================================================
# Helper functions
# ============================================================

collapse_unique <- function(x) {

    x <- unique(as.character(x))
    x <- x[!is.na(x)]
    x <- x[x != ""]

    paste(x, collapse = ";")
}


make_counts <- function(x) {

    x <- as.character(x)
    x <- x[!is.na(x)]
    x <- x[x != ""]

    tab <- sort(table(x), decreasing = TRUE)

    paste(
        names(tab),
        as.integer(tab),
        sep = "=",
        collapse = ";"
    )
}


# ============================================================
# Process one Seurat object
# ============================================================

inspect_one <- function(path) {

    file_name <- basename(path)

    cat("------------------------------------------------------------\n")
    cat("Reading:", file_name, "\n")
    cat("------------------------------------------------------------\n")

    x <- readRDS(path)

    metadata <- x[[]]

    # --------------------------------------------------------
    # Basic information
    # --------------------------------------------------------

    genes <- nrow(x)
    cells <- ncol(x)

    assays <- collapse_unique(Assays(x))
    reductions <- collapse_unique(Reductions(x))

    metadata_columns <- ncol(metadata)

    # --------------------------------------------------------
    # Biological metadata
    # --------------------------------------------------------

    genotype <- if ("genotype" %in% colnames(metadata)) {
        collapse_unique(metadata$genotype)
    } else {
        NA_character_
    }

    tissue <- if ("tissue" %in% colnames(metadata)) {
        collapse_unique(metadata$tissue)
    } else {
        NA_character_
    }

    timepoint <- if ("timepoint" %in% colnames(metadata)) {
        collapse_unique(metadata$timepoint)
    } else {
        NA_character_
    }

    sex <- if ("sex" %in% colnames(metadata)) {
        collapse_unique(metadata$sex)
    } else {
        NA_character_
    }

    # --------------------------------------------------------
    # Cell-type annotation
    # --------------------------------------------------------

    cell_types <- if ("final_annotation" %in% colnames(metadata)) {
        collapse_unique(metadata$final_annotation)
    } else {
        NA_character_
    }

    # --------------------------------------------------------
    # Doublet information
    # --------------------------------------------------------

    doublet_class <- if ("doublet_class" %in% colnames(metadata)) {
        collapse_unique(metadata$doublet_class)
    } else {
        NA_character_
    }

    doublet_class_RNA <- if ("doublet_class_RNA" %in% colnames(metadata)) {
        collapse_unique(metadata$doublet_class_RNA)
    } else {
        NA_character_
    }

    doublet_class_ATAC <- if ("doublet_class_ATAC" %in% colnames(metadata)) {
        collapse_unique(metadata$doublet_class_ATAC)
    } else {
        NA_character_
    }

    # --------------------------------------------------------
    # Count distributions
    # --------------------------------------------------------

    genotype_counts <- if ("genotype" %in% colnames(metadata)) {
        make_counts(metadata$genotype)
    } else {
        NA_character_
    }

    cell_type_counts <- if ("final_annotation" %in% colnames(metadata)) {
        make_counts(metadata$final_annotation)
    } else {
        NA_character_
    }

    sex_counts <- if ("sex" %in% colnames(metadata)) {
        make_counts(metadata$sex)
    } else {
        NA_character_
    }

    doublet_counts <- if ("doublet_class" %in% colnames(metadata)) {
        make_counts(metadata$doublet_class)
    } else {
        NA_character_
    }

    # --------------------------------------------------------
    # Return one-row data frame
    # --------------------------------------------------------

    result <- data.frame(
        file = file_name,
        genes = genes,
        cells = cells,
        assays = assays,
        reductions = reductions,
        metadata_columns = metadata_columns,
        genotype = genotype,
        genotype_counts = genotype_counts,
        tissue = tissue,
        timepoint = timepoint,
        sex = sex,
        sex_counts = sex_counts,
        cell_types = cell_types,
        cell_type_counts = cell_type_counts,
        doublet_class = doublet_class,
        doublet_counts = doublet_counts,
        doublet_class_RNA = doublet_class_RNA,
        doublet_class_ATAC = doublet_class_ATAC,
        stringsAsFactors = FALSE
    )

    # --------------------------------------------------------
    # Human-readable terminal summary
    # --------------------------------------------------------

    cat("\n")
    cat("  Class:          ", class(x)[1], "\n", sep = "")
    cat("  Genes:          ", format(genes, big.mark = ","), "\n", sep = "")
    cat("  Cells:          ", format(cells, big.mark = ","), "\n", sep = "")
    cat("  Assays:         ", assays, "\n", sep = "")
    cat("  Reductions:     ", reductions, "\n", sep = "")
    cat("  Metadata cols:  ", metadata_columns, "\n", sep = "")

    cat("\n")
    cat("  Tissue:         ", tissue, "\n", sep = "")
    cat("  Timepoint:      ", timepoint, "\n", sep = "")
    cat("  Sex:            ", sex, "\n", sep = "")

    if ("sex" %in% colnames(metadata)) {
        cat("  Sex counts:     ", sex_counts, "\n", sep = "")
    }

    cat("\n")
    cat("  Genotypes:\n")

    if ("genotype" %in% colnames(metadata)) {

        genotype_tab <- sort(
            table(metadata$genotype),
            decreasing = TRUE
        )

        for (i in seq_along(genotype_tab)) {
            cat(
                sprintf(
                    "    %-12s %6d cells\n",
                    names(genotype_tab)[i],
                    as.integer(genotype_tab[i])
                )
            )
        }
    }

    cat("\n")
    cat("  Cell types:\n")

    if ("final_annotation" %in% colnames(metadata)) {

        celltype_tab <- sort(
            table(metadata$final_annotation),
            decreasing = TRUE
        )

        for (i in seq_along(celltype_tab)) {
            cat(
                sprintf(
                    "    %-35s %6d cells\n",
                    names(celltype_tab)[i],
                    as.integer(celltype_tab[i])
                )
            )
        }
    }

    cat("\n")
    cat("  Doublets:       ", doublet_class, "\n", sep = "")
    cat("  RNA doublets:   ", doublet_class_RNA, "\n", sep = "")
    cat("  ATAC doublets:  ", doublet_class_ATAC, "\n", sep = "")

    cat("\n")

    rm(x)
    rm(metadata)

    invisible(result)
}


# ============================================================
# Process all files
# ============================================================

results <- lapply(rds_files, inspect_one)

inventory <- do.call(rbind, results)


# ============================================================
# Write TSV
# ============================================================

write.table(
    inventory,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
)


# ============================================================
# Final summary
# ============================================================

cat("============================================================\n")
cat(" INVENTORY SUMMARY\n")
cat("============================================================\n\n")

cat(
    sprintf(
        "%-48s %10s %10s %12s\n",
        "File",
        "Genes",
        "Cells",
        "Metadata"
    )
)

cat(
    paste(
        rep("-", 84),
        collapse = ""
    ),
    "\n"
)

for (i in seq_len(nrow(inventory))) {

    cat(
        sprintf(
            "%-48s %10s %10s %12s\n",
            substr(inventory$file[i], 1, 48),
            format(inventory$genes[i], big.mark = ","),
            format(inventory$cells[i], big.mark = ","),
            inventory$metadata_columns[i]
        )
    )
}

cat("\n")

total_cells <- sum(inventory$cells)

cat(
    "Total cells across all objects: ",
    format(total_cells, big.mark = ","),
    "\n",
    sep = ""
)

cat(
    "Output file: ",
    output_file,
    "\n",
    sep = ""
)

cat("\n")
cat("============================================================\n")
cat(" No input files were modified.\n")
cat(" Inventory finished successfully.\n")
cat("============================================================\n")
