#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)

input_dir <- file.path(project_dir, "data", "GSE328363_filtered")
output_dir <- file.path(project_dir, "results")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(
  input_dir,
  pattern = "\\.rds$",
  full.names = TRUE
)

cat("====================================================\n")
cat("GSE328363 - FILTERED DATA SUMMARY\n")
cat("====================================================\n\n")

cat("Found", length(files), "filtered RDS files\n\n")

summary_list <- list()
genotype_tables <- list()
celltype_tables <- list()

for (f in files) {

  fname <- basename(f)

  cat("Reading:", fname, "\n")

  obj <- readRDS(f)
  meta <- obj[[]]

  # --------------------------------------------------
  # BASIC INFORMATION
  # --------------------------------------------------

  n_cells <- ncol(obj)
  n_genes <- nrow(obj)

  # --------------------------------------------------
  # BIOLOGICAL INFORMATION
  # --------------------------------------------------

  tissue <- if ("tissue" %in% colnames(meta)) {
    paste(unique(meta$tissue), collapse = ";")
  } else {
    NA
  }

  timepoint <- if ("timepoint" %in% colnames(meta)) {
    paste(unique(meta$timepoint), collapse = ";")
  } else {
    NA
  }

  sex <- if ("sex" %in% colnames(meta)) {
    paste(unique(meta$sex), collapse = ";")
  } else {
    NA
  }

  # --------------------------------------------------
  # GENOTYPE
  # --------------------------------------------------

  if ("genotype" %in% colnames(meta)) {

    genotype_count <- as.data.frame(
      table(meta$genotype),
      stringsAsFactors = FALSE
    )

    colnames(genotype_count) <- c("genotype", "cells")

    genotype_count$file <- fname

    genotype_tables[[fname]] <- genotype_count
  }

  # --------------------------------------------------
  # CELL TYPE
  # --------------------------------------------------

  if ("final_annotation" %in% colnames(meta)) {

    celltype_count <- as.data.frame(
      table(meta$final_annotation),
      stringsAsFactors = FALSE
    )

    colnames(celltype_count) <- c("cell_type", "cells")

    celltype_count$file <- fname

    celltype_tables[[fname]] <- celltype_count
  }

  # --------------------------------------------------
  # SUMMARY
  # --------------------------------------------------

  summary_list[[fname]] <- data.frame(
    file = fname,
    cells = n_cells,
    genes = n_genes,
    tissue = tissue,
    timepoint = timepoint,
    sex = sex,
    stringsAsFactors = FALSE
  )
}

# ====================================================
# COMBINE SUMMARY
# ====================================================

summary_df <- do.call(rbind, summary_list)

write.table(
  summary_df,
  file = file.path(
    output_dir,
    "GSE328363_filtered_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ====================================================
# COMBINE GENOTYPE COUNTS
# ====================================================

if (length(genotype_tables) > 0) {

  genotype_df <- do.call(rbind, genotype_tables)

  genotype_df <- genotype_df[, c(
    "file",
    "genotype",
    "cells"
  )]

  write.table(
    genotype_df,
    file = file.path(
      output_dir,
      "GSE328363_filtered_genotype_counts.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# ====================================================
# COMBINE CELL TYPE COUNTS
# ====================================================

if (length(celltype_tables) > 0) {

  celltype_df <- do.call(rbind, celltype_tables)

  celltype_df <- celltype_df[, c(
    "file",
    "cell_type",
    "cells"
  )]

  write.table(
    celltype_df,
    file = file.path(
      output_dir,
      "GSE328363_filtered_celltype_counts.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# ====================================================
# GENOTYPE × CELL TYPE COUNTS
# ====================================================

joint_tables <- list()

for (f in files) {

  fname <- basename(f)

  obj <- readRDS(f)
  meta <- obj[[]]

  if (
    "genotype" %in% colnames(meta) &&
    "final_annotation" %in% colnames(meta)
  ) {

    tab <- as.data.frame(
      table(
        genotype = meta$genotype,
        cell_type = meta$final_annotation
      ),
      stringsAsFactors = FALSE
    )

    tab$file <- fname

    joint_tables[[fname]] <- tab
  }
}

if (length(joint_tables) > 0) {

  joint_df <- do.call(rbind, joint_tables)

  joint_df <- joint_df[, c(
    "file",
    "genotype",
    "cell_type",
    "Freq"
  )]

  colnames(joint_df)[4] <- "cells"

  write.table(
    joint_df,
    file = file.path(
      output_dir,
      "GSE328363_filtered_genotype_celltype_counts.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# ====================================================
# TEXT REPORT
# ====================================================

report_file <- file.path(
  output_dir,
  "GSE328363_filtered_summary.txt"
)

sink(report_file)

cat("====================================================\n")
cat("GSE328363 - FILTERED DATA SUMMARY\n")
cat("====================================================\n\n")

cat("FILTERED DATASETS\n")
cat("----------------------------------------------------\n\n")

print(summary_df, row.names = FALSE)

cat("\n\n")

cat("TOTAL CELLS ACROSS FILTERED DATASETS\n")
cat("----------------------------------------------------\n")

cat(sum(summary_df$cells), "\n")

cat("\n\n")

cat("GENOTYPE COUNTS\n")
cat("----------------------------------------------------\n\n")

if (exists("genotype_df")) {
  print(genotype_df, row.names = FALSE)
}

cat("\n\n")

cat("CELL TYPE COUNTS\n")
cat("----------------------------------------------------\n\n")

if (exists("celltype_df")) {
  print(celltype_df, row.names = FALSE)
}

cat("\n\n")

cat("GENOTYPE × CELL TYPE COUNTS\n")
cat("----------------------------------------------------\n\n")

if (exists("joint_df")) {
  print(joint_df, row.names = FALSE)
}

cat("\n\n")
cat("====================================================\n")
cat("FILTERED DATA SUMMARY FINISHED\n")
cat("====================================================\n")

sink()

cat("\n")
cat("Summary written to:\n")
cat(file.path(
  output_dir,
  "GSE328363_filtered_summary.txt"
), "\n")

cat("\n")
cat("Generated tables:\n")
cat("- GSE328363_filtered_summary.tsv\n")
cat("- GSE328363_filtered_genotype_counts.tsv\n")
cat("- GSE328363_filtered_celltype_counts.tsv\n")
cat("- GSE328363_filtered_genotype_celltype_counts.tsv\n")
