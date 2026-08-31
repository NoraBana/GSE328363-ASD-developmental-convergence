#!/usr/bin/env Rscript

library(Seurat)
library(Matrix)
library(dplyr)

# ============================================================
# GSE328363 - PSEUDOBULK AGGREGATION
# ============================================================

project_dir <- "PATH_TO_PROJECT"

input_dir <- file.path(
  project_dir,
  "data",
  "GSE328363_filtered"
)

output_dir <- file.path(
  project_dir,
  "results",
  "pseudobulk"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("====================================================\n")
cat("GSE328363 - PSEUDOBULK AGGREGATION\n")
cat("====================================================\n\n")

# ------------------------------------------------------------
# FIND RDS FILES
# ------------------------------------------------------------

files <- list.files(
  input_dir,
  pattern = "\\.rds$",
  full.names = TRUE
)

cat("RDS files found:", length(files), "\n\n")

# ------------------------------------------------------------
# PROCESS EACH RDS
# ------------------------------------------------------------

all_counts <- list()
all_metadata <- list()

for (f in files) {

  fname <- basename(f)

  cat("----------------------------------------------------\n")
  cat("Reading:", fname, "\n")
  cat("----------------------------------------------------\n")

  obj <- readRDS(f)

  meta <- obj[[]]

  # ----------------------------------------------------------
  # REQUIRED METADATA
  # ----------------------------------------------------------

  required <- c(
    "sample",
    "multiplex_id",
    "genotype",
    "sex",
    "tissue",
    "timepoint",
    "final_annotation"
  )

  missing <- required[
    !required %in% colnames(meta)
  ]

  if (length(missing) > 0) {
    stop(
      "Missing metadata in ",
      fname,
      ": ",
      paste(missing, collapse = ", ")
    )
  }

  # ----------------------------------------------------------
  # RNA COUNTS
  # ----------------------------------------------------------

  counts <- GetAssayData(
    obj,
    assay = "RNA",
    layer = "counts"
  )

  cat("Genes:", nrow(counts), "\n")
  cat("Cells:", ncol(counts), "\n")

  # ----------------------------------------------------------
  # VALIDATE SAMPLE IDs
  # ----------------------------------------------------------

  if (any(is.na(meta$sample))) {
    stop("NA values found in sample")
  }

  if (any(is.na(meta$final_annotation))) {
    stop("NA values found in final_annotation")
  }

  # ----------------------------------------------------------
  # CREATE PSEUDOBULK GROUP
  #
  # One pseudobulk sample =
  # one biological animal + one cell type
  # ----------------------------------------------------------

  meta$pseudobulk_id <- paste(
    meta$sample,
    meta$final_annotation,
    sep = "__"
  )

  groups <- unique(meta$pseudobulk_id)

  cat(
    "Pseudobulk groups in this file:",
    length(groups),
    "\n"
  )

  # ----------------------------------------------------------
  # AGGREGATE COUNTS
  # ----------------------------------------------------------

  pb_list <- vector(
    "list",
    length(groups)
  )

  pb_meta <- vector(
    "list",
    length(groups)
  )

  for (i in seq_along(groups)) {

    g <- groups[i]

    cells <- which(
      meta$pseudobulk_id == g
    )

    # Sum gene counts across cells
    pb_counts <- Matrix::rowSums(
      counts[, cells, drop = FALSE]
    )

    pb_list[[i]] <- pb_counts

    first_cell <- cells[1]

    pb_meta[[i]] <- data.frame(
      pseudobulk_id = g,
      sample = meta$sample[first_cell],
      multiplex_id = meta$multiplex_id[first_cell],
      genotype = meta$genotype[first_cell],
      sex = meta$sex[first_cell],
      tissue = meta$tissue[first_cell],
      timepoint = meta$timepoint[first_cell],
      cell_type = meta$final_annotation[first_cell],
      source_file = fname,
      n_cells = length(cells),
      stringsAsFactors = FALSE
    )
  }

  # ----------------------------------------------------------
  # STORE
  # ----------------------------------------------------------

  pb_matrix <- do.call(
    cbind,
    pb_list
  )

  colnames(pb_matrix) <- groups

  pb_metadata <- bind_rows(pb_meta)

  all_counts[[fname]] <- pb_matrix
  all_metadata[[fname]] <- pb_metadata

  rm(
    obj,
    counts,
    meta,
    pb_matrix,
    pb_metadata,
    pb_list,
    pb_meta
  )

  gc()
}

# ============================================================
# COMBINE ALL RDS FILES
# ============================================================

cat("\n====================================================\n")
cat("COMBINING PSEUDOBULK DATA\n")
cat("====================================================\n\n")

# ------------------------------------------------------------
# CHECK THAT GENE SETS MATCH
# ------------------------------------------------------------

gene_sets <- lapply(
  all_counts,
  rownames
)

if (!all(
  vapply(
    gene_sets,
    identical,
    logical(1),
    gene_sets[[1]]
  )
)) {

  stop(
    "Gene sets differ between RDS files."
  )
}

# ------------------------------------------------------------
# COMBINE COUNT MATRICES
# ------------------------------------------------------------

combined_counts <- do.call(
  cbind,
  all_counts
)

combined_metadata <- bind_rows(
  all_metadata
)

# ------------------------------------------------------------
# CHECK COLUMN / METADATA MATCH
# ------------------------------------------------------------

if (!identical(
  colnames(combined_counts),
  combined_metadata$pseudobulk_id
)) {

  stop(
    "Count matrix columns do not match metadata."
  )
}

# ============================================================
# SAVE
# ============================================================

count_file <- file.path(
  output_dir,
  "GSE328363_pseudobulk_counts.rds"
)

metadata_file <- file.path(
  output_dir,
  "GSE328363_pseudobulk_metadata.tsv"
)

saveRDS(
  combined_counts,
  count_file
)

write.table(
  combined_metadata,
  metadata_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
  output_dir,
  "GSE328363_pseudobulk_summary.txt"
)

sink(summary_file)

cat("====================================================\n")
cat("GSE328363 PSEUDOBULK SUMMARY\n")
cat("====================================================\n\n")

cat(
  "Genes:",
  nrow(combined_counts),
  "\n"
)

cat(
  "Pseudobulk samples:",
  ncol(combined_counts),
  "\n"
)

cat(
  "Unique biological animals:",
  length(unique(combined_metadata$sample)),
  "\n"
)

cat(
  "Unique cell types:",
  length(unique(combined_metadata$cell_type)),
  "\n\n"
)

cat("Pseudobulk samples per cell type:\n")
print(
  table(combined_metadata$cell_type)
)

cat("\n\nBiological samples per genotype/timepoint/tissue:\n")

sample_summary <- combined_metadata %>%
  distinct(
    sample,
    genotype,
    sex,
    tissue,
    timepoint
  ) %>%
  group_by(
    timepoint,
    tissue,
    genotype
  ) %>%
  summarise(
    n_biological_samples = n(),
    .groups = "drop"
  )

print(sample_summary)

cat("\n\nPseudobulk metadata preview:\n")
print(
  head(combined_metadata, 20),
  row.names = FALSE
)

cat("\n====================================================\n")
cat("PSEUDOBULK CREATION FINISHED\n")
cat("====================================================\n")

sink()

# ============================================================
# FINAL MESSAGE
# ============================================================

cat("\n====================================================\n")
cat("FINISHED SUCCESSFULLY\n")
cat("====================================================\n\n")

cat("Count matrix:\n")
cat(count_file, "\n\n")

cat("Metadata:\n")
cat(metadata_file, "\n\n")

cat("Summary:\n")
cat(summary_file, "\n")
