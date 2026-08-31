#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)
library(dplyr)

input_dir <- file.path(project_dir, "data", "GSE328363_filtered")
output_dir <- file.path(project_dir, "results")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_file <- file.path(
  output_dir,
  "GSE328363_conflicting_samples_detail.tsv"
)

# ------------------------------------------------------------
# HEADER
# ------------------------------------------------------------

cat("====================================================\n")
cat("GSE328363 - CONFLICTING BIOLOGICAL SAMPLES CHECK\n")
cat("====================================================\n\n")

# ------------------------------------------------------------
# READ RDS FILES
# ------------------------------------------------------------

files <- list.files(
  input_dir,
  pattern = "\\.rds$",
  full.names = TRUE
)

cat("RDS files found:", length(files), "\n\n")

all_meta <- list()

for (f in files) {

  fname <- basename(f)

  cat("Reading:", fname, "\n")

  obj <- readRDS(f)

  meta <- obj[[]]

  meta$file <- fname

  all_meta[[fname]] <- meta
}

meta_combined <- bind_rows(all_meta)

cat("\nTotal cells:", nrow(meta_combined), "\n\n")

# ------------------------------------------------------------
# TARGET SAMPLES
# ------------------------------------------------------------

conflicting_samples <- c(
  "2-1",
  "2-2",
  "2-3",
  "2-4",
  "4-1",
  "4-2",
  "4-3",
  "4-4"
)

conflict_meta <- meta_combined %>%
  filter(
    InternalSample_name %in% conflicting_samples
  ) %>%
  select(
    file,
    sample,
    sample_name,
    multiplex_id,
    hto_hash,
    sample_id,
    genotype,
    sex,
    tissue,
    timepoint,
    InternalSample_name,
    InternalMultiplex_Group,
    Used_Hash,
    mixed_mp
  ) %>%
  arrange(
    InternalSample_name,
    file,
    genotype,
    sex
  )

# ------------------------------------------------------------
# WRITE CELL-LEVEL DETAILS
# ------------------------------------------------------------

write.table(
  conflict_meta,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------
# SUMMARY
# ------------------------------------------------------------

summary_file <- file.path(
  output_dir,
  "GSE328363_conflicting_samples_summary.txt"
)

sink(summary_file)

cat("====================================================\n")
cat("GSE328363 - CONFLICTING SAMPLES SUMMARY\n")
cat("====================================================\n\n")

cat("Samples examined:\n")
cat(paste(conflicting_samples, collapse = ", "))
cat("\n\n")

for (s in conflicting_samples) {

  cat("----------------------------------------------------\n")
  cat("BIOLOGICAL SAMPLE:", s, "\n")
  cat("----------------------------------------------------\n\n")

  x <- conflict_meta %>%
    filter(InternalSample_name == s)

  cat("Number of cells:", nrow(x), "\n\n")

  cat("Genotype:\n")
  print(table(x$genotype, useNA = "ifany"))

  cat("\nSex:\n")
  print(table(x$sex, useNA = "ifany"))

  cat("\nTissue:\n")
  print(table(x$tissue, useNA = "ifany"))

  cat("\nTimepoint:\n")
  print(table(x$timepoint, useNA = "ifany"))

  cat("\nInternalMultiplex_Group:\n")
  print(table(x$InternalMultiplex_Group, useNA = "ifany"))

  cat("\nUsed_Hash:\n")
  print(table(x$Used_Hash, useNA = "ifany"))

  cat("\nFile:\n")
  print(table(x$file, useNA = "ifany"))

  cat("\n")
}

# ------------------------------------------------------------
# UNIQUE METADATA COMBINATIONS
# ------------------------------------------------------------

cat("====================================================\n")
cat("UNIQUE METADATA COMBINATIONS\n")
cat("====================================================\n\n")

unique_combinations <- conflict_meta %>%
  distinct(
    InternalSample_name,
    genotype,
    sex,
    tissue,
    timepoint,
    InternalMultiplex_Group,
    Used_Hash,
    file
  ) %>%
  arrange(
    InternalSample_name,
    genotype,
    sex
  )

print(
  unique_combinations,
  row.names = FALSE
)

sink()

# ------------------------------------------------------------
# FINISHED
# ------------------------------------------------------------

cat("\n====================================================\n")
cat("FINISHED SUCCESSFULLY\n")
cat("====================================================\n\n")

cat("Detailed output:\n")
cat(output_file, "\n\n")

cat("Summary:\n")
cat(summary_file, "\n")
