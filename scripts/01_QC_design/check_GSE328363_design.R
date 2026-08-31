#!/usr/bin/env Rscript

project_dir <- "PATH_TO_PROJECT"

library(Seurat)
library(dplyr)
library(readr)

# ============================================================
# GSE328363 - EXPERIMENTAL DESIGN CHECK
# ============================================================

input_dir <- file.path(project_dir, "data", "GSE328363_filtered")
output_dir <- file.path(project_dir, "results")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("====================================================\n")
cat("GSE328363 - EXPERIMENTAL DESIGN CHECK\n")
cat("====================================================\n\n")

cat("Input directory:\n", input_dir, "\n\n")

# ------------------------------------------------------------
# FIND RDS FILES
# ------------------------------------------------------------

rds_files <- list.files(
    input_dir,
    pattern = "\\.rds$",
    full.names = TRUE
)

cat("RDS files found:", length(rds_files), "\n\n")

if (length(rds_files) == 0) {
    stop("No RDS files found.")
}

# ------------------------------------------------------------
# READ METADATA
# ------------------------------------------------------------

meta_list <- list()

for (f in rds_files) {

    fname <- basename(f)

    cat("Reading:", fname, "\n")

    obj <- readRDS(f)

    meta <- obj[[]]

    meta$file <- fname

    meta_list[[fname]] <- meta
}

meta_combined <- bind_rows(meta_list)

cat("\nTotal cells:", nrow(meta_combined), "\n\n")

# ------------------------------------------------------------
# SHOW AVAILABLE METADATA
# ------------------------------------------------------------

cat("Available metadata columns:\n")
print(colnames(meta_combined))

cat("\n")

# ------------------------------------------------------------
# REQUIRED BIOLOGICAL DESIGN VARIABLES
# ------------------------------------------------------------

required <- c(
    "sample",
    "genotype",
    "sex",
    "tissue",
    "timepoint"
)

missing <- required[
    !required %in% colnames(meta_combined)
]

if (length(missing) > 0) {

    cat("ERROR: Required metadata missing:\n")
    cat(paste(missing, collapse = ", "), "\n\n")

    stop("Cannot construct experimental design.")
}

# ------------------------------------------------------------
# OPTIONAL MULTIPLEX / BARCODE INFORMATION
# ------------------------------------------------------------

optional_columns <- c(
    "InternalSample_name",
    "InternalMultiplex_Group",
    "HTO",
    "hto",
    "barcode",
    "Barcode"
)

available_optional <- optional_columns[
    optional_columns %in% colnames(meta_combined)
]

cat("Optional multiplex/sample identifiers available:\n")

if (length(available_optional) > 0) {
    print(available_optional)
} else {
    cat("None\n")
}

cat("\n")

# ------------------------------------------------------------
# DEFINE BIOLOGICAL SAMPLE ID
# ------------------------------------------------------------
#
# IMPORTANT:
#
# We use InternalSample_name if it exists.
# Otherwise we use the existing 'sample' field.
#
# InternalMultiplex_Group / HTO are NOT used as biological
# replicate identifiers.
# ------------------------------------------------------------

if ("InternalSample_name" %in% colnames(meta_combined)) {

    meta_combined$biological_sample <-
        meta_combined$InternalSample_name

    biological_id_source <- "InternalSample_name"

} else {

    meta_combined$biological_sample <-
        meta_combined$sample

    biological_id_source <- "sample"
}

cat("Biological replicate identifier:\n")
cat(biological_id_source, "\n\n")

# ------------------------------------------------------------
# CHECK CONSISTENCY OF BIOLOGICAL SAMPLE ANNOTATION
# ------------------------------------------------------------

cat("Checking whether each biological sample has consistent metadata...\n\n")

consistency_check <- meta_combined %>%
    group_by(biological_sample) %>%
    summarise(
        n_genotype = n_distinct(genotype),
        n_sex = n_distinct(sex),
        n_tissue = n_distinct(tissue),
        n_timepoint = n_distinct(timepoint),
        .groups = "drop"
    )

write_tsv(
    consistency_check,
    file.path(
        output_dir,
        "GSE328363_design_sample_consistency.tsv"
    )
)

problem_samples <- consistency_check %>%
    filter(
        n_genotype > 1 |
        n_sex > 1 |
        n_tissue > 1 |
        n_timepoint > 1
    )

cat(
    "Biological samples with inconsistent annotations:",
    nrow(problem_samples),
    "\n\n"
)

if (nrow(problem_samples) > 0) {

    cat("WARNING: These samples have conflicting metadata:\n\n")

    print(problem_samples)

    write_tsv(
        problem_samples,
        file.path(
            output_dir,
            "GSE328363_design_problem_samples.tsv"
        )
    )
}

# ------------------------------------------------------------
# BIOLOGICAL SAMPLE DESIGN TABLE
# ------------------------------------------------------------

design_samples <- meta_combined %>%
    distinct(
        biological_sample,
        genotype,
        sex,
        tissue,
        timepoint
    ) %>%
    arrange(
        timepoint,
        tissue,
        genotype,
        biological_sample
    )

write_tsv(
    design_samples,
    file.path(
        output_dir,
        "GSE328363_design_samples.tsv"
    )
)

# ------------------------------------------------------------
# REPLICATE COUNTS
# ------------------------------------------------------------

design_counts <- design_samples %>%
    group_by(
        timepoint,
        tissue,
        genotype
    ) %>%
    summarise(
        n_biological_replicates =
            n_distinct(biological_sample),
        n_males =
            sum(sex == "M", na.rm = TRUE),
        n_females =
            sum(sex == "F", na.rm = TRUE),
        .groups = "drop"
    ) %>%
    arrange(
        timepoint,
        tissue,
        genotype
    )

write_tsv(
    design_counts,
    file.path(
        output_dir,
        "GSE328363_design_counts.tsv"
    )
)

# ------------------------------------------------------------
# N < 3 FLAG
# ------------------------------------------------------------

design_counts <- design_counts %>%
    mutate(
        replicate_status = ifelse(
            n_biological_replicates >= 3,
            "OK",
            "LOW_N"
        )
    )

write_tsv(
    design_counts,
    file.path(
        output_dir,
        "GSE328363_design_counts.tsv"
    )
)

# ------------------------------------------------------------
# SEX BALANCE
# ------------------------------------------------------------

sex_balance <- design_samples %>%
    count(
        timepoint,
        tissue,
        genotype,
        sex,
        name = "n_biological_replicates"
    ) %>%
    arrange(
        timepoint,
        tissue,
        genotype,
        sex
    )

write_tsv(
    sex_balance,
    file.path(
        output_dir,
        "GSE328363_design_sex_balance.tsv"
    )
)

# ------------------------------------------------------------
# MULTIPLEX STRUCTURE
# ------------------------------------------------------------

if ("InternalMultiplex_Group" %in% colnames(meta_combined)) {

    multiplex_structure <- meta_combined %>%
        distinct(
            biological_sample,
            InternalMultiplex_Group
        ) %>%
        arrange(
            InternalMultiplex_Group,
            biological_sample
        )

    write_tsv(
        multiplex_structure,
        file.path(
            output_dir,
            "GSE328363_multiplex_structure.tsv"
        )
    )
}

# ------------------------------------------------------------
# REPORT
# ------------------------------------------------------------

report_file <- file.path(
    output_dir,
    "GSE328363_design_report.txt"
)

sink(report_file)

cat("====================================================\n")
cat("GSE328363 - EXPERIMENTAL DESIGN REPORT\n")
cat("====================================================\n\n")

cat(
    "Total cells:",
    nrow(meta_combined),
    "\n"
)

cat(
    "Total biological samples:",
    nrow(design_samples),
    "\n"
)

cat(
    "Biological sample identifier:",
    biological_id_source,
    "\n\n"
)

cat("----------------------------------------------------\n")
cat("REPLICATE COUNTS\n")
cat("----------------------------------------------------\n\n")

print(
    design_counts,
    row.names = FALSE
)

cat("\n\n")

cat("----------------------------------------------------\n")
cat("GROUPS WITH N < 3\n")
cat("----------------------------------------------------\n\n")

low_n <- design_counts %>%
    filter(n_biological_replicates < 3)

if (nrow(low_n) == 0) {
    cat("NONE\n")
} else {
    print(
        low_n,
        row.names = FALSE
    )
}

cat("\n\n")

cat("----------------------------------------------------\n")
cat("SEX BALANCE\n")
cat("----------------------------------------------------\n\n")

print(
    sex_balance,
    row.names = FALSE
)

cat("\n\n")

cat("----------------------------------------------------\n")
cat("METADATA CONSISTENCY PROBLEMS\n")
cat("----------------------------------------------------\n\n")

if (nrow(problem_samples) == 0) {
    cat("NONE\n")
} else {
    print(
        problem_samples,
        row.names = FALSE
    )
}

cat("\n\n")

cat("====================================================\n")
cat("DESIGN CHECK FINISHED\n")
cat("====================================================\n")

sink()

# ------------------------------------------------------------
# CONSOLE SUMMARY
# ------------------------------------------------------------

cat("\n====================================================\n")
cat("FINISHED SUCCESSFULLY\n")
cat("====================================================\n\n")

cat("Biological sample ID:", biological_id_source, "\n")
cat("Unique biological samples:", nrow(design_samples), "\n\n")

cat("Replicate counts:\n")
print(design_counts, row.names = FALSE)

cat("\nOutput files:\n")
cat(
    file.path(output_dir, "GSE328363_design_samples.tsv"),
    "\n"
)
cat(
    file.path(output_dir, "GSE328363_design_counts.tsv"),
    "\n"
)
cat(
    file.path(output_dir, "GSE328363_design_sex_balance.tsv"),
    "\n"
)
cat(
    file.path(output_dir, "GSE328363_design_report.txt"),
    "\n"
)
