#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(DESeq2)
    library(dplyr)
    library(readr)
})

# ============================================================
# GSE328363 - Pseudobulk DEG analysis
#
# Biological replicate = individual animal
#
# Comparison:
#   each genotype vs WT
#
# Separately for:
#   tissue x timepoint x cell_type
#
# Design:
#   ~ genotype
#
# Sex is NOT included because some biological contexts
# contain only one sex.
# ============================================================

project_dir <- "PATH_TO_PROJECT"

input_dir <- file.path(
  project_dir,
  "results",
  "pseudobulk"
)

counts_file <- file.path(
    input_dir,
    "GSE328363_pseudobulk_counts.rds"
)

metadata_file <- file.path(
    input_dir,
    "GSE328363_pseudobulk_metadata.tsv"
)

output_dir <- file.path(
    input_dir,
    "DEG"
)

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

cat("====================================================\n")
cat("GSE328363 PSEUDOBULK DEG ANALYSIS\n")
cat("====================================================\n\n")

# ------------------------------------------------------------
# Read data
# ------------------------------------------------------------

cat("Reading counts...\n")

counts <- readRDS(counts_file)

cat("Reading metadata...\n")

metadata <- read_tsv(
    metadata_file,
    show_col_types = FALSE
)

# ------------------------------------------------------------
# Basic information
# ------------------------------------------------------------

cat("\nCounts dimensions:\n")
print(dim(counts))

cat("\nMetadata dimensions:\n")
print(dim(metadata))

if (is.null(colnames(counts))) {
    stop("ERROR: count matrix has no column names.")
}

if (!"pseudobulk_id" %in% colnames(metadata)) {
    stop("ERROR: metadata has no pseudobulk_id column.")
}

# ------------------------------------------------------------
# Match counts and metadata
# ------------------------------------------------------------

common_ids <- intersect(
    colnames(counts),
    metadata$pseudobulk_id
)

cat("\nMatching pseudobulk samples:", length(common_ids), "\n")

if (length(common_ids) == 0) {
    stop("ERROR: no matching pseudobulk IDs.")
}

counts <- counts[, common_ids, drop = FALSE]

metadata <- metadata[
    match(common_ids, metadata$pseudobulk_id),
]

rownames(metadata) <- metadata$pseudobulk_id

if (!identical(
    colnames(counts),
    rownames(metadata)
)) {
    stop("ERROR: counts and metadata are not aligned.")
}

cat("Counts and metadata successfully aligned.\n")

# ------------------------------------------------------------
# Convert counts
# ------------------------------------------------------------

counts <- as.matrix(counts)

storage.mode(counts) <- "integer"

# ------------------------------------------------------------
# Global summary
# ------------------------------------------------------------

cat("\nGenes:", nrow(counts), "\n")
cat("Pseudobulk samples:", ncol(counts), "\n")
cat(
    "Biological animals:",
    length(unique(metadata$sample)),
    "\n"
)

cat(
    "Cell types:",
    length(unique(metadata$cell_type)),
    "\n"
)

cat(
    "Timepoints:",
    paste(unique(metadata$timepoint), collapse = ", "),
    "\n"
)

cat(
    "Tissues:",
    paste(unique(metadata$tissue), collapse = ", "),
    "\n"
)

# ------------------------------------------------------------
# Define biological contexts
# ------------------------------------------------------------

contexts <- metadata %>%
    distinct(
        tissue,
        timepoint,
        cell_type
    )

cat(
    "\nNumber of biological contexts:",
    nrow(contexts),
    "\n"
)

# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------

all_results <- list()

comparison_summary <- list()

analysis_counter <- 0

# ============================================================
# Main analysis
# ============================================================

for (i in seq_len(nrow(contexts))) {

    tissue_i <- contexts$tissue[i]
    timepoint_i <- contexts$timepoint[i]
    celltype_i <- contexts$cell_type[i]

    cat("\n====================================================\n")
    cat(
        "CONTEXT:",
        tissue_i,
        "|",
        timepoint_i,
        "|",
        celltype_i,
        "\n"
    )
    cat("====================================================\n")

    # --------------------------------------------------------
    # Select biological context
    # --------------------------------------------------------

    keep <- metadata %>%
        filter(
            tissue == tissue_i,
            timepoint == timepoint_i,
            cell_type == celltype_i
        )

    genotype_table <- table(keep$genotype)

    cat("\nGenotypes:\n")
    print(genotype_table)

    if (!"WT" %in% names(genotype_table)) {
        cat("No WT samples. Skipping.\n")
        next
    }

    mutant_genotypes <- setdiff(
        names(genotype_table),
        "WT"
    )

    if (length(mutant_genotypes) == 0) {
        cat("No mutant genotype. Skipping.\n")
        next
    }

    # --------------------------------------------------------
    # Each genotype vs WT
    # --------------------------------------------------------

    for (geno in mutant_genotypes) {

        cat("\n--------------------------------------------\n")
        cat("COMPARISON:", geno, "vs WT\n")
        cat("--------------------------------------------\n")

        comparison <- keep %>%
            filter(
                genotype %in% c("WT", geno)
            )

        n_wt <- sum(
            comparison$genotype == "WT"
        )

        n_mut <- sum(
            comparison$genotype == geno
        )

        cat("WT biological samples:", n_wt, "\n")
        cat(
            geno,
            "biological samples:",
            n_mut,
            "\n"
        )

        # ----------------------------------------------------
        # Minimum replication
        # ----------------------------------------------------

        if (n_wt < 2 || n_mut < 2) {

            cat(
                "Insufficient biological replication. Skipping.\n"
            )

            next
        }

        # ----------------------------------------------------
        # Counts
        # ----------------------------------------------------

        sample_ids <- comparison$pseudobulk_id

        count_sub <- counts[
            ,
            sample_ids,
            drop = FALSE
        ]

        meta_sub <- comparison

        rownames(meta_sub) <- meta_sub$pseudobulk_id

        # Ensure correct order
        meta_sub <- meta_sub[
            colnames(count_sub),
            ,
            drop = FALSE
        ]

        meta_sub$genotype <- factor(
            meta_sub$genotype,
            levels = c("WT", geno)
        )

        # ----------------------------------------------------
        # Filter low-count genes
        # ----------------------------------------------------

        keep_genes <- rowSums(
            count_sub
        ) >= 10

        count_sub <- count_sub[
            keep_genes,
            ,
            drop = FALSE
        ]

        cat(
            "Genes after filtering:",
            nrow(count_sub),
            "\n"
        )

        if (nrow(count_sub) == 0) {
            cat("No genes remain after filtering. Skipping.\n")
            next
        }

        # ----------------------------------------------------
        # DESeq2 object
        # ----------------------------------------------------

        dds <- DESeqDataSetFromMatrix(
            countData = count_sub,
            colData = meta_sub,
            design = ~ genotype
        )

        # ----------------------------------------------------
        # Run DESeq2
        # ----------------------------------------------------

        dds <- DESeq(dds)

        # ----------------------------------------------------
        # Extract genotype effect
        # ----------------------------------------------------

        res <- results(
            dds,
            contrast = c(
                "genotype",
                geno,
                "WT"
            )
        )

        # ----------------------------------------------------
        # Convert to data frame
        # ----------------------------------------------------

        res_df <- as.data.frame(res)

        res_df$gene <- rownames(res_df)

        res_df <- res_df %>%
            select(
                gene,
                baseMean,
                log2FoldChange,
                lfcSE,
                stat,
                pvalue,
                padj
            )

        # ----------------------------------------------------
        # Add metadata
        # ----------------------------------------------------

        res_df$tissue <- tissue_i
        res_df$timepoint <- timepoint_i
        res_df$cell_type <- celltype_i
        res_df$genotype <- geno
        res_df$reference <- "WT"

        res_df <- res_df %>%
            arrange(padj)

        # ----------------------------------------------------
        # Safe filenames
        # ----------------------------------------------------

        safe_celltype <- gsub(
            "[^A-Za-z0-9]+",
            "_",
            celltype_i
        )

        safe_genotype <- gsub(
            "[^A-Za-z0-9]+",
            "_",
            geno
        )

        safe_tissue <- gsub(
            "[^A-Za-z0-9]+",
            "_",
            tissue_i
        )

        outfile <- file.path(
            output_dir,
            paste0(
                "DEG_",
                safe_tissue,
                "_",
                timepoint_i,
                "_",
                safe_celltype,
                "_",
                safe_genotype,
                "_vs_WT.tsv"
            )
        )

        write_tsv(
            res_df,
            outfile
        )

        # ----------------------------------------------------
        # Store
        # ----------------------------------------------------

        key <- paste(
            tissue_i,
            timepoint_i,
            celltype_i,
            geno,
            sep = "__"
        )

        all_results[[key]] <- res_df

        # ----------------------------------------------------
        # Statistics
        # ----------------------------------------------------

        n_sig <- sum(
            !is.na(res_df$padj) &
            res_df$padj < 0.05
        )

        n_up <- sum(
            !is.na(res_df$padj) &
            res_df$padj < 0.05 &
            res_df$log2FoldChange > 0
        )

        n_down <- sum(
            !is.na(res_df$padj) &
            res_df$padj < 0.05 &
            res_df$log2FoldChange < 0
        )

        comparison_summary[[length(comparison_summary) + 1]] <-
            data.frame(
                tissue = tissue_i,
                timepoint = timepoint_i,
                cell_type = celltype_i,
                genotype = geno,
                WT_n = n_wt,
                mutant_n = n_mut,
                n_genes = nrow(res_df),
                significant_FDR05 = n_sig,
                up_FDR05 = n_up,
                down_FDR05 = n_down
            )

        analysis_counter <- analysis_counter + 1

        cat(
            "Significant genes (FDR < 0.05):",
            n_sig,
            "\n"
        )

        cat(
            "Up:",
            n_up,
            "| Down:",
            n_down,
            "\n"
        )

        cat(
            "Written:",
            outfile,
            "\n"
        )
    }
}

# ============================================================
# Combined results
# ============================================================

cat("\n====================================================\n")
cat("COMBINING RESULTS\n")
cat("====================================================\n")

if (length(all_results) > 0) {

    combined <- bind_rows(all_results)

    combined_file <- file.path(
        output_dir,
        "GSE328363_all_DEG_results.tsv"
    )

    write_tsv(
        combined,
        combined_file
    )

    cat(
        "Combined DEG file:\n",
        combined_file,
        "\n"
    )

} else {

    cat("No DEG comparisons were completed.\n")
}

# ============================================================
# Comparison summary
# ============================================================

if (length(comparison_summary) > 0) {

    summary_df <- bind_rows(
        comparison_summary
    )

    summary_file <- file.path(
        output_dir,
        "GSE328363_DEG_comparison_summary.tsv"
    )

    write_tsv(
        summary_df,
        summary_file
    )

    cat(
        "Comparison summary:\n",
        summary_file,
        "\n"
    )
}

# ============================================================
# Text summary
# ============================================================

summary_txt <- file.path(
    output_dir,
    "GSE328363_DEG_summary.txt"
)

sink(summary_txt)

cat("====================================================\n")
cat("GSE328363 PSEUDOBULK DEG SUMMARY\n")
cat("====================================================\n\n")

cat(
    "DEG comparisons completed:",
    analysis_counter,
    "\n"
)

cat(
    "Genes in count matrix:",
    nrow(counts),
    "\n"
)

cat(
    "Pseudobulk samples:",
    ncol(counts),
    "\n"
)

cat(
    "Biological animals:",
    length(unique(metadata$sample)),
    "\n"
)

cat(
    "Cell types:",
    length(unique(metadata$cell_type)),
    "\n"
)

cat(
    "Timepoints:",
    paste(unique(metadata$timepoint), collapse = ", "),
    "\n"
)

cat(
    "Tissues:",
    paste(unique(metadata$tissue), collapse = ", "),
    "\n\n"
)

if (length(comparison_summary) > 0) {
    print(
        bind_rows(comparison_summary)
    )
}

sink()

cat("\n====================================================\n")
cat("DEG ANALYSIS FINISHED\n")
cat("====================================================\n")
