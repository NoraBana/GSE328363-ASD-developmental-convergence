#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
})

cat("\n============================================\n")
cat("GSE328363 — SFARI ENRICHMENT ANALYSIS\n")
cat("============================================\n\n")

# ---------------------------------------------------------
# INPUT FILES
# ---------------------------------------------------------
project_dir <- "PATH_TO_PROJECT"

sfari_file <- file.path(
    project_dir,
    "data",
    "SFARI",
    "SFARI_Human_Gene.csv"
)

convergence_file <- file.path(
    project_dir,
    "results",
    "pseudobulk",
    "DEG",
    "convergence",
    "GSE328363_directional_gene_convergence_human_orthologs.tsv"
)

output_dir <- file.path(
    project_dir,
    "results",
    "pseudobulk",
    "DEG",
    "convergence"
)

# ---------------------------------------------------------
# READ INPUT
# ---------------------------------------------------------

conv <- read_tsv(
    convergence_file,
    show_col_types = FALSE
)

sfari <- read_csv(
    sfari_file,
    show_col_types = FALSE
)

cat("Input orthology rows:", nrow(conv), "\n\n")
cat("Orthology columns:\n")
print(names(conv))
cat("\n")

# ---------------------------------------------------------
# CHECK REQUIRED COLUMNS
# ---------------------------------------------------------

required_conv <- c(
    "gene",
    "direction",
    "max_n_models",
    "models",
    "n_contexts",
    "contexts",
    "mean_log2FC",
    "min_padj",
    "human_gene"
)

missing_conv <- setdiff(required_conv, names(conv))

if (length(missing_conv) > 0) {
    stop(
        "Missing convergence columns: ",
        paste(missing_conv, collapse = ", ")
    )
}

required_sfari <- c(
    "gene-symbol",
    "gene-score",
    "syndromic",
    "genetic-category"
)

missing_sfari <- setdiff(required_sfari, names(sfari))

if (length(missing_sfari) > 0) {
    stop(
        "Missing SFARI columns: ",
        paste(missing_sfari, collapse = ", ")
    )
}

# ---------------------------------------------------------
# CLEAN SFARI DATA
# ---------------------------------------------------------

sfari_clean <- sfari %>%
    transmute(
        human_gene = toupper(trimws(`gene-symbol`)),
        gene_score = suppressWarnings(
            as.numeric(`gene-score`)
        ),
        syndromic = syndromic,
        genetic_category = `genetic-category`
    ) %>%
    filter(
        !is.na(human_gene),
        human_gene != "",
        !is.na(gene_score)
    ) %>%
    distinct(human_gene, .keep_all = TRUE)

cat(
    "SFARI genes with valid scores:",
    nrow(sfari_clean),
    "\n\n"
)

# ---------------------------------------------------------
# CLEAN CONVERGENCE DATA
# ---------------------------------------------------------

conv_clean <- conv %>%
    mutate(
        human_gene = toupper(trimws(human_gene))
    ) %>%
    filter(
        !is.na(human_gene),
        human_gene != ""
    )

unique_convergence_genes <- unique(conv_clean$human_gene)

cat(
    "Unique human genes in convergence set:",
    length(unique_convergence_genes),
    "\n"
)

# ---------------------------------------------------------
# DEFINE SFARI CATEGORIES
# ---------------------------------------------------------

sfari_clean <- sfari_clean %>%
    mutate(
        cat1 = gene_score == 1,
        cat1_2 = gene_score %in% c(1, 2),
        cat1_3 = gene_score %in% c(1, 2, 3)
    )

cat(
    "SFARI category sizes:\n",
    "Category 1:",
    sum(sfari_clean$cat1),
    "\n",
    "Category 1–2:",
    sum(sfari_clean$cat1_2),
    "\n",
    "Category 1–3:",
    sum(sfari_clean$cat1_3),
    "\n\n"
)

# ---------------------------------------------------------
# BACKGROUND
#
# IMPORTANT:
# Background = all genes that could have appeared in the
# convergence analysis, i.e. genes present in the orthology
# mapping, NOT the convergence genes themselves.
# ---------------------------------------------------------

background_genes <- unique(
    toupper(trimws(conv$human_gene))
)

background_genes <- background_genes[
    !is.na(background_genes) &
    background_genes != ""
]

cat(
    "Background human genes:",
    length(background_genes),
    "\n\n"
)

# Restrict SFARI to background universe
sfari_background <- sfari_clean %>%
    filter(human_gene %in% background_genes)

# ---------------------------------------------------------
# ENRICHMENT FUNCTION
# ---------------------------------------------------------

run_enrichment <- function(category_name, sfari_flag) {

    sfari_genes <- sfari_background %>%
        filter({{ sfari_flag }}) %>%
        pull(human_gene) %>%
        unique()

    convergence <- unique_convergence_genes

    convergence_in_background <- intersect(
        convergence,
        background_genes
    )

    a <- sum(
        convergence_in_background %in% sfari_genes
    )

    b <- length(convergence_in_background) - a

    c <- sum(
        setdiff(background_genes, convergence_in_background)
        %in% sfari_genes
    )

    d <- length(background_genes) -
        length(convergence_in_background) -
        c

    contingency <- matrix(
        c(a, b, c, d),
        nrow = 2,
        byrow = TRUE
    )

    fisher <- fisher.test(contingency)

    tibble(
        category = category_name,
        convergence_genes = length(convergence_in_background),
        background_genes = length(background_genes),
        sfari_genes_in_background = a + c,
        sfari_genes_in_convergence = a,
        non_sfari_convergence_genes = b,
        odds_ratio = unname(fisher$estimate),
        pvalue = fisher$p.value
    )
}

# ---------------------------------------------------------
# RUN THREE SFARI TESTS
# ---------------------------------------------------------

results <- bind_rows(

    run_enrichment(
        "SFARI_Cat1",
        sfari_clean$cat1
    ),

    run_enrichment(
        "SFARI_Cat1_2",
        sfari_clean$cat1_2
    ),

    run_enrichment(
        "SFARI_Cat1_3",
        sfari_clean$cat1_3
    )

) %>%
    mutate(
        padj = p.adjust(pvalue, method = "BH")
    )

cat("============================================\n")
cat("SFARI ENRICHMENT RESULTS\n")
cat("============================================\n\n")

print(results)

# ---------------------------------------------------------
# SAVE ENRICHMENT RESULTS
# ---------------------------------------------------------

write_tsv(
    results,
    file.path(
        output_dir,
        "GSE328363_SFARI_enrichment.tsv"
    )
)

# ---------------------------------------------------------
# IDENTIFY SFARI GENES IN CONVERGENCE SET
# ---------------------------------------------------------

sfari_hits <- conv_clean %>%
    filter(human_gene %in% sfari_background$human_gene) %>%
    distinct(
        human_gene,
        direction,
        max_n_models,
        models,
        n_contexts,
        contexts,
        mean_log2FC,
        min_padj
    ) %>%
    left_join(
        sfari_clean %>%
            select(
                human_gene,
                gene_score,
                syndromic,
                genetic_category
            ),
        by = "human_gene"
    ) %>%
    arrange(
        gene_score,
        desc(max_n_models),
        human_gene
    )

# ---------------------------------------------------------
# SAVE SFARI CONVERGENCE GENES
# ---------------------------------------------------------

sfari_hits_file <- file.path(
    output_dir,
    "GSE328363_convergent_SFARI_genes.tsv"
)

write_tsv(
    sfari_hits,
    sfari_hits_file
)

# ---------------------------------------------------------
# SUMMARY
# ---------------------------------------------------------

cat("\n============================================\n")
cat("SFARI CONVERGENCE GENES\n")
cat("============================================\n\n")

cat(
    "Unique SFARI genes in convergence set:",
    n_distinct(sfari_hits$human_gene),
    "\n"
)

cat(
    "Output:\n",
    sfari_hits_file,
    "\n"
)

cat(
    "\nEnrichment results:\n",
    file.path(
        output_dir,
        "GSE328363_SFARI_enrichment.tsv"
    ),
    "\n"
)

cat("\n============================================\n")
cat("SFARI ANALYSIS COMPLETE\n")
cat("============================================\n")
