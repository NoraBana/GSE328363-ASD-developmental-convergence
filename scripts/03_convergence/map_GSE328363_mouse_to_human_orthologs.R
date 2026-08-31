project_dir <- "PATH_TO_PROJECT"

#!/usr/bin/env Rscript

library(dplyr)
library(readr)

# =========================================================
# GSE328363
# Mouse → Human ortholog mapping
# =========================================================

# ---------------------------------------------------------
# Input files
# ---------------------------------------------------------

conv_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_directional_gene_convergence.tsv")

mgi_file <- file.path(project_dir, "data", "orthology", "HOM_MouseHumanSequence.rpt.txt")

# ---------------------------------------------------------
# Output
# ---------------------------------------------------------

output_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_directional_gene_convergence_human_orthologs.tsv")

# ---------------------------------------------------------
# 1. Read convergence results
# ---------------------------------------------------------

conv <- read_tsv(
  conv_file,
  show_col_types = FALSE
)

cat("============================================\n")
cat("GSE328363 MOUSE → HUMAN ORTHOLOG MAPPING\n")
cat("============================================\n\n")

cat("Input convergence rows:", nrow(conv), "\n")
cat("Input unique mouse genes:", n_distinct(conv$gene), "\n\n")


# ---------------------------------------------------------
# 2. Read MGI homology file
# ---------------------------------------------------------

mgi <- read_tsv(
  mgi_file,
  show_col_types = FALSE,
  quote = "",
  name_repair = "unique"
)

cat("MGI rows:", nrow(mgi), "\n")


# ---------------------------------------------------------
# 3. Extract mouse records
# ---------------------------------------------------------

mouse <- mgi %>%
  filter(`NCBI Taxon ID` == 10090) %>%
  select(
    db_class_key = `DB Class Key`,
    mouse_gene = Symbol
  ) %>%
  filter(
    !is.na(mouse_gene),
    mouse_gene != ""
  )


# ---------------------------------------------------------
# 4. Extract human records
# ---------------------------------------------------------

human <- mgi %>%
  filter(`NCBI Taxon ID` == 9606) %>%
  select(
    db_class_key = `DB Class Key`,
    human_gene = Symbol,
    hgnc_id = `HGNC ID`
  ) %>%
  filter(
    !is.na(human_gene),
    human_gene != ""
  )


# ---------------------------------------------------------
# 5. Build mouse → human ortholog table
# ---------------------------------------------------------

orthologs <- mouse %>%
  inner_join(
    human,
    by = "db_class_key"
  ) %>%
  filter(
    mouse_gene %in% conv$gene
  ) %>%
  select(
    mouse_gene,
    human_gene,
    hgnc_id
  ) %>%
  distinct()


# ---------------------------------------------------------
# 6. Check for multiple human matches
# ---------------------------------------------------------

multi_mapping <- orthologs %>%
  count(mouse_gene, name = "n_human_genes") %>%
  filter(n_human_genes > 1)

cat("Mouse genes with >1 human mapping:",
    nrow(multi_mapping), "\n")


# ---------------------------------------------------------
# 7. Add human ortholog information
# ---------------------------------------------------------

result <- conv %>%
  left_join(
    orthologs,
    by = c("gene" = "mouse_gene")
  )


# ---------------------------------------------------------
# 8. Mapping statistics
# ---------------------------------------------------------

mapped_genes <- result %>%
  filter(!is.na(human_gene)) %>%
  distinct(gene)

all_mouse_genes <- unique(conv$gene)

unmapped_genes <- setdiff(
  all_mouse_genes,
  mapped_genes$gene
)

cat("\n============================================\n")
cat("MAPPING RESULTS\n")
cat("============================================\n")

cat("Unique mouse genes:", length(all_mouse_genes), "\n")
cat("Mapped mouse genes:", length(mapped_genes$gene), "\n")
cat("Unmapped mouse genes:", length(unmapped_genes), "\n")

cat(
  "Mapping rate:",
  round(
    100 * length(mapped_genes$gene) / length(all_mouse_genes),
    2
  ),
  "%\n"
)


# ---------------------------------------------------------
# 9. Save main mapping result
# ---------------------------------------------------------

write_tsv(
  result,
  output_file
)

cat("\nOutput:\n")
cat(output_file, "\n")


# ---------------------------------------------------------
# 10. Save unmapped genes for inspection
# ---------------------------------------------------------

unmapped_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_unmapped_mouse_genes.tsv")

write_tsv(
  tibble(mouse_gene = unmapped_genes),
  unmapped_file
)

cat("\nUnmapped genes:\n")
cat(unmapped_file, "\n")


# ---------------------------------------------------------
# 11. Save multiple-mapping cases
# ---------------------------------------------------------

multi_mapping_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_multiple_human_ortholog_mappings.tsv")

write_tsv(
  multi_mapping,
  multi_mapping_file
)

cat("\nMultiple-mapping report:\n")
cat(multi_mapping_file, "\n")


# ---------------------------------------------------------
# 12. Final message
# ---------------------------------------------------------

cat("\n============================================\n")
cat("MOUSE → HUMAN ORTHOLOG MAPPING COMPLETE\n")
cat("============================================\n")
