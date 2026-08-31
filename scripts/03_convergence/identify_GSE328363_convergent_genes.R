project_dir <- "PATH_TO_PROJECT"

#!/usr/bin/env Rscript

# ============================================================
# GSE328363 - Directional convergence analysis
# Input:  DESeq2 all DEG results
# Output: convergent genes by tissue/timepoint/cell type
# ============================================================

library(dplyr)
library(readr)

# ------------------------------------------------------------
# 1. Input / output
# ------------------------------------------------------------

input_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "GSE328363_all_DEG_results.tsv")

output_dir <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Read DEG results
# ------------------------------------------------------------

deg <- read_tsv(input_file, show_col_types = FALSE)

cat("Number of rows:", nrow(deg), "\n")
cat("Number of genes:", length(unique(deg$gene)), "\n")

# ------------------------------------------------------------
# 3. Keep significant DEGs
# ------------------------------------------------------------

sig <- deg %>%
  filter(!is.na(padj),
         padj < 0.05)

cat("Significant DEG rows:", nrow(sig), "\n")

# ------------------------------------------------------------
# 4. Define direction
# ------------------------------------------------------------

sig <- sig %>%
  mutate(
    direction = case_when(
      log2FoldChange > 0 ~ "up",
      log2FoldChange < 0 ~ "down",
      TRUE ~ "none"
    )
  ) %>%
  filter(direction != "none")

# ------------------------------------------------------------
# 5. Count models supporting each direction
# ------------------------------------------------------------

convergence <- sig %>%
  group_by(tissue, timepoint, cell_type, gene, direction) %>%
  summarise(
    n_models = n_distinct(genotype),
    models = paste(sort(unique(genotype)), collapse = ","),
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(
    tissue,
    timepoint,
    cell_type,
    direction,
    desc(n_models)
  )

# ------------------------------------------------------------
# 6. Save all directional convergence results
# ------------------------------------------------------------

write_tsv(
  convergence,
  file.path(output_dir, "GSE328363_directional_convergence.tsv")
)

# ------------------------------------------------------------
# 7. Keep genes supported by >= 2 ASD models
# ------------------------------------------------------------

convergent_2plus <- convergence %>%
  filter(n_models >= 2)

write_tsv(
  convergent_2plus,
  file.path(output_dir, "GSE328363_convergent_2plus_models.tsv")
)

# ------------------------------------------------------------
# 8. Separate UP and DOWN convergence
# ------------------------------------------------------------

convergent_up <- convergent_2plus %>%
  filter(direction == "up")

convergent_down <- convergent_2plus %>%
  filter(direction == "down")

write_tsv(
  convergent_up,
  file.path(output_dir, "convergent_up_genes.tsv")
)

write_tsv(
  convergent_down,
  file.path(output_dir, "convergent_down_genes.tsv")
)

# ------------------------------------------------------------
# 9. Summary by biological context
# ------------------------------------------------------------

summary <- convergent_2plus %>%
  group_by(tissue, timepoint, cell_type, direction) %>%
  summarise(
    n_convergent_genes = n(),
    .groups = "drop"
  ) %>%
  arrange(tissue, timepoint, cell_type, direction)

write_tsv(
  summary,
  file.path(output_dir, "GSE328363_convergence_summary.tsv")
)

# ------------------------------------------------------------
# 10. Print summary
# ------------------------------------------------------------

cat("\n============================================\n")
cat("CONVERGENCE ANALYSIS COMPLETE\n")
cat("============================================\n\n")

cat("Directional convergence results:\n")
cat(nrow(convergence), "\n\n")

cat("Genes supported by >=2 ASD models:\n")
cat(nrow(convergent_2plus), "\n\n")

cat("Convergent UP:\n")
cat(nrow(convergent_up), "\n\n")

cat("Convergent DOWN:\n")
cat(nrow(convergent_down), "\n\n")

cat("Output directory:\n")
cat(output_dir, "\n")
