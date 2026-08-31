#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

project_dir <- "PATH_TO_PROJECT"

indir <- file.path(
  project_dir,
  "results",
  "pseudobulk",
  "DEG",
  "convergence",
  "SFARI"
)
outdir <- indir

true_file <- file.path(
  indir,
  "GSE328363_SFARI_Cat1_true_convergence_gene_stage.tsv"
)

context_file <- file.path(
  indir,
  "GSE328363_SFARI_Cat1_context_table.tsv"
)

message("============================================")
message("GSE328363 — P4 Cat1 biological landscape")
message("============================================")

# ------------------------------------------------------------
# 1. Read true P4 convergence
# ------------------------------------------------------------

true <- read_tsv(
  true_file,
  show_col_types = FALSE
)

p4_genes <- true %>%
  filter(timepoint == "P4") %>%
  distinct(human_gene)

message("P4 Cat1 genes: ", nrow(p4_genes))

# ------------------------------------------------------------
# 2. Read context table
# ------------------------------------------------------------

ctx <- read_tsv(
  context_file,
  show_col_types = FALSE
)

# ------------------------------------------------------------
# 3. Keep only P4 + the 48 convergent genes
# ------------------------------------------------------------

p4_ctx <- ctx %>%
  filter(
    timepoint == "P4",
    human_gene %in% p4_genes$human_gene
  )

message("P4 rows for Cat1 genes: ", nrow(p4_ctx))

# ------------------------------------------------------------
# 4. Identify TRUE convergent contexts
#
# A context is defined by:
# gene + tissue + timepoint + cell type
#
# Keep contexts that are represented in the convergence table
# and retain the observed model-level information.
# ------------------------------------------------------------

true_p4 <- true %>%
  filter(timepoint == "P4") %>%
  select(
    human_gene,
    n_convergent_contexts,
    max_n_models,
    mean_n_models,
    mean_log2FC,
    min_padj,
    n_up_contexts,
    n_down_contexts,
    gene_score
  )

# ------------------------------------------------------------
# 5. Save complete P4 Cat1 context table
# ------------------------------------------------------------

p4_ctx_out <- p4_ctx %>%
  left_join(true_p4, by = "human_gene") %>%
  arrange(human_gene, cell_type, genotype)

write_tsv(
  p4_ctx_out,
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_convergent_contexts.tsv"
  )
)

# ------------------------------------------------------------
# 6. Gene × model summary
# ------------------------------------------------------------

gene_model <- p4_ctx %>%
  group_by(human_gene, genotype) %>%
  summarise(
    n_celltypes = n_distinct(cell_type),
    n_contexts = n(),
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    n_up = sum(direction == "up", na.rm = TRUE),
    n_down = sum(direction == "down", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(human_gene, genotype)

write_tsv(
  gene_model,
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_gene_model.tsv"
  )
)

# ------------------------------------------------------------
# 7. Gene × cell type summary
# ------------------------------------------------------------

gene_celltype <- p4_ctx %>%
  group_by(human_gene, cell_type) %>%
  summarise(
    n_models = n_distinct(genotype),
    n_contexts = n(),
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    n_up = sum(direction == "up", na.rm = TRUE),
    n_down = sum(direction == "down", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(human_gene, desc(n_models), cell_type)

write_tsv(
  gene_celltype,
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_gene_celltype.tsv"
  )
)

# ------------------------------------------------------------
# 8. Cell type × direction summary
# ------------------------------------------------------------

celltype_direction <- p4_ctx %>%
  group_by(cell_type, direction) %>%
  summarise(
    n_genes = n_distinct(human_gene),
    n_models = n_distinct(genotype),
    n_contexts = n(),
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    median_log2FC = median(log2FoldChange, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(cell_type, direction)

write_tsv(
  celltype_direction,
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_celltype_direction.tsv"
  )
)

# ------------------------------------------------------------
# 9. Heatmap: gene × cell type
#
# Only cell types with >=2 genes are shown.
# Value = mean log2FC.
# ------------------------------------------------------------

heat <- gene_celltype %>%
  group_by(cell_type) %>%
  filter(n_distinct(human_gene) >= 2) %>%
  ungroup()

# Limit to the strongest cell-type signal per gene/cell type
# using mean log2FC.

p <- ggplot(
  heat,
  aes(
    x = cell_type,
    y = human_gene,
    fill = mean_log2FC
  )
) +
  geom_tile() +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      size = 7
    ),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank()
  ) +
  labs(
    title = "P4 Cat1 convergent genes: cellular landscape",
    x = "Cell type",
    y = "Human Cat1 gene",
    fill = "Mean log2FC"
  )

ggsave(
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_landscape_heatmap.png"
  ),
  p,
  width = 16,
  height = 12,
  dpi = 300
)

ggsave(
  file.path(
    outdir,
    "GSE328363_SFARI_Cat1_P4_landscape_heatmap.pdf"
  ),
  p,
  width = 16,
  height = 12
)

# ------------------------------------------------------------
# 10. Final summary
# ------------------------------------------------------------

message("")
message("P4 Cat1 genes: ", nrow(p4_genes))
message("P4 context rows: ", nrow(p4_ctx))
message("Models: ", n_distinct(p4_ctx$genotype))
message("Cell types: ", n_distinct(p4_ctx$cell_type))

message("")
message("Output files:")
message("  GSE328363_SFARI_Cat1_P4_convergent_contexts.tsv")
message("  GSE328363_SFARI_Cat1_P4_gene_model.tsv")
message("  GSE328363_SFARI_Cat1_P4_gene_celltype.tsv")
message("  GSE328363_SFARI_Cat1_P4_celltype_direction.tsv")
message("  GSE328363_SFARI_Cat1_P4_landscape_heatmap.png")
message("  GSE328363_SFARI_Cat1_P4_landscape_heatmap.pdf")

message("")
message("DONE.")
