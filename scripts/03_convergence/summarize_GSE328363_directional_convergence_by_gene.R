project_dir <- "PATH_TO_PROJECT"

library(dplyr)
library(readr)

input_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_convergent_2plus_models.tsv")

output_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_directional_gene_convergence.tsv")

df <- read_tsv(input_file, show_col_types = FALSE)

cat("Input rows:", nrow(df), "\n")
cat("Unique genes:", n_distinct(df$gene), "\n\n")

# Egy gén + irány kombinációhoz összegyűjtjük
# az érintett modelleket és a kontextusokat.
result <- df %>%
  group_by(gene, direction) %>%
  summarise(
    max_n_models = max(n_models),

    models = paste(
      sort(unique(unlist(strsplit(models, ",")))),
      collapse = ","
    ),

    n_contexts = n(),

    contexts = paste(
      unique(
        paste(
          tissue,
          timepoint,
          cell_type,
          sep = " | "
        )
      ),
      collapse = " ; "
    ),

    mean_log2FC = mean(mean_log2FC),

    min_padj = min(min_padj),

    .groups = "drop"
  ) %>%
  arrange(desc(max_n_models), direction, gene)

write_tsv(result, output_file)

cat("============================================\n")
cat("DIRECTIONAL GENE CONVERGENCE COMPLETE\n")
cat("============================================\n")
cat("Rows:", nrow(result), "\n")
cat("Unique genes:", n_distinct(result$gene), "\n")
cat("UP:", sum(result$direction == "up"), "\n")
cat("DOWN:", sum(result$direction == "down"), "\n")
cat("Output:", output_file, "\n")
