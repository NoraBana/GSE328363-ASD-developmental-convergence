project_dir <- "PATH_TO_PROJECT"

library(dplyr)
library(readr)

input_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_convergent_2plus_models.tsv")

output_file <- file.path(project_dir, "results", "pseudobulk", "DEG", "convergence", "GSE328363_convergence_gene_master.tsv")

df <- read_tsv(input_file, show_col_types = FALSE)

cat("Input rows:", nrow(df), "\n")
cat("Unique genes:", n_distinct(df$gene), "\n\n")

master <- df %>%
  group_by(gene) %>%
  summarise(
    max_n_models = max(n_models),

    directions = paste(
      sort(unique(direction)),
      collapse = ","
    ),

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
          direction,
          sep = " | "
        )
      ),
      collapse = " ; "
    ),

    .groups = "drop"
  ) %>%
  arrange(desc(max_n_models), gene)

write_tsv(master, output_file)

cat("============================================\n")
cat("GENE-LEVEL CONVERGENCE MASTER TABLE COMPLETE\n")
cat("============================================\n")
cat("Unique genes:", nrow(master), "\n")
cat("Output:", output_file, "\n")
