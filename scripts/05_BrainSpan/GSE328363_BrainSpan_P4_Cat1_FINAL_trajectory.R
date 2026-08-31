#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

# ============================================================
# GSE328363
#
# FINAL HUMAN DEVELOPMENTAL CONVERGENCE ANALYSIS
#
# Question:
#
# Do human cortical developmental trajectories differ between
# genes that converge UP versus DOWN in the mouse ASD models
# at P4?
#
# Input:
#   1. P4 SFARI Cat1 mouse convergence
#   2. Human BrainSpan cortical developmental expression
#
# Output:
#   Gene-level developmental trajectories
#   UP vs DOWN group comparison
#   Developmental summary
#   Visualization
# ============================================================

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

project_dir <- "PATH_TO_PROJECT"

sfari_dir <- file.path(
  project_dir,
  "results",
  "pseudobulk",
  "DEG",
  "convergence",
  "SFARI"
)

expr_file <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_Cat1_gene_age_expression.tsv"
)

conv_file <- file.path(
  sfari_dir,
  "GSE328363_SFARI_Cat1_true_convergence_gene_stage.tsv"
)

out_gene <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_P4_Cat1_FINAL_gene_trajectories.tsv"
)

out_group <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_P4_Cat1_FINAL_group_summary.tsv"
)

out_age <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_P4_Cat1_FINAL_age_summary.tsv"
)

out_png <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_P4_Cat1_FINAL_trajectories.png"
)

out_pdf <- file.path(
  sfari_dir,
  "GSE328363_BrainSpan_P4_Cat1_FINAL_trajectories.pdf"
)


cat("\n")
cat("============================================================\n")
cat("GSE328363 — FINAL HUMAN DEVELOPMENTAL CONVERGENCE ANALYSIS\n")
cat("============================================================\n\n")


# ------------------------------------------------------------
# 2. Read BrainSpan developmental expression
# ------------------------------------------------------------

cat("Reading BrainSpan expression...\n")

expr <- read_tsv(
  expr_file,
  show_col_types = FALSE
)

cat("BrainSpan gene-age rows:", nrow(expr), "\n")


if (!all(c(
  "gene_symbol",
  "age_clean",
  "developmental_stage",
  "mean_RPKM"
) %in% names(expr))) {

  stop(
    "ERROR: Required columns missing from BrainSpan expression table."
  )
}


# ------------------------------------------------------------
# 3. Read mouse convergence results
# ------------------------------------------------------------

cat("\nReading mouse convergence results...\n")

true <- read_tsv(
  conv_file,
  show_col_types = FALSE
)

cat("Total convergence rows:", nrow(true), "\n")

if (!"timepoint" %in% names(true)) {
  stop("ERROR: 'timepoint' column not found.")
}

if (!"mean_log2FC" %in% names(true)) {
  stop("ERROR: 'mean_log2FC' column not found.")
}


# ------------------------------------------------------------
# 4. Select P4 convergence
# ------------------------------------------------------------

true_p4 <- true %>%
  filter(timepoint == "P4")

cat("P4 convergence rows:", nrow(true_p4), "\n")


# ------------------------------------------------------------
# 5. Determine mouse convergence direction
#
# mean_log2FC > 0  = UP
# mean_log2FC < 0  = DOWN
# ------------------------------------------------------------

true_p4 <- true_p4 %>%
  mutate(
    mouse_direction = case_when(
      mean_log2FC > 0 ~ "UP",
      mean_log2FC < 0 ~ "DOWN",
      TRUE ~ "MIXED"
    )
  )

cat("\nMouse P4 convergence directions:\n")
print(table(true_p4$mouse_direction))


# ------------------------------------------------------------
# 6. Keep only clear UP/DOWN genes
# ------------------------------------------------------------

direction_table <- true_p4 %>%
  filter(mouse_direction %in% c("UP", "DOWN")) %>%
  select(
    human_gene,
    timepoint,
    mouse_direction,
    n_convergent_contexts,
    max_n_models,
    mean_n_models,
    mean_log2FC,
    min_padj,
    gene_score
  ) %>%
  distinct()

cat(
  "\nGenes with clear P4 direction:",
  nrow(direction_table),
  "\n"
)


# ------------------------------------------------------------
# 7. Match mouse genes to human BrainSpan genes
# ------------------------------------------------------------

matched <- expr %>%
  inner_join(
    direction_table,
    by = c("gene_symbol" = "human_gene")
  )

cat("Matched BrainSpan rows:", nrow(matched), "\n")

cat(
  "Matched genes:",
  n_distinct(matched$gene_symbol),
  "\n"
)


# ------------------------------------------------------------
# 8. Define developmental period
#
# IMPORTANT:
#
# BrainSpan developmental_stage contains values such as:
#
#   Prenatal 12 pcw
#   Prenatal 16 pcw
#   Postnatal 10 mos
#   Postnatal 1 yrs
#
# Therefore we identify the broad period from the beginning
# of the string rather than using == "Prenatal".
# ------------------------------------------------------------

matched <- matched %>%
  mutate(
    developmental_period = case_when(
      grepl("^Prenatal", developmental_stage) ~ "Prenatal",
      grepl("^Postnatal", developmental_stage) ~ "Postnatal",
      TRUE ~ NA_character_
    )
  )

cat("\nDevelopmental periods:\n")
print(table(matched$developmental_period, useNA = "ifany"))


# ------------------------------------------------------------
# 9. Log-transform expression
#
# RPKM values are highly right-skewed.
# log2(RPKM + 0.1) gives a more stable developmental measure.
# ------------------------------------------------------------

matched <- matched %>%
  mutate(
    log2_RPKM = log2(mean_RPKM + 0.1)
  )


# ------------------------------------------------------------
# 10. Gene-level prenatal/postnatal trajectory
# ------------------------------------------------------------

gene_trajectory <- matched %>%
  filter(
    developmental_period %in% c(
      "Prenatal",
      "Postnatal"
    )
  ) %>%
  group_by(
    gene_symbol,
    mouse_direction
  ) %>%
  summarise(

    prenatal_mean = mean(
      log2_RPKM[
        developmental_period == "Prenatal"
      ],
      na.rm = TRUE
    ),

    postnatal_mean = mean(
      log2_RPKM[
        developmental_period == "Postnatal"
      ],
      na.rm = TRUE
    ),

    n_prenatal = sum(
      developmental_period == "Prenatal"
    ),

    n_postnatal = sum(
      developmental_period == "Postnatal"
    ),

    .groups = "drop"
  ) %>%
  mutate(

    prenatal_to_postnatal =
      postnatal_mean - prenatal_mean

  )


# ------------------------------------------------------------
# 11. Remove genes without complete trajectories
# ------------------------------------------------------------

gene_trajectory <- gene_trajectory %>%
  filter(
    n_prenatal > 0,
    n_postnatal > 0,
    is.finite(prenatal_to_postnatal)
  )

cat(
  "\nGenes with complete human developmental trajectories:",
  nrow(gene_trajectory),
  "\n"
)

cat("\nUP / DOWN genes represented in BrainSpan:\n")
print(table(gene_trajectory$mouse_direction))


# ------------------------------------------------------------
# 12. Add mouse convergence statistics
# ------------------------------------------------------------

gene_trajectory <- gene_trajectory %>%
  left_join(
    direction_table,
    by = c(
      "gene_symbol" = "human_gene",
      "mouse_direction" = "mouse_direction"
    )
  )


# ------------------------------------------------------------
# 13. Save gene-level results
# ------------------------------------------------------------

write_tsv(
  gene_trajectory,
  out_gene
)


# ------------------------------------------------------------
# 14. Developmental age summary
#
# This keeps the actual BrainSpan age-specific expression.
# It is useful for showing individual developmental
# trajectories rather than only prenatal/postnatal averages.
# ------------------------------------------------------------

age_summary <- matched %>%
  filter(
    developmental_period %in% c(
      "Prenatal",
      "Postnatal"
    )
  ) %>%
  group_by(
    gene_symbol,
    mouse_direction,
    age_clean,
    developmental_stage,
    developmental_period
  ) %>%
  summarise(
    mean_log2_RPKM = mean(
      log2_RPKM,
      na.rm = TRUE
    ),
    mean_RPKM = mean(
      mean_RPKM,
      na.rm = TRUE
    ),
    n_samples = n(),
    .groups = "drop"
  )

write_tsv(
  age_summary,
  out_age
)


# ------------------------------------------------------------
# 15. Group-level summary
# ------------------------------------------------------------

group_summary <- gene_trajectory %>%
  group_by(mouse_direction) %>%
  summarise(

    n_genes = n(),

    mean_change = mean(
      prenatal_to_postnatal,
      na.rm = TRUE
    ),

    median_change = median(
      prenatal_to_postnatal,
      na.rm = TRUE
    ),

    sd_change = sd(
      prenatal_to_postnatal,
      na.rm = TRUE
    ),

    mean_prenatal = mean(
      prenatal_mean,
      na.rm = TRUE
    ),

    mean_postnatal = mean(
      postnatal_mean,
      na.rm = TRUE
    ),

    .groups = "drop"
  )

write_tsv(
  group_summary,
  out_group
)


# ------------------------------------------------------------
# 16. Print group summary
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("UP vs DOWN HUMAN DEVELOPMENTAL TRAJECTORY\n")
cat("============================================================\n\n")

print(group_summary)


# ------------------------------------------------------------
# 17. Statistical comparison
#
# Question:
#
# Is the prenatal -> postnatal change different between
# genes that were UP versus DOWN in mouse P4?
#
# Non-parametric Wilcoxon rank-sum test.
# ------------------------------------------------------------

up_change <- gene_trajectory %>%
  filter(mouse_direction == "UP") %>%
  pull(prenatal_to_postnatal) %>%
  .[is.finite(.)]

down_change <- gene_trajectory %>%
  filter(mouse_direction == "DOWN") %>%
  pull(prenatal_to_postnatal) %>%
  .[is.finite(.)]


if (
  length(up_change) >= 2 &&
  length(down_change) >= 2
) {

  wilcox_result <- wilcox.test(
    up_change,
    down_change,
    exact = FALSE
  )

  cat("\nWilcoxon rank-sum test:\n")
  print(wilcox_result)

  cat(
    "\nMedian UP change:",
    median(up_change),
    "\n"
  )

  cat(
    "Median DOWN change:",
    median(down_change),
    "\n"
  )

} else {

  cat(
    "\nNot enough genes for statistical comparison.\n"
  )
}


# ------------------------------------------------------------
# 18. Strongest increases
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("STRONGEST PRENATAL -> POSTNATAL INCREASES\n")
cat("============================================================\n\n")

print(
  gene_trajectory %>%
    arrange(
      desc(prenatal_to_postnatal)
    ) %>%
    select(
      gene_symbol,
      mouse_direction,
      prenatal_mean,
      postnatal_mean,
      prenatal_to_postnatal
    ) %>%
    head(15)
)


# ------------------------------------------------------------
# 19. Strongest decreases
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("STRONGEST PRENATAL -> POSTNATAL DECREASES\n")
cat("============================================================\n\n")

print(
  gene_trajectory %>%
    arrange(
      prenatal_to_postnatal
    ) %>%
    select(
      gene_symbol,
      mouse_direction,
      prenatal_mean,
      postnatal_mean,
      prenatal_to_postnatal
    ) %>%
    head(15)
)


# ------------------------------------------------------------
# 20. Visualization
# ------------------------------------------------------------

plot_data <- gene_trajectory %>%
  select(
    gene_symbol,
    mouse_direction,
    prenatal_to_postnatal
  )

p <- ggplot(
  plot_data,
  aes(
    x = mouse_direction,
    y = prenatal_to_postnatal
  )
) +

  geom_boxplot(
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.12,
    height = 0,
    alpha = 0.7
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  labs(
    title =
      "Human cortical developmental trajectories",

    subtitle =
      "P4 mouse-convergent SFARI Cat1 genes",

    x =
      "Mouse P4 convergence direction",

    y =
      "Human postnatal − prenatal\nlog2(RPKM + 0.1)"
  ) +

  theme_bw()


ggsave(
  out_png,
  p,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  out_pdf,
  p,
  width = 8,
  height = 6
)


# ------------------------------------------------------------
# 21. Final summary
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n\n")

cat(
  "P4 convergence genes:",
  nrow(direction_table),
  "\n"
)

cat(
  "Genes with complete human trajectories:",
  nrow(gene_trajectory),
  "\n"
)

cat(
  "UP genes:",
  sum(gene_trajectory$mouse_direction == "UP"),
  "\n"
)

cat(
  "DOWN genes:",
  sum(gene_trajectory$mouse_direction == "DOWN"),
  "\n"
)


cat("\n")
cat("============================================================\n")
cat("DONE\n")
cat("============================================================\n\n")

cat("Output files:\n")

cat(
  "  ",
  out_gene,
  "\n",
  sep = ""
)

cat(
  "  ",
  out_group,
  "\n",
  sep = ""
)

cat(
  "  ",
  out_age,
  "\n",
  sep = ""
)

cat(
  "  ",
  out_png,
  "\n",
  sep = ""
)

cat(
  "  ",
  out_pdf,
  "\n",
  sep = ""
)

