
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ============================================================
# GSE328363 — SFARI ENRICHMENT ANALYSIS
# Correct background: all genes tested in the DEG analysis
# ============================================================

project_dir <- "PATH_TO_PROJECT"

sfari_file <- file.path(
  project_dir,
  "data",
  "SFARI",
  "SFARI_Human_Gene.csv"
)

foreground_file <- file.path(
  project_dir,
  "results",
  "pseudobulk",
  "DEG",
  "convergence",
  "GSE328363_directional_gene_convergence_human_orthologs.tsv"
)

all_deg_file <- file.path(
  project_dir,
  "results",
  "pseudobulk",
  "DEG",
  "GSE328363_all_DEG_results.tsv"
)

orthology_file <- file.path(
  project_dir,
  "data",
  "orthology",
  "HOM_MouseHumanSequence.rpt.txt"
)

outdir <- file.path(
  project_dir,
  "results",
  "pseudobulk",
  "DEG",
  "convergence",
  "SFARI"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("\n============================================\n")
cat("GSE328363 — SFARI ENRICHMENT ANALYSIS\n")
cat("============================================\n\n")

# ------------------------------------------------------------
# 1. Read SFARI
# ------------------------------------------------------------

sfari <- read_csv(
  sfari_file,
  show_col_types = FALSE
)

cat("SFARI rows:", nrow(sfari), "\n")

# Clean column names
names(sfari) <- make.names(names(sfari))

# Check required columns
required_sfari <- c(
  "gene.symbol",
  "ensembl.id",
  "gene.score"
)

missing_sfari <- setdiff(required_sfari, names(sfari))

if (length(missing_sfari) > 0) {
  stop(
    "Missing SFARI columns: ",
    paste(missing_sfari, collapse = ", ")
  )
}

sfari_clean <- sfari %>%
  transmute(
    human_gene = gene.symbol,
    ensembl_id = ensembl.id,
    gene_score = suppressWarnings(as.numeric(gene.score))
  ) %>%
  filter(
    !is.na(human_gene),
    human_gene != "",
    !is.na(gene_score)
  ) %>%
  distinct(human_gene, .keep_all = TRUE)

cat("SFARI genes with valid scores:", nrow(sfari_clean), "\n")

cat("SFARI category sizes:\n")
cat(" Category 1:", sum(sfari_clean$gene_score == 1), "\n")
cat(" Category 1–2:", sum(sfari_clean$gene_score <= 2), "\n")
cat(" Category 1–3:", sum(sfari_clean$gene_score <= 3), "\n\n")


# ------------------------------------------------------------
# 2. Read convergence foreground
# ------------------------------------------------------------

foreground <- read_tsv(
  foreground_file,
  show_col_types = FALSE
)

cat("Input convergence rows:", nrow(foreground), "\n")

if (!"gene" %in% names(foreground)) {
  stop("Foreground file does not contain 'gene'")
}

if (!"human_gene" %in% names(foreground)) {
  stop("Foreground file does not contain 'human_gene'")
}

foreground_genes <- foreground %>%
  filter(
    !is.na(human_gene),
    human_gene != ""
  ) %>%
  distinct(human_gene)

cat(
  "Unique human genes in convergence set:",
  nrow(foreground_genes),
  "\n\n"
)


# ------------------------------------------------------------
# 3. Read complete DEG table
# ------------------------------------------------------------

all_deg <- read_tsv(
  all_deg_file,
  show_col_types = FALSE
)

cat("All DEG rows:", nrow(all_deg), "\n")

if (!"gene" %in% names(all_deg)) {
  stop("All DEG file does not contain 'gene'")
}

background_mouse <- all_deg %>%
  filter(
    !is.na(gene),
    gene != ""
  ) %>%
  distinct(gene)

cat(
  "Unique mouse genes in complete DEG analysis:",
  nrow(background_mouse),
  "\n\n"
)


# ------------------------------------------------------------
# 4. Read MGI orthology table
# ------------------------------------------------------------

cat("Reading MGI orthology table...\n")

mgi <- read_tsv(
  orthology_file,
  skip = 1,
  col_names = FALSE,
  quote = "",
  comment = "",
  show_col_types = FALSE
)

# The downloaded .rpt file is tab-delimited.
# Columns of interest:
# 1 = DB Class Key
# 2 = Common Organism Name
# 4 = Symbol
#
# We only need mouse and human rows.

if (ncol(mgi) < 4) {
  stop("Unexpected format of HOM_MouseHumanSequence.rpt.txt")
}

names(mgi)[1:4] <- c(
  "db_class_key",
  "organism",
  "symbol",
  "dummy"
)

# IMPORTANT:
# Because the first line may have been parsed differently depending
# on the file header, inspect organism/symbol from the actual fields.

# Re-read robustly using explicit column positions.
mgi_raw <- read.delim(
  orthology_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("MGI rows:", nrow(mgi_raw), "\n")

# Expected columns:
# DB Class Key
# Common Organism Name
# NCBI Taxon ID
# Symbol

required_mgi <- c(
  "DB Class Key",
  "Common Organism Name",
  "Symbol"
)

missing_mgi <- setdiff(required_mgi, names(mgi_raw))

if (length(missing_mgi) > 0) {
  stop(
    "Missing MGI columns: ",
    paste(missing_mgi, collapse = ", ")
  )
}

mouse <- mgi_raw %>%
  filter(
    `Common Organism Name` == "mouse, laboratory"
  ) %>%
  transmute(
    db_class_key = `DB Class Key`,
    mouse_gene = Symbol
  ) %>%
  filter(
    !is.na(mouse_gene),
    mouse_gene != ""
  ) %>%
  distinct()

human <- mgi_raw %>%
  filter(
    `Common Organism Name` == "human"
  ) %>%
  transmute(
    db_class_key = `DB Class Key`,
    human_gene = Symbol
  ) %>%
  filter(
    !is.na(human_gene),
    human_gene != ""
  ) %>%
  distinct()

orthologs <- mouse %>%
  inner_join(
    human,
    by = "db_class_key",
    relationship = "many-to-many"
  ) %>%
  distinct(mouse_gene, human_gene)

cat(
  "Unique mouse-human orthology pairs:",
  nrow(orthologs),
  "\n"
)


# ------------------------------------------------------------
# 5. Construct HUMAN background
# ------------------------------------------------------------

background_human <- background_mouse %>%
  inner_join(
    orthologs,
    by = c("gene" = "mouse_gene"),
    relationship = "many-to-many"
  ) %>%
  distinct(human_gene)

cat(
  "Background human genes:",
  nrow(background_human),
  "\n\n"
)

if (nrow(background_human) == 0) {
  stop("Background mapping produced zero human genes.")
}


# ------------------------------------------------------------
# 6. Make sure foreground is inside background
# ------------------------------------------------------------

foreground_human <- foreground_genes %>%
  inner_join(
    background_human,
    by = "human_gene"
  ) %>%
  distinct()

cat(
  "Convergence genes present in DEG background:",
  nrow(foreground_human),
  "\n"
)

cat(
  "Convergence genes absent from DEG background:",
  nrow(foreground_genes) - nrow(foreground_human),
  "\n\n"
)


# ------------------------------------------------------------
# 7. SFARI categories
# ------------------------------------------------------------

sfari_sets <- list(
  SFARI_Cat1 = sfari_clean %>%
    filter(gene_score == 1) %>%
    pull(human_gene) %>%
    unique(),

  SFARI_Cat1_2 = sfari_clean %>%
    filter(gene_score <= 2) %>%
    pull(human_gene) %>%
    unique(),

  SFARI_Cat1_3 = sfari_clean %>%
    filter(gene_score <= 3) %>%
    pull(human_gene) %>%
    unique()
)


# ------------------------------------------------------------
# 8. Fisher enrichment
# ------------------------------------------------------------

run_enrichment <- function(category_name, sfari_genes) {

  sfari_genes <- intersect(
    sfari_genes,
    background_human$human_gene
  )

  convergence <- foreground_human$human_gene
  background <- background_human$human_gene

  a <- sum(convergence %in% sfari_genes)
  b <- sum(!(convergence %in% sfari_genes))

  c <- sum(
    background %in% sfari_genes &
      !(background %in% convergence)
  )

  d <- sum(
    !(background %in% sfari_genes) &
      !(background %in% convergence)
  )

  mat <- matrix(
    c(a, b, c, d),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(mat, alternative = "greater")

  tibble(
    category = category_name,
    convergence_genes = length(convergence),
    background_genes = length(background),
    sfari_genes_in_background = length(sfari_genes),
    sfari_genes_in_convergence = a,
    non_sfari_convergence_genes = b,
    odds_ratio = unname(ft$estimate),
    pvalue = ft$p.value
  )
}


# ------------------------------------------------------------
# 9. Run all three tests
# ------------------------------------------------------------

results <- bind_rows(
  run_enrichment(
    "SFARI_Cat1",
    sfari_sets$SFARI_Cat1
  ),

  run_enrichment(
    "SFARI_Cat1_2",
    sfari_sets$SFARI_Cat1_2
  ),

  run_enrichment(
    "SFARI_Cat1_3",
    sfari_sets$SFARI_Cat1_3
  )
) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")
  )

cat("============================================\n")
cat("SFARI ENRICHMENT RESULTS\n")
cat("============================================\n\n")

print(results)


# ------------------------------------------------------------
# 10. Save enrichment results
# ------------------------------------------------------------

write_tsv(
  results,
  file.path(
    outdir,
    "GSE328363_SFARI_enrichment_results.tsv"
  )
)


# ------------------------------------------------------------
# 11. Identify individual SFARI genes in convergence
# ------------------------------------------------------------

sfari_convergent <- foreground %>%
  filter(
    !is.na(human_gene),
    human_gene != ""
  ) %>%
  distinct(human_gene, .keep_all = TRUE) %>%
  left_join(
    sfari_clean,
    by = "human_gene"
  ) %>%
  filter(
    !is.na(gene_score)
  ) %>%
  arrange(
    gene_score,
    desc(max_n_models),
    human_gene
  )

cat("\n============================================\n")
cat("SFARI GENES IN CONVERGENCE SET\n")
cat("============================================\n\n")

cat(
  "Number of convergent SFARI genes:",
  nrow(sfari_convergent),
  "\n\n"
)

print(
  sfari_convergent %>%
    select(
      human_gene,
      gene_score,
      everything()
    ),
  n = min(30, nrow(sfari_convergent))
)


write_tsv(
  sfari_convergent,
  file.path(
    outdir,
    "GSE328363_SFARI_convergent_genes.tsv"
  )
)


# ------------------------------------------------------------
# 12. Save background mapping
# ------------------------------------------------------------

write_tsv(
  background_human,
  file.path(
    outdir,
    "GSE328363_DEG_background_human_genes.tsv"
  )
)


# ------------------------------------------------------------
# 13. Summary
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ANALYSIS COMPLETE\n")
cat("============================================\n\n")

cat(
  "Foreground convergence genes:",
  nrow(foreground_human),
  "\n"
)

cat(
  "Background human genes:",
  nrow(background_human),
  "\n"
)

cat(
  "Convergent SFARI genes:",
  nrow(sfari_convergent),
  "\n\n"
)

cat(
  "Results:\n",
  file.path(outdir, "GSE328363_SFARI_enrichment_results.tsv"),
  "\n"
)

cat(
  "SFARI convergent genes:\n",
  file.path(outdir, "GSE328363_SFARI_convergent_genes.tsv"),
  "\n"
)

cat(
  "Human DEG background:\n",
  file.path(outdir, "GSE328363_DEG_background_human_genes.tsv"),
  "\n\n"
)

