# Developmental Convergence of Autism-Associated Genes Across Mouse Models and the Human Cortex

## Overview

This project investigates whether genetically heterogeneous autism spectrum disorder (ASD) mouse models converge on shared transcriptional programs, and whether these convergent molecular signatures are represented among human autism-associated genes and show interpretable developmental trajectories in the human cortex.

The analysis integrates single-nucleus transcriptomic data from 11 monogenic ASD mouse models with human ASD gene annotations and the BrainSpan developmental transcriptome.

The overall analytical framework is:

```text
GSE328363 mouse single-nucleus RNA-seq
        ↓
QC and experimental-design validation
        ↓
cell-type-aware pseudobulk aggregation
        ↓
DESeq2 differential expression
        ↓
cross-model directional convergence
        ↓
mouse–human ortholog mapping
        ↓
SFARI ASD-gene enrichment
        ↓
P4 SFARI Category 1 cellular landscape
        ↓
human cortical BrainSpan developmental trajectories
        ↓
biological interpretation
```

The project was inspired by the study *Cortical development dynamics across autism spectrum disorder mouse models*, which used single-nucleus multi-omics to investigate convergent developmental effects across genetically diverse ASD mouse models.

The present analysis extends this framework by focusing on transcriptomic convergence, its relationship to high-confidence human ASD genes, cellular context at the P4 developmental stage, and the normal developmental expression of the corresponding human genes in the cortex.

---

# Central Question

The central question is:

> **Do genetically heterogeneous ASD mouse models converge on shared molecular programs, and are these programs represented among human autism-associated genes and human cortical developmental trajectories?**

More specifically, the analysis asks:

1. Do different ASD mouse models show concordant transcriptional changes?
2. Which genes show directional convergence across multiple ASD models?
3. Are human orthologs of these convergent genes enriched for high-confidence ASD risk genes?
4. Is convergence particularly informative at specific developmental stages and cellular contexts?
5. How do the corresponding human ASD-associated genes behave across normal human cortical development?

---

# 1. Mouse Dataset: GSE328363

The primary experimental dataset is GEO accession **GSE328363**, containing single-nucleus multi-omic data generated from multiple monogenic ASD mouse models.

The experimental design includes:

* 11 ASD mutant genotypes
* WT reference samples
* three developmental stages:

  * E14.5
  * P4
  * P14
* three major tissue categories:

  * Forebrain
  * Cerebellum
  * CTX-HC
* multiple cell types
* genotype-versus-WT comparisons

The original study generated both RNA and ATAC measurements. The present analysis focuses on the transcriptomic component for pseudobulk differential expression and cross-model convergence analysis.

The biological motivation is that distinct ASD-associated mutations may produce different primary molecular effects while ultimately perturbing shared developmental transcriptional programs.

---

# 2. Experimental Design and QC

Before differential expression analysis, the dataset structure and metadata were explicitly examined.

The QC and design-validation stage included assessment of:

* sample identities
* genotype assignments
* developmental stages
* tissue identities
* cell-type annotations
* biological replicate structure
* WT reference assignments
* sample-level consistency

This step was particularly important because inconsistencies in the original sample metadata required resolution before downstream analysis.

The final DEG dataset confirms the intended experimental structure.

## Final DEG Dataset

The complete DEG result table,

```text
GSE328363_all_DEG_results.tsv
```

contains:

* **7,532,213 DEG rows**
* **20,555 unique genes**
* **76 biological contexts**
* **831 genotype-vs-WT comparisons**

The 76 biological contexts correspond to combinations of:

```text
tissue × developmental stage × cell type
```

The 831 comparisons represent genotype-versus-WT contrasts across the experimental design.

All 11 mutant genotypes are represented, with WT used as the reference.

All three developmental stages are represented:

* E14.5
* P4
* P14

All three tissue categories are represented:

* Forebrain
* Cerebellum
* CTX-HC

## Comparison-Level Validation

The DEG comparison structure was independently checked against the comparison summary.

The validation showed:

| Check                                |  Result |
| ------------------------------------ | ------: |
| DEG comparisons                      | **831** |
| Summary comparisons                  | **831** |
| DEG comparisons missing from summary |   **0** |
| Summary comparisons missing from DEG |   **0** |
| Gene/comparison duplication          |   **0** |

Thus, all 831 genotype-vs-WT comparisons represented in the DEG table were accounted for in the comparison summary, with no missing or extra comparisons.

The DEG table also contained complete identifiers for the principal experimental variables, including:

* gene
* tissue
* developmental stage
* cell type
* genotype
* reference

Missing values in statistical fields such as `pvalue` and `padj` were present, as expected for DESeq2 output, but there was no missingness in the core gene or experimental-design metadata.

This provided a consistent basis for downstream convergence analysis.

---

# 3. Cell-Type-Aware Pseudobulk Differential Expression

Individual nuclei were not treated as independent biological replicates.

Instead, RNA counts were aggregated using a pseudobulk strategy, preserving the biological replicate structure.

The analysis was performed within the relevant combinations of:

```text
cell type × genotype × developmental stage
```

and differential expression was subsequently assessed using DESeq2.

For each relevant biological context, mutant genotypes were compared against their corresponding WT reference.

The resulting DEG table preserves:

* tissue
* developmental stage
* cell type
* genotype
* WT reference
* gene
* base mean
* log2 fold change
* statistical significance
* adjusted p-value

The complete DEG table is approximately **1.1 GB** and is therefore not included in the GitHub repository.

The scripts required to regenerate it are provided in:

```text
scripts/02_pseudobulk_DEG/
```

---

# 4. Cross-Model Transcriptional Convergence

The central analysis asks a different question from conventional differential-expression analysis.

Instead of asking:

> Which genes are altered in one particular ASD model?

the analysis asks:

> **Which genes show concordant differential expression across multiple genetically distinct ASD models?**

The convergence analysis starts from the complete DEG table:

```text
7,532,213 DEG rows
        ↓
FDR < 0.05
        ↓
significant DEGs
        ↓
UP / DOWN classification
        ↓
tissue × developmental stage × cell type × gene × direction
        ↓
number of distinct ASD models supporting the same direction
        ↓
≥2 ASD models
        ↓
directionally convergent genes
```

A gene is classified as directionally convergent when it is significantly altered in the same direction in at least two different ASD models within the same biological context.

Therefore, convergence should be interpreted as:

> **genes showing concordant differential expression in at least two ASD models**

rather than as genes shared by all 11 models.

## Statistical Definition

Significance was defined as:

```text
adjusted p-value < 0.05
```

No additional absolute effect-size threshold was imposed.

For direction assignment:

```text
log2FoldChange > 0  → UP
log2FoldChange < 0  → DOWN
```

Consequently, statistically significant changes with relatively small effect sizes may contribute to the convergence set.

This is an intentional analytical choice and should be considered when interpreting individual genes.

---

# 5. Cross-Model Convergence Results

The convergence analysis produced several levels of output that should be distinguished.

The initial directional-convergence output contained:

* **9,333 directional convergence records**

After applying the criterion of support by at least two distinct ASD models, the analysis identified:

* **2,172 convergent context × gene × direction records**
* **1,157 unique mouse genes**
* **50 biological contexts**
* **1,380 DOWN convergence records**
* **792 UP convergence records**

A convergence record represents a specific combination of:

```text
tissue × developmental stage × cell type × gene × direction
```

Therefore:

> **2,172 convergence records do not represent 2,172 unique genes.**

The corresponding number of unique mouse genes is **1,157**.

## Number of ASD Models Supporting the Same Direction

The distribution of model support was:

| ASD models supporting the same direction | Convergence records |
| ---------------------------------------: | ------------------: |
|                                        2 |               1,377 |
|                                        3 |                 465 |
|                                        4 |                 219 |
|                                        5 |                  72 |
|                                        6 |                  23 |
|                                        7 |                  14 |
|                                        8 |                   1 |
|                                        9 |                   1 |

The maximum observed convergence involved **9 of the 11 ASD models**.

Examples of highly recurrent convergent genes included:

* **Brinp2** — 9 models, DOWN
* **Negr1** — 8 models, DOWN
* **Actr3b** — 7 models, DOWN
* **Astn2** — 7 models, DOWN
* **Camk2a** — 7 models, DOWN
* **Kcnip4** — 7 models, DOWN
* **Car10** — 7 models, DOWN

A particularly strong concentration of multi-model convergence was observed in the:

```text
CTX-HC → P4 → Layer II/IV → DOWN
```

context.

This indicates that convergence is not uniformly distributed across all developmental and cellular contexts. Instead, it can become particularly pronounced at specific developmental stages and cell types.

---

# 6. Mouse–Human Ortholog Mapping

To investigate human relevance, mouse convergence genes were mapped to human orthologs using the Mouse Genome Informatics (MGI) homology resource.

The source orthology table was:

```text
HOM_MouseHumanSequence.rpt.txt
```

The mapping produced:

* **1,157 mouse convergence genes**
* **1,063 unique human genes with ortholog mappings**
* **115 mouse genes without a mapped human ortholog**
* **17 mouse genes with multiple human ortholog mappings**
* **1,295 mapping output rows**

The 1,295 mapping rows do not represent 1,295 unique human genes.

The additional rows arise from mouse genes with multiple valid orthology mappings.

These mappings were retained rather than automatically collapsed so that potentially valid one-to-many orthology relationships were not discarded.

The workflow was:

```text
mouse convergence genes
        ↓
MGI mouse–human orthology
        ↓
human ortholog convergence set
```

The corresponding script is:

```text
scripts/map_GSE328363_mouse_to_human_orthologs.R
```

---

# 7. SFARI ASD-Gene Enrichment

The human orthologs of the mouse convergence genes were compared with ASD-associated genes from the SFARI Gene database.

The enrichment analysis used a deliberately defined background.

Rather than comparing the convergence set against the entire mouse or human genome, the background consisted of:

> **human orthologs derived from the complete set of genes represented in the DEG analysis**

This provides a more appropriate analysis universe because it controls for genes that were actually represented in the experimental transcriptomic dataset.

The enrichment workflow was:

```text
all DEG mouse genes
        ↓
mouse → human ortholog mapping
        ↓
background human gene set
```

and independently:

```text
mouse convergence genes
        ↓
mouse → human ortholog mapping
        ↓
human convergence foreground
```

The foreground and background were then compared against SFARI ASD-gene categories.

---

# 8. SFARI Enrichment Results

A strong enrichment was observed for high-confidence ASD-associated genes.

## SFARI Category 1

|                  | Background | Convergence |
| ---------------- | ---------: | ----------: |
| SFARI Cat1 genes |        238 |          54 |
| Total genes      |     15,183 |       1,063 |

The enrichment statistics were:

```text
Odds ratio = 4.05
p = 6.23 × 10⁻¹⁵
```

SFARI Category 1 genes therefore represented approximately:

* **5.08%** of the human convergence set
* **1.57%** of the human DEG-derived background

This corresponds to an approximately **4-fold enrichment**.

The enrichment remained highly significant when broader SFARI categories were considered:

| SFARI category | Background | Convergence | Odds ratio |      p-value |
| -------------- | ---------: | ----------: | ---------: | -----------: |
| Cat1           |        238 |          54 |       4.05 | 6.23 × 10⁻¹⁵ |
| Cat1–2         |        892 |         187 |       4.06 | 4.48 × 10⁻⁴⁵ |
| Cat1–3         |      1,118 |         230 |       4.11 | 1.17 × 10⁻⁵⁴ |

These results provide an important bridge between transcriptional convergence across genetically diverse ASD mouse models and human ASD genetics.

Importantly, SFARI enrichment is independent of the later BrainSpan developmental analysis: it establishes the human ASD-genetic relevance of the mouse convergence set before developmental expression trajectories are examined.

---

# 9. P4 SFARI Category 1 Convergence

The developmental analysis subsequently focused on **P4**, which provided the most informative context for linking the mouse convergence signal to human developmental expression.

This does **not** imply that E14.5 or P14 were uninformative.

Rather, the combination of:

```text
SFARI Cat1
+
cross-model convergence
+
developmental stage
+
cellular context
```

identified P4 as a particularly useful stage for the downstream mouse-to-human analysis.

At P4:

* **48 SFARI Category 1 genes** showed convergent expression changes
* **34 were DOWN**
* **14 were UP**

The P4 Cat1 set included well-known ASD-associated genes such as:

* CACNA1C
* SCN2A
* GRIN2B
* GRIA2
* NRXN1
* RIMS1
* SHANK2
* ANK2
* ANK3
* UBE3A
* CDKL5
* SATB2
* FOXP2

The P4 analysis examined how these genes were distributed across cellular contexts and ASD models.

The principal landscape output is:

```text
GSE328363_SFARI_Cat1_P4_landscape_heatmap.pdf
```

with supporting tables describing:

* gene × model relationships
* gene × cell-type relationships
* directionality
* convergent cellular contexts

The cellular landscape indicates that the P4 Cat1 convergence signal is concentrated in particular neuronal and glial contexts rather than being uniformly distributed across all cell types.

---

# 10. Human BrainSpan Developmental Context

The final stage of the analysis asks how the corresponding human ASD-associated genes behave during normal human cortical development.

For this purpose, the **BrainSpan Atlas of the Developing Human Brain** was used.

The human developmental transcriptome includes prenatal and postnatal periods, with sampled stages including:

* 8 pcw
* 9 pcw
* 12 pcw
* 13 pcw
* 16 pcw
* 17 pcw
* 19 pcw
* 21 pcw
* 24 pcw
* 25 pcw
* 35 pcw
* 37 pcw
* 4 months
* 10 months
* 1 year
* 2 years
* later childhood
* adulthood

The analysis was restricted to cortical regions.

The cortical regions represented include:

* DFC
* MFC
* OFC
* VFC
* PCx
* IPC
* TCx
* STC
* ITC
* Ocx
* M1/M1C
* S1C
* M1C-S1C
* A1C
* V1C

This provides a human developmental expression framework for the orthologs of the P4-convergent SFARI Cat1 genes.

---

# 11. P4 Mouse Convergence in Human Cortical Development

The central BrainSpan question was:

> **How do genes that are convergently altered in the P4 mouse ASD models behave during normal human cortical development?**

The analysis examined prenatal-to-postnatal expression trajectories of the corresponding human genes.

Of the **48 P4 SFARI Cat1 convergence genes**:

* **47 genes** had complete prenatal-to-postnatal BrainSpan trajectories
* **33** belonged to the mouse-DOWN group
* **14** belonged to the mouse-UP group

The mean prenatal-to-postnatal expression change was:

| Mouse convergence direction | Mean developmental change |
| --------------------------- | ------------------------: |
| DOWN                        |               +0.434 log₂ |
| UP                          |               −0.035 log₂ |

The difference between the groups was evaluated using a Wilcoxon test:

```text
p = 0.1663
```

The difference therefore did **not** reach conventional statistical significance.

The BrainSpan result is consequently interpreted conservatively.

It does not demonstrate that these genes are dysregulated in human ASD.

Instead, it provides developmental context for the human orthologs of genes that were convergently perturbed in the mouse ASD models.

A scientifically appropriate interpretation is:

> **Human BrainSpan data provide developmental context for the P4-convergent ASD-associated genes.**

The analysis should not be described as demonstrating human developmental convergence.

---

# 12. Biological Interpretation

The convergent gene sets point toward several broad neurodevelopmental themes, including:

| Biological theme                   | Interpretation                                |
| ---------------------------------- | --------------------------------------------- |
| Synaptic signaling                 | Synaptic communication and neurotransmission  |
| Ion channel activity               | Neuronal excitability                         |
| Glutamatergic/GABAergic signaling  | Excitatory–inhibitory signaling               |
| Axon/dendrite organization         | Neuronal connectivity                         |
| Neurodevelopment                   | Neuronal differentiation and maturation       |
| Transcription/chromatin regulation | Developmental gene regulation                 |
| Cytoskeleton/cell structure        | Neuronal morphology and cellular organization |

These themes should be interpreted at the level of biological processes and molecular functions rather than as evidence for a single causal ASD pathway.

The results are consistent with the interpretation that genetically heterogeneous ASD models can perturb shared molecular programs involving:

* neuronal communication
* excitability
* connectivity
* maturation
* developmental regulation
* cellular organization

The convergence analysis provides the cross-model evidence, while the SFARI analysis provides an independent connection to human ASD genetics.

---

# 13. Main Findings

## 1. Robust experimental-design and DEG framework

The transcriptomic analysis produced:

* **7,532,213 DEG rows**
* **20,555 genes**
* **76 biological contexts**
* **831 genotype-vs-WT comparisons**

All 831 comparisons were independently matched to the comparison summary, with:

* 0 missing comparisons
* 0 extra comparisons
* no gene/comparison duplication

This establishes a consistent foundation for downstream cross-model analysis.

---

## 2. Cross-model transcriptional convergence

Across 11 genetically diverse ASD mouse models, multiple genes showed concordant differential expression in at least two models.

The analysis identified:

* **9,333 directional convergence records**
* **2,172 ≥2-model convergence records**
* **1,157 unique mouse convergence genes**
* **792 UP**
* **1,380 DOWN**
* maximum support of **9/11 ASD models**

The strongest multi-model convergence was concentrated in specific developmental and cellular contexts, including a prominent P4 CTX-HC signal.

---

## 3. Human ASD genetic relevance

Mouse convergence genes were mapped to human orthologs.

Of the 1,157 mouse convergence genes:

* **1,063 unique human genes** had ortholog mappings
* 115 mouse genes had no mapped human ortholog
* 17 mouse genes had multiple human ortholog mappings

SFARI ASD genes were strongly enriched among the human orthologs.

For SFARI Category 1:

```text
OR = 4.05
p = 6.23 × 10⁻¹⁵
```

The enrichment remained highly significant for broader SFARI categories.

This supports the interpretation that transcriptional convergence across genetically diverse ASD mouse models is enriched for genes with established human ASD relevance.

---

## 4. P4 cellular context

At P4:

* **48 SFARI Cat1 genes** were convergently altered
* **34 DOWN**
* **14 UP**

The corresponding cellular landscape indicates that these genes occur in specific cellular contexts rather than being uniformly distributed across all cell types.

A particularly strong convergence signal was observed in the P4 CTX-HC / Layer II/IV context.

---

## 5. Human developmental context

The 48 P4 Cat1 convergence genes were examined in the human cortical BrainSpan developmental transcriptome.

* **47 genes** had complete prenatal-to-postnatal trajectories
* 33 corresponded to the mouse-DOWN group
* 14 corresponded to the mouse-UP group

The average developmental trends differed descriptively, but the difference was not statistically significant:

```text
Wilcoxon p = 0.1663
```

Therefore, the BrainSpan analysis is presented as a **developmental-context analysis**, not as definitive evidence of human developmental convergence or human ASD dysregulation.

---

# 14. Scientific Narrative

The project can be summarized as a three-level mouse-to-human analysis.

## Level 1 — Mouse molecular convergence

```text
11 genetically diverse ASD mouse models
        ↓
single-nucleus RNA-seq
        ↓
cell-type-aware pseudobulk
        ↓
DESeq2
        ↓
cross-model directional convergence
```

This identifies genes whose expression changes concordantly across genetically distinct ASD models.

## Level 2 — Human ASD genetic relevance

```text
mouse convergent genes
        ↓
mouse–human ortholog mapping
        ↓
human convergence genes
        ↓
SFARI enrichment
```

This reveals strong enrichment for high-confidence human ASD-associated genes.

## Level 3 — Human developmental context

```text
P4-convergent SFARI Cat1 genes
        ↓
human orthologs
        ↓
BrainSpan cortical transcriptome
        ↓
prenatal → postnatal developmental trajectories
```

This places the P4-convergent human ASD-associated genes into the context of normal human cortical development.

Together, these levels connect:

```text
genetic heterogeneity
        →
transcriptional convergence
        →
human ASD genetic relevance
        →
cellular developmental context
        →
human cortical developmental trajectories
```

---

# 15. Repository Structure

The repository is organized around the analytical workflow:

```text
.
├── README.md
│
├── scripts/
│   ├── 01_QC_design/
│   ├── 02_pseudobulk_DEG/
│   ├── 03_convergence/
│   ├── 04_SFARI/
│   └── 05_BrainSpan/
│
├── results/
│   ├── QC/
│   ├── DEG/
│   ├── convergence/
│   ├── SFARI/
│   └── BrainSpan/
│
├── figures/
│
└── data/
```

The exact directory organization may be adapted as the repository is finalized.

Large external datasets and intermediate files are intentionally excluded from version control.

---

# 16. Key Analysis Scripts

## QC and Experimental Design

Scripts in:

```text
scripts/01_QC_design/
```

perform metadata, sample-identity, experimental-design, and quality-control validation.

## Pseudobulk and DEG Generation

Key scripts include:

```text
create_GSE328363_pseudobulk.R
create_GSE328363_DEG.R
```

These generate pseudobulk expression data and DESeq2 differential-expression results.

## Convergence

```text
identify_GSE328363_convergent_genes.R
```

This script identifies genes showing concordant differential expression in at least two ASD models within the same biological context.

## Mouse–Human Ortholog Mapping

```text
map_GSE328363_mouse_to_human_orthologs.R
```

This script maps mouse convergence genes to human orthologs using the MGI homology table.

## SFARI Enrichment

```text
GSE328363_SFARI_enrichment.R
```

This script tests enrichment of SFARI ASD genes among the human orthologs of mouse convergence genes.

Additional SFARI scripts generate the Cat1 context tables and P4 cellular landscape.

## BrainSpan

```text
GSE328363_BrainSpan_P4_Cat1_FINAL_trajectory.R
```

This script examines developmental expression trajectories of the P4-convergent SFARI Cat1 human genes using cortical BrainSpan data.

---

# 17. Data Sources

## GSE328363

The mouse single-nucleus dataset is available through the Gene Expression Omnibus:

```text
GSE328363
```

The raw sequencing dataset is not duplicated in this repository.

## BrainSpan

Human developmental transcriptome data were obtained from the:

**BrainSpan Atlas of the Developing Human Brain**

The analysis uses the BrainSpan gene-expression matrix and accompanying sample/gene metadata.

## Mouse–Human Orthology

Mouse–human orthology was obtained from the Mouse Genome Informatics homology report:

```text
HOM_MouseHumanSequence.rpt.txt
```

## SFARI Gene

ASD-associated gene annotations were obtained from the SFARI Gene database.

The downloaded gene table was:

```text
SFARI_Human_Gene.csv
```

---

# 18. Data Availability and Repository Size

The complete DEG result table:

```text
GSE328363_all_DEG_results.tsv
```

contains approximately **7.53 million rows** and is approximately **1.1 GB** in size.

It is therefore not included in the GitHub repository.

The scripts required to regenerate the table are provided in:

```text
scripts/02_pseudobulk_DEG/
```

Large raw sequencing datasets and external reference datasets are likewise not duplicated in the repository.

Users should download the original datasets from their respective public resources and configure the local paths used by the analysis scripts.

---

# 19. Path Placeholders

The original analysis was executed on a server filesystem using paths such as:

```text
/bigdisk/users/norah007/brain/
```

These paths are machine-specific and are not expected to exist on another system.

The repository scripts therefore use placeholder project paths that should be replaced with the user's local directory.

For example:

```r
project_dir <- "PATH_TO_PROJECT"

input_dir <- file.path(project_dir, "data")
output_dir <- file.path(project_dir, "results")
```

The repository documents the computational workflow without depending on the original server filesystem.

The original absolute paths are retained only where useful for documenting the provenance of the analysis and should be replaced before execution on another system.

---

# 20. Reproducibility

The analysis was designed as a stepwise reproducible workflow:

```text
public datasets
      ↓
QC / design validation
      ↓
pseudobulk aggregation
      ↓
DESeq2
      ↓
cross-model convergence
      ↓
mouse–human orthology
      ↓
SFARI enrichment
      ↓
P4 cellular analysis
      ↓
BrainSpan developmental analysis
```

Intermediate results are retained where useful for validating individual stages.

The large complete DEG table is intentionally excluded from version control because of its size, but the scripts necessary to regenerate it are provided.

External datasets should be downloaded from their original public sources.

---

# 21. Interpretation and Limitations

Several distinctions are important when interpreting the results.

## Convergence is not equivalent to a shared mutation

The mouse models carry different ASD-associated genetic perturbations.

Convergence refers to shared transcriptional consequences, not shared genetic causes.

## ≥2 models defines convergence

A gene is considered convergent when at least two distinct ASD models show significant differential expression in the same direction within the same biological context.

Therefore, *convergent* does not mean that all 11 models show the same change.

## Convergence is context-specific

A convergence record is defined within a specific:

```text
tissue × developmental stage × cell type
```

context.

The same gene may therefore be convergent in one context but not another.

## Statistical significance does not imply large effect size

The convergence analysis uses:

```text
adjusted p-value < 0.05
```

without an additional absolute log2 fold-change threshold.

Effect sizes should therefore be considered when interpreting individual genes.

## SFARI enrichment does not prove causality

The enrichment demonstrates that human ASD-associated genes occur more frequently than expected within the defined DEG-derived background.

It does not establish that the convergent genes are causal drivers of ASD pathology.

## BrainSpan is developmental context, not ASD tissue

BrainSpan represents normal human brain development.

The BrainSpan analysis therefore asks how the human orthologs of mouse-convergent ASD-associated genes behave during normal cortical development.

It does not directly measure ASD-associated dysregulation in human patients.

## BrainSpan UP/DOWN trajectory differences were not significant

The observed difference between the developmental trajectories of the mouse-UP and mouse-DOWN groups did not reach statistical significance:

```text
Wilcoxon p = 0.1663
```

The result should therefore be presented as an observed developmental trend rather than demonstrated human developmental convergence.

## Mouse-to-human translation is indirect

The human analysis does not directly replicate the mouse perturbation experiment in human tissue.

Instead, it connects:

```text
mouse transcriptional convergence
        ↓
human orthologs
        ↓
human ASD-gene annotation
        ↓
normal human cortical developmental expression
```

This is a translational framework rather than a direct cross-species disease replication.

---

# 22. Main Conclusion

This project provides a reproducible computational framework for connecting genetically heterogeneous ASD mouse models with human ASD genetics and human cortical development.

The primary observation is that:

> **Genetically diverse ASD mouse models show convergent transcriptional effects in specific developmental and cellular contexts.**

The convergence signal is supported across multiple independent ASD models, with some genes showing concordant changes in up to **9 of the 11 models**.

The convergent mouse genes are strongly enriched for human ASD-associated genes, including a pronounced enrichment of **SFARI Category 1** genes.

The **P4 developmental stage** provides a particularly informative context in which convergent ASD-associated genes can be examined at the cellular level and subsequently placed into the context of normal human cortical development using BrainSpan.

The human BrainSpan analysis does not establish human ASD dysregulation or statistically significant developmental convergence. Instead, it provides a developmental framework for understanding when and how the corresponding human ASD-associated genes are normally expressed in the cortex.

Overall, the project connects:

```text
ASD genetic heterogeneity
        ↓
cross-model transcriptional convergence
        ↓
human ASD genetic relevance
        ↓
cellular developmental context
        ↓
human cortical developmental trajectories
```

and demonstrates how publicly available single-nucleus, genetic annotation, orthology, and developmental transcriptomic datasets can be integrated into a biologically interpretable mouse-to-human analysis.
