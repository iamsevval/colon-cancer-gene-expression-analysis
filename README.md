
# Colon Cancer Gene Expression Analysis

## Project Overview

This project focuses on identifying differentially expressed genes between healthy and tumor tissue samples using gene expression data from colon cancer patients.

The analysis is performed using R and Bioconductor packages to explore gene expression patterns, identify significant genes, and visualize differences between healthy and tumor samples.

The main objective is to identify potential candidate genes associated with colon cancer and provide a foundation for further biological interpretation.

## Objectives

- Explore and preprocess gene expression data.
- Compare gene expression profiles between healthy and tumor samples.
- Identify differentially expressed genes using the `limma` package.
- Visualize gene expression differences using Boxplots, PCA, Volcano plots, and Heatmaps.
- Identify the top 10 most significant differentially expressed genes.
- Investigate potential protein-protein associations using STRING.
- Perform functional enrichment analysis.

## Dataset

The project uses gene expression data obtained from the NCBI Gene Expression Omnibus (GEO).

| Feature | Description |
|---|---|
| Organism | *Homo sapiens* |
| Platform | GPL13667 |
| Total samples | 148 |
| Healthy samples | 50 |
| Tumor samples | 98 |
| Expression features | 49,386 probes |

## Tools and Technologies

- R
- RStudio / Visual Studio Code
- Bioconductor
- limma
- pheatmap
- dplyr
- ggplot2
- STRING Database

## Project Structure

```text
colon-cancer-gene-expression-analysis/
│
├── data/
│   ├── raw/
│   └── processed/
│
├── scripts/
│   ├── 01_gen_anotasyonu.R
│   ├── 02_anotasyon_kontrol.R
│   ├── 03_GEO_platform_kontrol.R
│   ├── 04_eksik_problar.R
│   ├── 05_boxplot.R
│   ├── 06_PCA.R
│   ├── 07_Volcano_Heatmap.R
│   ├── 08_Heatmap.R
│   ├── 09_Top10_Genes.R
│   ├── 10_GEO2R_extra_plots.R
│   └── geo_limma/
│       ├── 00_proje_kontrol.R
│       ├── 01_veri_indirme.R
│       └── 02_limma_analizi.R
│
├── results/
│   ├── plots/
│   ├── tables/
│   └── string/
│       ├── STRING_enrichment.tsv
│       ├── STRING_Molecular_Function.tsv
│       ├── STRING_Cellular_Component.tsv
│       ├── STRING_network.png
│       └── STRING_interactions.tsv
│
├── report/
│   └── biyolojik_yorum.docx
│
└── README.md
```

## Analysis Workflow

### 1. Data Preparation

Expression data, sample information, and platform annotation files were prepared for downstream analysis.

### 2. Exploratory Data Analysis & Quality Control

- **Boxplot** (`results/plots/boxplot.png`): Generated to examine gene expression distributions and medians across all 148 samples.
- **Expression Density Plot** (`results/plots/expression_density.png`): Visualizes the log2 intensity distribution of each sample to confirm normalization quality and detect potential outliers.
- **Mean-Variance Trend** (`results/plots/mean_variance_trend.png`): Evaluates the relationship between average log2 expression and residual variance (`sqrt(sigma)`) in `limma`.

### 3. Dimensionality Reduction (PCA & UMAP)

- **PCA** (`results/plots/PCA.png`): Performed on all probes with non-zero variance to explore sample-level variation and visualize separation between healthy and tumor groups.
  - PC1 explained **35.08%** of the variance.
  - PC2 explained **7.80%** of the variance.
- **UMAP** (`results/plots/umap_plot.png`): Non-linear dimensionality reduction (`n_neighbors = 15`) confirming clear separation between Healthy and Tumor sample clusters.

### 4. Differential Gene Expression Analysis

Differential expression analysis was performed using the `limma` package.

The significance criteria were:

- Adjusted p-value (FDR) < 0.05
- Absolute log fold change (|logFC|) ≥ 1

Results:

| Metric | Number |
|---|---:|
| Total probes analyzed | 49,386 |
| Significant probes | 5,323 |
| Upregulated probes | 2,826 |
| Downregulated probes | 2,497 |

### 5. Differential Expression & Diagnostic Visualizations

- **Volcano Plot** (`results/plots/volcano.png`): Visualizes statistical significance (`-log10 adj.P.Val`) against `logFC` for all probes.
- **MA Plot** (`results/plots/ma_plot.png`): Displays average log2 expression (`AveExpr`) versus `logFC`, highlighting upregulated and downregulated probes.
- **Venn Diagram** (`results/plots/venn_diagram.png`): Summarizes the number of significant probes (`5,323`) meeting `adj.P.Val < 0.05` and `|logFC| >= 1`.
- **Adjusted P-value Histogram** (`results/plots/padj_histogram.png`): Shows the distribution of Benjamini–Hochberg adjusted p-values across all 49,386 probes.
- **Q-Q Plot** (`results/plots/qq_plot.png`): Compares observed moderated t-statistics against theoretical quantiles to assess global differential expression deviation.

### 6. Heatmap

A heatmap was generated using the top 50 significant genes to visualize expression patterns across 148 samples.

### 7. Top 10 Differentially Expressed Genes

The top 10 genes were selected based on adjusted p-values and fold changes, retaining one representative probe per gene symbol.

| Probe ID | Gene Symbol | Gene Name | logFC | adj.P.Val (FDR) | Direction |
|---|---|---|---:|---:|---|
| `11759464_at` | `OTOP2` | otopetrin 2 | -4.84 | 5.01e-82 | Downregulated |
| `11740032_s_at` | `DUSP14` | dual specificity phosphatase 14 | 2.93 | 6.49e-77 | Upregulated |
| `11750844_a_at` | `SLC17A4` | solute carrier family 17 member 4 | -2.99 | 1.63e-75 | Downregulated |
| `11733581_a_at` | `CA7` | carbonic anhydrase 7 | -4.27 | 7.96e-75 | Downregulated |
| `11731120_at` | `PDE6A` | phosphodiesterase 6A | -3.38 | 6.97e-74 | Downregulated |
| `11734472_a_at` | `TEX11` | testis expressed 11 | -3.39 | 1.27e-73 | Downregulated |
| `11726764_at` | `AQP8` | aquaporin 8 | -7.60 | 3.36e-73 | Downregulated |
| `11715637_a_at` | `UGP2` | UDP-glucose pyrophosphorylase 2 | -1.90 | 5.20e-72 | Downregulated |
| `11724538_a_at` | `ABCG2` | ATP binding cassette subfamily G member 2 (JR blood group) | -6.44 | 1.10e-71 | Downregulated |
| `11754709_x_at` | `SLC25A34` | solute carrier family 25 member 34 | -2.79 | 1.86e-71 | Downregulated |

**Note:** Direction labels assume that the limma contrast is `Tumor - Healthy`. This assumption should be confirmed against the original model design before biological interpretation.

### 8. STRING Protein-Protein Interaction Analysis

STRING analysis was performed using the 10 selected genes to investigate functional associations among their encoded proteins.

The analysis was conducted using *Homo sapiens* as the organism and a medium confidence score threshold of 0.400.

#### Network Statistics

| Metric | Result |
|---|---:|
| Number of nodes | 10 |
| Number of edges | 4 |
| Average node degree | 0.8 |
| Average local clustering coefficient | 0.3 |
| PPI enrichment p-value | 1.35 × 10⁻⁵ |

The network showed significantly more functional associations than expected by chance.

#### Identified Protein Associations

| Protein Pair | Combined Score |
|---|---:|
| ABCG2 – SLC17A4 | 0.583 |
| AQP8 – CA7 | 0.407 |
| AQP8 – OTOP2 | 0.408 |
| CA7 – OTOP2 | 0.668 |

#### Functional Enrichment Analysis (Gene Ontology & COMPARTMENTS)

Gene Ontology (GO) and subcellular localization enrichment analysis was performed in STRING (v12.5) against the whole-genome background (`FDR <= 0.05`, minimum count = 2) using the 10 selected candidate genes:

| Category | Term ID | Enriched Term | Observed / Background | Strength | Signal | FDR | Matching Proteins |
|---|---|---|---:|---:|---:|---:|---|
| GO Molecular Function | `GO:0015143` | Urate transmembrane transporter activity | 2 / 9 | 2.64 | 1.04 | 0.0149 | `SLC17A4`, `ABCG2` |
| GO Cellular Component | `GO:0031526` | Brush border membrane | 3 / 60 | 1.99 | 1.20 | 0.0056 | `AQP8`, `SLC17A4`, `ABCG2` |
| GO Cellular Component | `GO:0031253` | Cell projection membrane | 4 / 363 | 1.34 | 0.84 | 0.0129 | `AQP8`, `PDE6A`, `SLC17A4`, `ABCG2` |
| COMPARTMENTS | `GOCC:0031526` | Brush border membrane | 3 / 37 | 2.20 | 1.56 | 0.0013 | `AQP8`, `SLC17A4`, `ABCG2` |
| COMPARTMENTS | `GOCC:0031253` | Cell projection membrane | 4 / 199 | 1.60 | 1.28 | 0.0017 | `AQP8`, `PDE6A`, `SLC17A4`, `ABCG2` |

- **Interpretation:** The enriched terms highlight **apical/brush border membrane localization** and **transmembrane transport activity** (`AQP8`, `ABCG2`, `SLC17A4`, `PDE6A`), which is consistent with the loss of normal colon epithelial absorptive and barrier functions in colorectal tumor tissue.
- **No Significant Enrichment Observed:** No significant enrichment (`FDR <= 0.05`) was found for **GO Biological Process (BP)**, KEGG, Reactome, or WikiPathways. This reflects the small input list size (10 genes) and does not exclude biological process involvement.

These findings suggest functional associations related to membrane localization and transport activity among some of the selected proteins.

**Note:** STRING associations represent functional links and do not necessarily indicate experimentally confirmed physical interactions.

## Key Findings

- A total of 5,323 probes met the differential expression criteria.
- The top 10 gene list contains nine genes with negative log fold changes and one gene with a positive log fold change.
- PCA, Volcano Plot, and Heatmap visualizations provide complementary views of expression differences between healthy and tumor samples.
- STRING analysis identified four unique protein associations among the 10 selected proteins.
- Functional enrichment analysis highlighted urate transmembrane transporter activity, cell projection membrane, and brush border membrane.

## How to Run the Project

### 1. Clone the Repository

```bash
git clone <YOUR_GITHUB_REPOSITORY_URL>
cd colon-cancer-gene-expression-analysis
```

### 2. Install Required R Packages

```r
install.packages(c("ggplot2", "dplyr", "pheatmap"))
```

Install Bioconductor packages if required:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("limma")
```

### 3. Run the Analysis Scripts

Run the scripts from the project root directory:

```r
source("scripts/05_boxplot.R")
source("scripts/06_PCA.R")
source("scripts/07_Volcano_Heatmap.R")
source("scripts/08_Heatmap.R")
source("scripts/09_Top10_Genes.R")
```

## Future Work

- Biological interpretation of candidate genes.
- Validation of candidate genes using independent datasets.
- Investigation of potential pathways associated with colon cancer.
- Further exploration of the biological roles of the identified genes.

## Disclaimer

This project is intended for educational and research purposes only. The identified genes are candidate findings based on differential expression analysis and should not be interpreted as clinically validated biomarkers or diagnostic indicators.

## Author

Developed as a bioinformatics gene expression analysis project.
