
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

### 2. Exploratory Data Analysis

Boxplots were generated to examine gene expression distributions across samples.

### 3. Principal Component Analysis (PCA)

PCA was performed to explore sample-level variation and visualize differences between healthy and tumor groups.

- PC1 explained **35.08%** of the variance.
- PC2 explained **7.80%** of the variance.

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

### 5. Volcano Plot

A volcano plot was generated to visualize the statistical significance and fold changes of differentially expressed probes.

### 6. Heatmap

A heatmap was generated using the top 50 significant genes to visualize expression patterns across 148 samples.

### 7. Top 10 Differentially Expressed Genes

The top 10 genes were selected based on adjusted p-values and fold changes, retaining one representative probe per gene symbol.

| Gene Symbol | logFC | Direction |
|---|---:|---|
| OTOP2 | -4.84 | Downregulated |
| DUSP14 | 2.93 | Upregulated |
| SLC17A4 | -2.99 | Downregulated |
| CA7 | -4.27 | Downregulated |
| PDE6A | -3.38 | Downregulated |
| TEX11 | -3.39 | Downregulated |
| AQP8 | -7.60 | Downregulated |
| UGP2 | -1.90 | Downregulated |
| ABCG2 | -6.44 | Downregulated |
| SLC25A34 | -2.79 | Downregulated |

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

#### Functional Enrichment Analysis

| Category | Enriched Term | FDR |
|---|---|---:|
| Molecular Function | Urate transmembrane transporter activity | 0.0149 |
| Cellular Component | Cell projection membrane | 0.0129 |
| Cellular Component | Brush border membrane | 0.0056 |

No significant Biological Process (GO BP) enrichment terms were observed.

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
