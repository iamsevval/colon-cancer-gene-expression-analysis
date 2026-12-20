COLON CANCER MICROARRAY ANALYSIS

Dataset: GSE44076
Platform: GPL13667 - Affymetrix Human Genome U219
Comparison: Tumor - Healthy

Sample groups:
Healthy: 50
Tumor: 98
Adjacent normal tissue: excluded from the main comparison

Analysis:
RMA normalized log2 expression values were used.
Limma differential expression analysis was performed.
Multiple testing correction: Benjamini-Hochberg.
Significance criteria: adjusted p-value < 0.05 and |logFC| >= 1.

Results:
Total probes: 49386
Matched annotation probes: 46228
Unmatched annotation probes: 3158
Annotation coverage: 93.61%
Significant probes (FDR < 0.05): 34780
Significant probes (FDR < 0.05 and |logFC| >= 1): 5323

Note:
Top 10 unique genes are selected using the best-ranked probe
for each gene symbol. They are not gene-level aggregated results.
Unmatched probes were retained in the analysis.

Main analysis script: scripts/geo_limma/02_limma_analizi.R
