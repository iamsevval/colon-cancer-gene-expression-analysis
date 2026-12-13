
# ============================================================
# 02 - COLON CANCER MICROARRAY ANALYSIS
# Dataset: GSE44076
# Comparison: Tumor vs Healthy
# ============================================================

# 1. Gerekli paketler
if (!requireNamespace("limma", quietly = TRUE)) {
  install.packages("BiocManager")
  BiocManager::install("limma")
}

if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}

library(limma)
library(pheatmap)

# 2. Klasörleri oluştur
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/plots", recursive = TRUE, showWarnings = FALSE)

# 3. Verileri oku
expr_check <- read.csv(
  "data/raw/GSE44076_expression_full.csv",
  check.names = FALSE
)

sample_information <- read.csv(
  "data/processed/sample_information.csv",
  stringsAsFactors = FALSE
)

annotation <- read.csv(
  "data/raw/GPL13667_annotation_unique.csv",
  stringsAsFactors = FALSE
)

# 4. Healthy ve Tumor örneklerini seç
keep_samples <- sample_information$group %in% c("Healthy", "Tumor")

sample_info_selected <- sample_information[keep_samples, ]

selected_sample_ids <- sample_info_selected$sample_id

expr_selected <- expr_check[
  ,
  c("ID_REF", selected_sample_ids)
]

# 5. Kontroller
stopifnot(nrow(expr_selected) == 49386)
stopifnot(ncol(expr_selected) == 149)
stopifnot(all(sample_info_selected$sample_id == colnames(expr_selected)[-1]))

print(dim(expr_selected))
print(table(sample_info_selected$group))
print(sum(is.na(expr_selected)))


# ============================================================
# 6. LIMMA DIFFERENTIAL EXPRESSION ANALYSIS
# ============================================================

# Expression matrisini olustur
expression_matrix <- as.matrix(expr_selected[, -1])
rownames(expression_matrix) <- expr_selected$ID_REF

# Grup bilgisi
group <- factor(
  sample_info_selected$group,
  levels = c("Healthy", "Tumor")
)

# Tasarim matrisi
design <- model.matrix(~ 0 + group)
colnames(design) <- c("Healthy", "Tumor")

# Tumor - Healthy karsilastirmasi
contrast_matrix <- makeContrasts(
  Tumor - Healthy,
  levels = design
)

# Limma analizi
fit <- lmFit(expression_matrix, design)
fit_contrasts <- contrasts.fit(fit, contrast_matrix)
fit_contrasts <- eBayes(fit_contrasts)

# Tum probe sonuclari
results <- topTable(
  fit_contrasts,
  coef = 1,
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

# Probe ID bilgisini ekle
results_annotated <- data.frame(
  PROBEID = rownames(results),
  results,
  stringsAsFactors = FALSE
)

# Tum sonuclari kaydet
write.csv(
  results_annotated,
  "results/tables/limma_all_results.csv",
  row.names = FALSE
)

# Anlamli sonuclari sec
significant_results <- results_annotated[
  results_annotated$adj.P.Val < 0.05 &
    abs(results_annotated$logFC) >= 1,
]

# Anlamli sonuclari kaydet
write.csv(
  significant_results,
  "results/tables/limma_significant_results.csv",
  row.names = FALSE
)

# Kontrol
print(dim(results))
print(sum(results$adj.P.Val < 0.05))
print(dim(significant_results))


# ============================================================
# 7. PROBE ANNOTATION
# ============================================================

# Probe ID'lerini anotasyon dosyasiyla eslestir
annotation_index <- match(
  results_annotated$PROBEID,
  annotation$PROBEID
)

# Gen bilgilerini ekle
results_annotated$SYMBOL <- annotation$SYMBOL[annotation_index]
results_annotated$GENENAME <- annotation$GENENAME[annotation_index]
results_annotated$ENTREZID <- annotation$ENTREZID[annotation_index]

# Anlamli sonuclari anotasyonlu tablodan yeniden olustur
significant_results <- results_annotated[
  results_annotated$adj.P.Val < 0.05 &
    abs(results_annotated$logFC) >= 1,
]

# Tablolari yeniden kaydet
write.csv(
  results_annotated,
  "results/tables/limma_all_results.csv",
  row.names = FALSE
)

write.csv(
  significant_results,
  "results/tables/limma_significant_results.csv",
  row.names = FALSE
)

# Anotasyon kalite kontrolu
annotation_summary <- data.frame(
  Total_Probes = nrow(results_annotated),
  Matched_Probes = sum(!is.na(results_annotated$SYMBOL)),
  Unmatched_Probes = sum(is.na(results_annotated$SYMBOL)),
  Match_Percentage = round(
    mean(!is.na(results_annotated$SYMBOL)) * 100,
    2
  )
)

write.csv(
  annotation_summary,
  "results/tables/annotation_quality.csv",
  row.names = FALSE
)

print(annotation_summary)


# ============================================================
# 8. TOP 10 UNIQUE GENES
# ============================================================

# Gecerli gen sembollerini sec
unique_genes <- significant_results[
  !is.na(significant_results$SYMBOL) &
    significant_results$SYMBOL != "",
]

# En dusuk duzeltilmis p-degerine gore sirala
unique_genes <- unique_genes[
  order(unique_genes$adj.P.Val),
]

# Ayni gen sembolunu bir kez tut
unique_genes <- unique_genes[
  !duplicated(unique_genes$SYMBOL),
]

# Ilk 10 geni al
top10_unique_genes <- head(unique_genes, 10)

# Kaydet
write.csv(
  top10_unique_genes,
  "results/tables/top10_unique_genes.csv",
  row.names = FALSE
)

# Sonuclari goster
print(
  top10_unique_genes[
    ,
    c("PROBEID", "SYMBOL", "logFC", "P.Value", "adj.P.Val")
  ]
)


# ============================================================
# 9. ANALYSIS SUMMARY TABLES
# ============================================================

# Grup sayilari
group_counts <- as.data.frame(table(group))
colnames(group_counts) <- c("Group", "Sample_Count")

write.csv(
  group_counts,
  "results/tables/sample_group_counts.csv",
  row.names = FALSE
)

# Analiz ozeti
analysis_summary <- data.frame(
  Total_Probes = nrow(results),
  Total_Samples = ncol(expression_matrix),
  Healthy_Samples = sum(group == "Healthy"),
  Tumor_Samples = sum(group == "Tumor"),
  Significant_Probes_FDR_005 = sum(results$adj.P.Val < 0.05),
  Significant_Probes_FDR_005_LogFC_1 = nrow(significant_results)
)

write.csv(
  analysis_summary,
  "results/tables/analysis_summary.csv",
  row.names = FALSE
)

print(group_counts)
print(analysis_summary)


# ============================================================
# 10. VOLCANO PLOT
# ============================================================

volcano_group <- ifelse(
  results$adj.P.Val < 0.05 & results$logFC >= 1,
  "Upregulated",
  ifelse(
    results$adj.P.Val < 0.05 & results$logFC <= -1,
    "Downregulated",
    "Not significant"
  )
)

png("results/plots/volcano_plot.png",
    width = 1600, height = 1200, res = 180)

plot(
  results$logFC,
  -log10(results$adj.P.Val),
  col = ifelse(
    volcano_group == "Upregulated", "red",
    ifelse(volcano_group == "Downregulated", "blue", "grey")
  ),
  pch = 20,
  cex = 0.5,
  xlab = "Log2 Fold Change (Tumor - Healthy)",
  ylab = "-Log10 Adjusted P-value",
  main = "Volcano Plot: Tumor vs Healthy"
)

abline(v = c(-1, 1), lty = 2)
abline(h = -log10(0.05), lty = 2)

legend(
  "topright",
  legend = c("Upregulated", "Downregulated", "Not significant"),
  col = c("red", "blue", "grey"),
  pch = 20
)

dev.off()


# ============================================================
# 11. HEATMAP - TOP 50 PROBES
# ============================================================

top50_probes <- results[
  order(results$adj.P.Val),
][1:50, ]

heatmap_matrix <- expression_matrix[
  rownames(top50_probes),
]

heatmap_matrix_scaled <- t(scale(t(heatmap_matrix)))

annotation_col <- data.frame(Group = group)
rownames(annotation_col) <- colnames(heatmap_matrix_scaled)

pheatmap(
  heatmap_matrix_scaled,
  annotation_col = annotation_col,
  show_rownames = FALSE,
  show_colnames = FALSE,
  clustering_method = "complete",
  filename = "results/plots/heatmap_top50.png",
  width = 12,
  height = 10,
  main = "Top 50 Differentially Expressed Probes"
)


# ============================================================
# 12. PCA ANALYSIS
# ============================================================

pca_result <- prcomp(
  t(expression_matrix),
  scale. = FALSE
)

pca_data <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Group = group
)

pc_variance <- round(
  100 * summary(pca_result)$importance[2, 1:2],
  2
)

png(
  "results/plots/pca_plot.png",
  width = 1600,
  height = 1200,
  res = 180
)

plot(
  pca_data$PC1,
  pca_data$PC2,
  col = ifelse(pca_data$Group == "Healthy", "blue", "red"),
  pch = 19,
  xlab = paste0("PC1 (", pc_variance[1], "%)"),
  ylab = paste0("PC2 (", pc_variance[2], "%)"),
  main = "PCA: Tumor vs Healthy"
)

legend(
  "topright",
  legend = c("Healthy", "Tumor"),
  col = c("blue", "red"),
  pch = 19
)

dev.off()


# ============================================================
# 13. SAVE ANALYSIS OBJECTS
# ============================================================

saveRDS(
  list(
    expression_matrix = expression_matrix,
    sample_information = sample_info_selected,
    group = group,
    design = design,
    contrast_matrix = contrast_matrix,
    results = results_annotated,
    significant_results = significant_results,
    top10_unique_genes = top10_unique_genes,
    pca_result = pca_result
  ),
  "results/colon_cancer_analysis_objects.rds"
)


# ============================================================
# 14. SAVE R SESSION INFORMATION
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  "results/R_session_info.txt"
)


# ============================================================
# 15. FINAL QUALITY CONTROL
# ============================================================

cat("\nANALYSIS COMPLETED SUCCESSFULLY\n")

cat("Total probes:", nrow(expression_matrix), "\n")
cat("Total samples:", ncol(expression_matrix), "\n")
cat("Healthy samples:", sum(group == "Healthy"), "\n")
cat("Tumor samples:", sum(group == "Tumor"), "\n")
cat("Significant probes:", sum(results$adj.P.Val < 0.05), "\n")
cat("Significant probes with |logFC| >= 1:",
    nrow(significant_results), "\n")

cat("Top 10 unique genes:\n")
print(top10_unique_genes$SYMBOL)

cat("\nAll result files have been saved.\n")



