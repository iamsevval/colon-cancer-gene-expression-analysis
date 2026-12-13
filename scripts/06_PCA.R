
# ==========================================
# 06 - PCA ANALYSIS
# Colon Cancer Microarray Project
# ==========================================

# 1. Verileri oku
expr <- read.csv(
  "data/processed/expression_matrix_selected_full.csv",
  check.names = FALSE
)

samples <- read.csv(
  "data/processed/sample_information_selected_full.csv"
)

# 2. Örnekleri eşleştir
sample_ids <- colnames(expr)[-1]

samples <- samples[
  match(sample_ids, samples$sample_id),
]

stopifnot(all(samples$sample_id == sample_ids))

# 3. Expression matrix oluştur
expr_mat <- as.matrix(
  expr[, sample_ids, drop = FALSE]
)

storage.mode(expr_mat) <- "numeric"

# 4. PCA için transpozisyon
# Satırlar örnekleri, sütunlar probe'ları temsil eder.
pca_input <- t(expr_mat)

# 5. Varyansı sıfır olan probe'ları çıkar
variable_probes <- apply(
  pca_input,
  2,
  var,
  na.rm = TRUE
) > 0

pca_input <- pca_input[
  ,
  variable_probes,
  drop = FALSE
]

# 6. PCA uygula
pca_result <- prcomp(
  pca_input,
  center = TRUE,
  scale. = FALSE
)

# 7. Açıklanan varyans
variance <- (pca_result$sdev^2) /
  sum(pca_result$sdev^2) * 100

# 8. PCA sonuç tablosu
pca_df <- data.frame(
  sample_id = sample_ids,
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  group = samples$group
)

# 9. Grafik klasörü
dir.create(
  "results/plots",
  recursive = TRUE,
  showWarnings = FALSE
)

# 10. PCA grafiği
group_colors <- c(
  "Healthy" = "skyblue",
  "Tumor" = "salmon"
)

png(
  "results/plots/PCA.png",
  width = 1800,
  height = 1400,
  res = 180
)

plot(
  pca_df$PC1,
  pca_df$PC2,
  col = group_colors[pca_df$group],
  pch = 19,
  cex = 1.2,
  xlab = paste0(
    "PC1 (",
    round(variance[1], 2),
    "%)"
  ),
  ylab = paste0(
    "PC2 (",
    round(variance[2], 2),
    "%)"
  ),
  main = "PCA: Healthy vs Tumor"
)

legend(
  "topright",
  legend = names(group_colors),
  col = group_colors,
  pch = 19,
  bty = "n"
)

dev.off()

# 11. Sonuçları kaydet
write.csv(
  pca_df,
  "results/tables/PCA_coordinates.csv",
  row.names = FALSE
)

cat("PCA analizi tamamlandı.\n")
cat("PC1 açıklanan varyans:", round(variance[1], 2), "%\n")
cat("PC2 açıklanan varyans:", round(variance[2], 2), "%\n")
