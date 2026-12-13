
# ==========================================
# 01 - BOX PLOT
# Colon Cancer Microarray Analysis
# ==========================================

# 1. Örnek bilgilerini ifade matrisiyle eşleştir
sample_ids <- colnames(expr)[-1]

samples <- samples[
  match(sample_ids, samples$sample_id),
]

# Eşleşme kontrolü
stopifnot(!any(is.na(samples$sample_id)))
stopifnot(all(samples$sample_id == sample_ids))

# 2. Grup sayılarını kontrol et
print(table(samples$group))

# 3. İfade matrisini hazırla
expr_mat <- as.matrix(expr[, sample_ids, drop = FALSE])

storage.mode(expr_mat) <- "numeric"

# 4. Eksik değer kontrolü
cat("NA sayısı:", sum(is.na(expr_mat)), "\n")

# 5. Grafik klasörünü oluştur
dir.create(
  "results/plots",
  recursive = TRUE,
  showWarnings = FALSE
)

# 6. Grup renklerini belirle
group_colors <- ifelse(
  samples$group == "Healthy",
  "skyblue",
  "salmon"
)

# 7. PNG olarak kaydet
png(
  "results/plots/01_Boxplot.png",
  width = 2400,
  height = 1400,
  res = 180
)

par(mar = c(10, 5, 4, 2))

boxplot(
  expr_mat,
  outline = FALSE,
  col = group_colors,
  border = "gray30",
  las = 2,
  cex.axis = 0.4,
  ylab = "Log2 gene expression",
  xlab = "Samples",
  main = "Gene Expression Distribution: Healthy vs Tumor"
)

legend(
  "topright",
  legend = c("Healthy", "Tumor"),
  fill = c("skyblue", "salmon"),
  bty = "n"
)

dev.off()

cat("Boxplot başarıyla kaydedildi.\n")
