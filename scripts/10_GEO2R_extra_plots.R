# ==========================================
# 10 - EXTRA GEO2R PLOTS
# Expression Density, MA Plot, Venn Diagram,
# Adjusted P-value Histogram, Q-Q Plot, Mean-Variance Trend
# ==========================================

library(limma)

dir.create("results/plots", recursive = TRUE, showWarnings = FALSE)

# 1. Verileri oku
expr_df <- read.csv("data/processed/expression_matrix_selected_full.csv", check.names = FALSE)
samples <- read.csv("data/processed/sample_information_selected_full.csv", stringsAsFactors = FALSE)
res <- read.csv("results/tables/limma_all_results.csv", check.names = FALSE)

rownames(expr_df) <- expr_df[, 1]
expr_mat <- as.matrix(expr_df[, -1, drop = FALSE])
storage.mode(expr_mat) <- "numeric"

samples <- samples[match(colnames(expr_mat), samples$sample_id), ]
stopifnot(all(colnames(expr_mat) == samples$sample_id))

# ------------------------------------------
# 1. Expression Density Plot
# ------------------------------------------
png("results/plots/expression_density.png", width = 1800, height = 1400, res = 220)
cols <- ifelse(samples$group == "Tumor", "#2A9D8F", "#7B68EE")
plotDensities(
  expr_mat,
  group = samples$group,
  col = c("#7B68EE", "#2A9D8F"),
  legend = "topright",
  main = "GSE44076: Expression Density"
)
dev.off()

# ------------------------------------------
# 2. MA Plot
# ------------------------------------------
png("results/plots/ma_plot.png", width = 1800, height = 1400, res = 220)
sig_up <- res$adj.P.Val < 0.05 & res$logFC >= 1
sig_down <- res$adj.P.Val < 0.05 & res$logFC <= -1
pt_col <- ifelse(sig_up, "#E63946", ifelse(sig_down, "#1D8FE1", "black"))

plot(
  res$AveExpr,
  res$logFC,
  pch = 16,
  cex = 0.45,
  col = pt_col,
  xlab = "log2(expression)",
  ylab = "log2(fold change)",
  main = "GSE44076: Tumor vs Healthy (MA Plot)"
)
abline(h = 0, col = "gray40", lty = 2)
legend(
  "bottomleft",
  legend = c("Not significant", "Down (adj.P < 0.05, logFC <= -1)", "Up (adj.P < 0.05, logFC >= 1)"),
  col = c("black", "#1D8FE1", "#E63946"),
  pch = 16,
  cex = 0.85
)
dev.off()

# ------------------------------------------
# 3. Venn Diagram (Significant Probes)
# ------------------------------------------
png("results/plots/venn_diagram.png", width = 1600, height = 1200, res = 220)
sig_vec <- as.integer(res$adj.P.Val < 0.05 & abs(res$logFC) >= 1)
venn_mat <- matrix(sig_vec, ncol = 1)
colnames(venn_mat) <- "Tumor vs Healthy\n(adj.P < 0.05, |logFC| >= 1)"
vennDiagram(venn_mat, circle.col = "#2A9D8F", main = "GSE44076: Significant Probes")
dev.off()

# ------------------------------------------
# 4. Adjusted P-value Histogram
# ------------------------------------------
png("results/plots/padj_histogram.png", width = 1800, height = 1400, res = 220)
hist(
  res$adj.P.Val,
  breaks = 20,
  col = "gray80",
  border = "white",
  xlab = "Padj",
  ylab = "Number of probes",
  main = "GSE44076: Adjusted P-value Counts"
)
dev.off()

# ------------------------------------------
# 5. Q-Q Plot (Moderated t statistic)
# ------------------------------------------
png("results/plots/qq_plot.png", width = 1600, height = 1400, res = 220)
qqnorm(
  res$t,
  pch = 1,
  cex = 0.6,
  xlab = "Theoretical Quantiles",
  ylab = "Sample Quantiles",
  main = "GSE44076: Moderated t statistic (Q-Q Plot)"
)
qqline(res$t, col = "#E63946", lwd = 1.5)
dev.off()

# ------------------------------------------
# 6. Mean-Variance Trend
# ------------------------------------------
group_factor <- factor(samples$group, levels = c("Healthy", "Tumor"))
design <- model.matrix(~ 0 + group_factor)
colnames(design) <- c("Healthy", "Tumor")
fit <- lmFit(expr_mat, design)

png("results/plots/mean_variance_trend.png", width = 1800, height = 1400, res = 220)
plotSA(fit, main = "GSE44076: Mean-variance trend")
dev.off()

cat("All 6 extra GEO2R plots generated successfully!\n")

# ------------------------------------------
# 7. UMAP Plot
# ------------------------------------------
if (requireNamespace("uwot", quietly = TRUE)) {
  library(uwot)
  library(ggplot2)
  set.seed(42)
  var_probes <- apply(expr_mat, 1, var, na.rm = TRUE) > 0
  umap_input <- t(expr_mat[var_probes, , drop = FALSE])
  umap_coords <- umap(umap_input, n_neighbors = 15)
  umap_df <- data.frame(
    UMAP1 = umap_coords[, 1],
    UMAP2 = umap_coords[, 2],
    Group = samples$group
  )
  p_umap <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Group)) +
    geom_point(size = 3, alpha = 0.85) +
    scale_color_manual(values = c("Healthy" = "#7B68EE", "Tumor" = "#2A9D8F")) +
    labs(
      title = "GSE44076: UMAP (n_neighbors = 15)",
      x = "UMAP1",
      y = "UMAP2",
      color = "Group"
    ) +
    theme_minimal(base_size = 13)
  ggsave("results/plots/umap_plot.png", plot = p_umap, width = 8, height = 6, dpi = 300)
  cat("UMAP plot generated successfully!\n")
}
