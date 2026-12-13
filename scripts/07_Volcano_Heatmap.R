
# ==========================================
# 07 - VOLCANO PLOT
# Colon Cancer Gene Expression Analysis
# ==========================================

library(ggplot2)
library(dplyr)
library(ggrepel)

# Klasör kontrolü
dir.create(
  "results/plots",
  recursive = TRUE,
  showWarnings = FALSE
)

# Limma sonuçlarını oku
res <- read.csv(
  "results/tables/limma_all_results.csv",
  check.names = FALSE
)

# Gerekli sütunları kontrol et
required_cols <- c(
  "PROBEID", "logFC", "P.Value",
  "adj.P.Val", "SYMBOL"
)

stopifnot(all(required_cols %in% colnames(res)))

# Anlamlılık sınıflandırması
res <- res %>%
  mutate(
    FDR = adj.P.Val,
    negLogFDR = -log10(pmax(FDR, 1e-300)),
    status = case_when(
      FDR < 0.05 & logFC >= 1 ~ "Upregulated",
      FDR < 0.05 & logFC <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )

# Anlamlı probe sayılarını kontrol et
cat("FDR < 0.05:", sum(res$FDR < 0.05, na.rm = TRUE), "\n")

cat(
  "FDR < 0.05 ve |logFC| >= 1:",
  sum(res$FDR < 0.05 & abs(res$logFC) >= 1, na.rm = TRUE),
  "\n"
)

cat("Upregulated:", sum(res$status == "Upregulated"), "\n")
cat("Downregulated:", sum(res$status == "Downregulated"), "\n")

# Etiketlenecek en anlamlı 12 benzersiz gen
labels <- res %>%
  filter(
    FDR < 0.05,
    !is.na(SYMBOL),
    SYMBOL != ""
  ) %>%
  arrange(FDR) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%
  slice_head(n = 12)

# Volcano Plot
volcano <- ggplot(
  res,
  aes(
    x = logFC,
    y = negLogFDR,
    color = status
  )
) +
  geom_point(
    alpha = 0.65,
    size = 1.5
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_text_repel(
    data = labels,
    aes(label = SYMBOL),
    size = 3,
    max.overlaps = 15
  ) +
  scale_color_manual(
    values = c(
      "Upregulated" = "#D73027",
      "Downregulated" = "#4575B4",
      "Not significant" = "grey75"
    )
  ) +
  labs(
    title = "Volcano Plot - Colon Cancer",
    subtitle = "Tumor vs Healthy",
    x = "log2 Fold Change",
    y = "-log10 Adjusted P-value",
    color = "Gene Regulation"
  ) +
  theme_minimal(base_size = 13)

# Grafiği kaydet
ggsave(
  "results/plots/volcano.png",
  plot = volcano,
  width = 10,
  height = 7,
  dpi = 300
)

cat("Volcano Plot başarıyla kaydedildi.\n")
