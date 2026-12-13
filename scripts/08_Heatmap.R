
# ==========================================
# 08 - HEATMAP
# Colon Cancer Gene Expression Analysis
# ==========================================

library(pheatmap)
library(dplyr)

# Klasorleri olustur
dir.create(
  "results/plots",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Limma sonuclarini kullan
res <- read.csv(
  "results/tables/limma_all_results.csv",
  check.names = FALSE
)

# 2. En iyi probu her gen icin sec
gene_results <- res %>%
  filter(
    !is.na(SYMBOL),
    SYMBOL != "",
    !is.na(adj.P.Val),
    adj.P.Val < 0.05,
    abs(logFC) >= 1
  ) %>%
  group_by(SYMBOL) %>%
  arrange(adj.P.Val, desc(abs(logFC))) %>%
  slice(1) %>%
  ungroup() %>%
  arrange(adj.P.Val)

cat(
  "Benzersiz anlamli gen sayisi:",
  nrow(gene_results),
  "\n"
)

# 3. En anlamli 50 geni sec
top_heatmap <- gene_results %>%
  slice_head(n = 50)

if (nrow(top_heatmap) < 2) {
  stop("Heatmap icin en az iki benzersiz gen gerekli.")
}

# 4. Ekspresyon matrisini oku
expr_df <- read.csv(
  "data/processed/expression_matrix_selected_full.csv",
  check.names = FALSE
)

# Probe ID sutununu bul
possible_id_cols <- c("ID_REF", "probe_id", "PROBEID")

probe_col <- intersect(
  possible_id_cols,
  colnames(expr_df)
)[1]

if (is.na(probe_col)) {
  stop("Ekspresyon matrisinde probe ID sutunu bulunamadi.")
}

probe_ids <- as.character(expr_df[[probe_col]])

expr_df[[probe_col]] <- NULL

expr <- as.matrix(expr_df)

storage.mode(expr) <- "numeric"

rownames(expr) <- probe_ids

# 5. Sample bilgilerini oku
meta <- read.csv(
  "data/processed/sample_information_selected_full.csv",
  stringsAsFactors = FALSE
)

# Ornekleri ekspresyon matrisiyle eslestir
meta <- meta[
  match(colnames(expr), meta$sample_id),
  ,
  drop = FALSE
]

stopifnot(!anyNA(meta$sample_id))

# Healthy ve Tumor gruplarini al
keep <- meta$group %in% c("Healthy", "Tumor")

expr_main <- expr[, keep, drop = FALSE]
meta_main <- meta[keep, , drop = FALSE]

# Grup siralamasi
ord <- order(meta_main$group)

expr_main <- expr_main[, ord, drop = FALSE]
meta_main <- meta_main[ord, , drop = FALSE]

# 6. Secilen problarin ekspresyon degerlerini al
available <- top_heatmap$PROBEID %in% rownames(expr_main)

if (any(!available)) {
  warning(
    sum(!available),
    " prob ekspresyon matrisinde bulunamadi."
  )
}

top_heatmap <- top_heatmap[available, ]

if (nrow(top_heatmap) < 2) {
  stop("Heatmap icin yeterli prob bulunamadi.")
}

heat_data <- expr_main[
  top_heatmap$PROBEID,
  ,
  drop = FALSE
]

# Gen sembollerini satir isimleri yap
rownames(heat_data) <- top_heatmap$SYMBOL

# 7. Ornek anotasyonu
sample_annotation <- data.frame(
  Group = factor(
    meta_main$group,
    levels = c("Healthy", "Tumor")
  )
)

rownames(sample_annotation) <- meta_main$sample_id

# 8. Heatmap olustur
pheatmap(
  heat_data,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = sample_annotation,
  show_colnames = FALSE,
  fontsize_row = 7,
  border_color = NA,
  main = "Top 50 Differentially Expressed Genes",
  filename = "results/plots/heatmap.png",
  width = 14,
  height = 10
)

# 9. Secilen genleri kaydet
write.csv(
  top_heatmap,
  "results/tables/heatmap_top50_genes.csv",
  row.names = FALSE
)

cat("Heatmap basariyla kaydedildi.\n")
cat("Heatmap gen sayisi:", nrow(heat_data), "\n")
cat("Ornek sayisi:", ncol(heat_data), "\n")
