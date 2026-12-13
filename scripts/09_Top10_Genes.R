
# ==========================================
# 09 - TOP 10 DIFFERENTIALLY EXPRESSED GENES
# Colon Cancer Gene Expression Analysis
# ==========================================

library(dplyr)

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

res <- read.csv(
  "results/tables/limma_all_results.csv",
  check.names = FALSE
)

top10 <- res %>%
  filter(
    !is.na(SYMBOL),
    SYMBOL != "",
    !is.na(adj.P.Val),
    adj.P.Val < 0.05,
    abs(logFC) >= 1
  ) %>%
  group_by(SYMBOL) %>%
  arrange(adj.P.Val, desc(abs(logFC)), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 10) %>%
  mutate(
    Direction = ifelse(logFC > 0, "Upregulated", "Downregulated")
  ) %>%
  select(
    SYMBOL,
    GENENAME,
    logFC,
    adj.P.Val,
    Direction,
    PROBEID
  )

print(top10)

write.csv(
  top10,
  "results/tables/top10_genes.csv",
  row.names = FALSE
)

cat("\nTop 10 gen listesi basariyla kaydedildi.\n")
