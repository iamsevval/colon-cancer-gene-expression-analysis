
# ====================================
# KISI 2 - GEN ANOTASYONU
# Platform: GPL13667
# ====================================

library(AnnotationDbi)
library(hgu219.db)
library(dplyr)

# Çalışma klasörünü kontrol et
getwd()

# U219 platformundaki prob isimlerini al
probe_ids <- keys(
  hgu219.db,
  keytype = "PROBEID"
)

# Prob-gen bilgilerini getir
annotation <- AnnotationDbi::select(
  hgu219.db,
  keys = probe_ids,
  columns = c("SYMBOL", "GENENAME", "ENTREZID"),
  keytype = "PROBEID"
)

# İlk satırları incele
head(annotation)

# Kaç prob bulundu?
nrow(annotation)

# Anotasyonu kaydet
write.csv(
  annotation,
  "data/processed/GPL13667_annotation_full.csv",
  row.names = FALSE
)

# Tek bir gene açık şekilde eşleşen probları ayır
annotation_unique <- annotation %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  group_by(PROBEID) %>%
  filter(n_distinct(SYMBOL) == 1) %>%
  slice(1) %>%
  ungroup() %>%
  distinct(PROBEID, .keep_all = TRUE)

# Temiz anotasyonu kaydet
write.csv(
  annotation_unique,
  "data/processed/GPL13667_annotation_unique.csv",
  row.names = FALSE
)

cat("Gen anotasyonu tamamlandi!\n")
