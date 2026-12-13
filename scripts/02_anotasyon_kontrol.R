
# =====================================
# KISI 2 - ANOTASYON KONTROLU
# =====================================

library(dplyr)

# Anotasyon dosyalarını oku
annotation_full <- read.csv(
  "data/processed/GPL13667_annotation_full.csv"
)

annotation_unique <- read.csv(
  "data/processed/GPL13667_annotation_unique.csv"
)

# Dosya boyutları
cat("Full annotation boyutu:\n")
print(dim(annotation_full))

cat("Unique annotation boyutu:\n")
print(dim(annotation_unique))

# Benzersiz gen sayısı
cat(
  "Benzersiz gen sayisi:",
  length(unique(annotation_unique$SYMBOL)),
  "\n"
)

# Tekrar eden prob kontrolü
cat(
  "Tekrar eden prob:",
  sum(duplicated(annotation_unique$PROBEID)),
  "\n"
)

# Eksik gen sembolü kontrolü
cat(
  "Eksik gen sembolu:",
  sum(is.na(annotation_unique$SYMBOL)),
  "\n"
)

# İlk 10 sonucu göster
head(annotation_unique, 10)
