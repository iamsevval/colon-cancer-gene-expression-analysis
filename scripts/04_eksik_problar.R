
# =====================================
# KISI 2 - EKSIK PROB ANALIZI
# =====================================

# Dosyalari oku
annotation <- read.csv(
  "data/processed/GPL13667_annotation_unique.csv",
  stringsAsFactors = FALSE
)

official <- read.csv(
  "data/processed/GPL13667_official_annotation.csv",
  stringsAsFactors = FALSE
)

# Prob kimliklerini al
our_ids <- unique(as.character(annotation$PROBEID))
geo_ids <- unique(as.character(official$ID))

# GEO'da olup bizim anotasyonumuzda olmayanlar
missing_ids <- setdiff(geo_ids, our_ids)

cat("Eksik prob sayisi:", length(missing_ids), "\n")

# Eksik problarin GEO bilgilerini al
missing_probes <- official[
  as.character(official$ID) %in% missing_ids,
]

# İlk 20 eksik probu göster
print(head(missing_probes[, 1:5], 20))

# AFFX kontrol problarini say
cat(
  "AFFX ile baslayan eksik prob:",
  sum(grepl("^AFFX", missing_ids)),
  "\n"
)

# Eksik problari kaydet
write.csv(
  missing_probes,
  "data/processed/GPL13667_missing_probes.csv",
  row.names = FALSE
)

cat("Eksik prob analizi tamamlandi!\n")
