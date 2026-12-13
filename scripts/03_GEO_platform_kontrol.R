
# =====================================
# RESMI GEO PLATFORM KONTROLU
# =====================================

library(GEOquery)

# GEO platformunu indir
gpl <- getGEO("GPL13667")

# Platform tablosunu al
gpl_table <- Table(gpl)

# Tablo boyutu
dim(gpl_table)

# Sütun isimleri
names(gpl_table)

# Prob kimliklerini al
geo_probe_ids <- unique(
  as.character(gpl_table$ID)
)

# Kendi anotasyonumuz
annotation <- read.csv(
  "data/processed/GPL13667_annotation_unique.csv"
)

our_probe_ids <- unique(
  as.character(annotation$PROBEID)
)

# Eşleşen probları hesapla
matched <- sum(
  our_probe_ids %in% geo_probe_ids
)

unmatched <- sum(
  !our_probe_ids %in% geo_probe_ids
)

cat("GEO platform prob sayisi:", length(geo_probe_ids), "\n")
cat("Bizim anotasyon prob sayisi:", length(our_probe_ids), "\n")
cat("Eslesen prob sayisi:", matched, "\n")
cat("Eslesmeyen prob sayisi:", unmatched, "\n")

# Resmi platform anotasyonunu kaydet
write.csv(
  gpl_table,
  "data/processed/GPL13667_official_annotation.csv",
  row.names = FALSE
)