
# ==========================================
# GSE44076 - VERI INDIRME VE HAZIRLAMA
# KISI 1
# ==========================================

# 1. Klasorleri olustur
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# 2. GEO Series Matrix dosyasinin adresi
geo_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE44nnn/GSE44076/matrix/",
  "GSE44076_series_matrix.txt.gz"
)

geo_file <- "data/raw/GSE44076_series_matrix_full.txt.gz"

# 3. Dosya yoksa indir
if (!file.exists(geo_file)) {
  download.file(
    geo_url,
    destfile = geo_file,
    mode = "wb",
    method = "libcurl"
  )
}

# 4. Indirilen dosyanin kontrolu
stopifnot(file.exists(geo_file))
stopifnot(file.info(geo_file)$size > 1000000)

# 5. GEO dosyasini oku
geo_lines <- readLines(gzfile(geo_file), warn = FALSE)

# Dosyanin tamamlandigini kontrol et
stopifnot(any(grepl("!series_matrix_table_end", geo_lines)))

# 6. Expression tablosunu ayikla
table_start <- grep("series_matrix_table_begin", geo_lines)[1]
table_end <- grep("series_matrix_table_end", geo_lines)[1]

expression_data <- read.delim(
  text = paste(
    geo_lines[(table_start + 1):(table_end - 1)],
    collapse = "\n"
  ),
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "\""
)

# 7. Expression verisini kaydet
write.csv(
  expression_data,
  "data/raw/GSE44076_expression_full.csv",
  row.names = FALSE
)

# 8. Kontrol
print(dim(expression_data))
print(sum(is.na(expression_data)))

# ==========================================
# ISLEM TAMAMLANDI
# ==========================================
