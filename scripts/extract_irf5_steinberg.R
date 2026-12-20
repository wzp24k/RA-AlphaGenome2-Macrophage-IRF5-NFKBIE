suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

url <- "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000028/QTD000519/QTD000519.all.tsv.gz"
tabix <- TabixFile(url)
cat("HEADER\n")
print(headerTabix(tabix))

region <- GRanges("7", IRanges(128900001, 129020000))
records <- scanTabix(tabix, param = region)[[1]]
frame <- fread(text = records, header = FALSE)
cat("DIM", dim(frame), "\n")

irf5 <- frame[frame$V1 == "ENSG00000128604", ]
cat("IRF5 ROWS", nrow(irf5), "\n")
print(head(irf5, 10))
dir.create("D:/TT paper/1128SPRA/results/tables", recursive = TRUE, showWarnings = FALSE)
fwrite(
  irf5,
  "D:/TT paper/1128SPRA/results/tables/ra_irf5_steinberg_synovial_eqtl_raw.csv"
)
