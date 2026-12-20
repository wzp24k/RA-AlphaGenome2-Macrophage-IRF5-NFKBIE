suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

url <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/",
  "GCST90132001-GCST90133000/GCST90132222/harmonised/",
  "GCST90132222.h.tsv.gz"
)
tabix <- TabixFile(url)
region <- GRanges("7", IRanges(128900001, 129020000))
records <- scanTabix(tabix, param = region)[[1]]
cat("records", length(records), "\n")
frame <- fread(text = records, header = TRUE)
cat("dim", dim(frame), "\n")
print(head(frame))
fwrite(
  frame,
  "D:/TT paper/1128SPRA/results/tables/ra_irf5_region_gwas.csv"
)
