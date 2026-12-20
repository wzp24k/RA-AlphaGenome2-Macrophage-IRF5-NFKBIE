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
region <- GRanges("6", IRanges(44250001, 44315000))
records <- scanTabix(TabixFile(url), param = region)[[1]]
header <- paste(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "variant_id", "variant_id_hg19", "base_pair_location_grch38",
  "hm_coordinate_conversion", "hm_code", "rsid",
  sep = "\t"
)
frame <- fread(text = c(header, records), header = TRUE)
fwrite(
  frame,
  "D:/TT paper/1128SPRA/results/tables/ra_nfkbie_region_gwas.csv"
)
cat("RA NFKBIE region variants", nrow(frame), "\n")
