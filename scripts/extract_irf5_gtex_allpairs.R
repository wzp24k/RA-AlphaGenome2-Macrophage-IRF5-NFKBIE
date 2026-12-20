suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

url <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/",
  "GTEx_V8/ge/Whole_Blood.tsv.gz"
)
tabix <- TabixFile(url)
seqnames_available <- headerTabix(tabix)$seqnames
chr_name <- if ("chr7" %in% seqnames_available) "chr7" else "7"
region <- GRanges(chr_name, IRanges(128900001, 129020000))
records <- scanTabix(tabix, param = region)[[1]]
cat("records", length(records), "\n")

header <- paste(
  "variant", "r2", "pvalue", "molecular_trait_object_id",
  "molecular_trait_id", "maf", "gene_id", "median_tpm", "beta", "se",
  "an", "ac", "chromosome", "position", "ref", "alt", "type", "rsid",
  sep = "\t"
)
frame <- fread(text = c(header, records), header = TRUE)
frame <- frame[gene_id == "ENSG00000128604"]
frame <- unique(frame, by = "variant")
fwrite(
  frame,
  "D:/TT paper/1128SPRA/results/tables/ra_irf5_gtex_whole_blood_eqtl_clean.csv"
)
cat("IRF5 GTEx variants", nrow(frame), "\n")
