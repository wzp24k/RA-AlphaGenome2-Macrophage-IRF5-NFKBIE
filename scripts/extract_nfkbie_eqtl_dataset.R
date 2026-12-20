suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
study_id <- args[[1]]
dataset_id <- args[[2]]
out_path <- args[[3]]
url <- sprintf(
  "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.all.tsv.gz",
  study_id, dataset_id, dataset_id
)
header <- paste(
  "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
  "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
  "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
  sep = "\t"
)
region <- GRanges("6", IRanges(44250001, 44315000))
records <- scanTabix(TabixFile(url), param = region)[[1]]
frame <- fread(text = c(header, records), header = TRUE)
frame <- frame[gene_id == "ENSG00000146232"]
frame <- unique(frame, by = "variant")
fwrite(frame, out_path)
cat(study_id, dataset_id, "NFKBIE variants", nrow(frame), "\n")
