suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
study_id <- args[[1]]
out_path <- args[[2]]
base <- sprintf(
  "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/",
  study_id
)
html <- paste(readLines(base, warn = FALSE), collapse = "\n")
ids <- unique(regmatches(html, gregexpr("QTD[0-9]{6}", html, perl = TRUE))[[1]])
header <- paste(
  "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
  "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
  "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
  sep = "\t"
)
region <- GRanges("7", IRanges(128900001, 129020000))
rows <- list()
for (id in ids) {
  url <- sprintf("%s%s/%s.all.tsv.gz", base, id, id)
  result <- tryCatch({
    records <- scanTabix(TabixFile(url), param = region)[[1]]
    if (!length(records)) {
      data.table(dataset_id = id, irf5_rows = 0L)
    } else {
      frame <- fread(text = c(header, records), header = TRUE)
      frame <- frame[gene_id == "ENSG00000128604"]
      if (!nrow(frame)) {
        data.table(dataset_id = id, irf5_rows = 0L)
      } else {
        lead <- frame[which.min(pvalue)]
        data.table(
          dataset_id = id,
          irf5_rows = nrow(frame),
          lead_snp = lead$rsid,
          lead_variant = lead$variant,
          lead_pvalue = lead$pvalue,
          lead_beta = lead$beta,
          maf = lead$maf
        )
      }
    }
  }, error = function(error) {
    data.table(dataset_id = id, irf5_rows = NA_integer_, error = conditionMessage(error))
  })
  rows[[id]] <- result
  cat(study_id, id, unlist(result), "\n")
}
output <- rbindlist(rows, fill = TRUE)
fwrite(output, out_path)
