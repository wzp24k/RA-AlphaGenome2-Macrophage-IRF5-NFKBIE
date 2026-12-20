suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
})

ids <- sprintf("QTD%06d", 519:533)
region <- GRanges("7", IRanges(128900001, 129020000))

for (id in ids) {
  url <- sprintf(
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000028/%s/%s.all.tsv.gz",
    id, id
  )
  result <- tryCatch({
    tabix <- TabixFile(url)
    records <- scanTabix(tabix, param = region)[[1]]
    cat(id, "records", length(records), "\n")
    if (length(records)) {
      cat(head(records, 3), sep = "\n")
      cat("\n")
    }
  }, error = function(error) {
    cat(id, "ERROR", conditionMessage(error), "\n")
  })
}
