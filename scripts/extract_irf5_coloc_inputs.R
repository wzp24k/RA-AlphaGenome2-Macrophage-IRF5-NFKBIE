suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

eqtl_url <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/",
  "QTS000028/QTD000519/QTD000519.all.tsv.gz"
)
gwas_url <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/",
  "GCST90132001-GCST90133000/GCST90132222/harmonised/",
  "GCST90132222.h.tsv.gz"
)
region <- GRanges("7", IRanges(128900001, 129020000))

eqtl_header <- paste(
  "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
  "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
  "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
  sep = "\t"
)
eqtl_lines <- scanTabix(TabixFile(eqtl_url), param = region)[[1]]
eqtl <- fread(text = c(eqtl_header, eqtl_lines), header = TRUE)
eqtl <- eqtl[gene_id == "ENSG00000128604"]
eqtl <- unique(eqtl, by = "variant")
fwrite(
  eqtl,
  "D:/TT paper/1128SPRA/results/tables/ra_irf5_qtd000519_eqtl_clean.csv"
)
cat("IRF5 eQTL variants", nrow(eqtl), "\n")

gwas_header <- paste(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "variant_id", "variant_id_hg19", "base_pair_location_grch38",
  "hm_coordinate_conversion", "hm_code", "rsid",
  sep = "\t"
)
gwas_lines <- scanTabix(TabixFile(gwas_url), param = region)[[1]]
gwas <- fread(text = c(gwas_header, gwas_lines), header = TRUE)
fwrite(
  gwas,
  "D:/TT paper/1128SPRA/results/tables/ra_irf5_qtd000519_gwas_clean.csv"
)
cat("RA variants", nrow(gwas), "\n")
