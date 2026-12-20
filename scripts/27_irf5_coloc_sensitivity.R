suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

table_dir <- "D:/TT paper/1128SPRA/results/tables"
gwas <- fread(file.path(table_dir, "ra_irf5_qtd000519_gwas_clean.csv"))
setnames(gwas, "base_pair_location_grch38", "position")

datasets <- c(
  "irf5_QTS000021_QTD000379.csv" = "Nedelec_QTD379",
  "irf5_QTS000021_QTD000384.csv" = "Nedelec_QTD384",
  "irf5_QTS000021_QTD000389.csv" = "Nedelec_QTD389",
  "irf5_QTS000024_QTD000409.csv" = "Quach_QTD409",
  "irf5_QTS000024_QTD000414.csv" = "Quach_QTD414",
  "irf5_QTS000024_QTD000419.csv" = "Quach_QTD419",
  "irf5_QTS000024_QTD000424.csv" = "Quach_QTD424",
  "irf5_QTS000026_QTD000474.csv" = "Schmiedel_QTD474",
  "ra_irf5_gtex_whole_blood_eqtl_clean.csv" = "GTEx_whole_blood",
  "ra_irf5_qtd000519_eqtl_clean.csv" = "Steinberg_joint_QTD519"
)

prepare <- function(filename) {
  eqtl <- fread(file.path(table_dir, filename))
  merged <- merge(
    eqtl, gwas, by = "rsid", suffixes = c("_eqtl", "_gwas")
  )
  beta_ra <- ifelse(
    merged$effect_allele == merged$alt,
    merged$beta_gwas,
    -merged$beta_gwas
  )
  valid <- (
    ((merged$effect_allele == merged$alt) &
      (merged$other_allele == merged$ref)) |
      ((merged$effect_allele == merged$ref) &
        (merged$other_allele == merged$alt))
  ) & !(
    paste0(merged$ref, merged$alt) %in% c("AT", "TA", "CG", "GC")
  ) & !is.na(beta_ra) & (
    merged$standard_error > 0 &
      merged$se > 0 &
      merged$maf > 0.0001 &
      merged$maf < 0.4999
  )
  merged <- merged[valid]
  beta_ra <- beta_ra[valid]
  merged[, beta_ra := beta_ra]
  unique(merged, by = "rsid")
}

rows <- list()
for (filename in names(datasets)) {
  merged <- prepare(filename)
  d1 <- list(
    snp = merged$rsid,
    beta = merged$beta_ra,
    varbeta = merged$standard_error^2,
    MAF = merged$maf,
    N = 276020,
    type = "cc",
    s = 35871 / 276020
  )
  d2 <- list(
    snp = merged$rsid,
    beta = merged$beta_eqtl,
    varbeta = merged$se^2,
    MAF = merged$maf,
    N = as.integer(median(merged$an / 2)),
    type = "quant"
  )
  for (p12 in c(1e-6, 1e-5, 1e-4, 1e-3)) {
    result <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12)
    rows[[paste(filename, p12)]] <- data.table(
      dataset = datasets[[filename]],
      p12 = p12,
      n_variants = result$summary[["nsnps"]],
      H3 = result$summary[["PP.H3.abf"]],
      H4 = result$summary[["PP.H4.abf"]]
    )
  }
}
output <- rbindlist(rows)
fwrite(
  output,
  file.path(table_dir, "ra_irf5_official_coloc_p12_sensitivity.csv")
)
print(output)
