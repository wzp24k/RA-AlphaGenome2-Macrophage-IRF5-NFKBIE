suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

table_dir <- "D:/TT paper/1128SPRA/results/tables"
gwas <- fread(file.path(table_dir, "ra_irf5_qtd000519_gwas_clean.csv"))
setnames(gwas, "base_pair_location_grch38", "position")

run_coloc <- function(filename, dataset_name, eqtl_n = NULL) {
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
  merged <- unique(merged, by = "rsid")
  n_eqtl <- if (is.null(eqtl_n)) {
    as.integer(median(merged$an / 2, na.rm = TRUE))
  } else {
    eqtl_n
  }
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
    N = n_eqtl,
    type = "quant"
  )
  result <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  data.table(
    dataset = dataset_name,
    n_variants = result$summary[["nsnps"]],
    eqtl_n = n_eqtl,
    H0 = result$summary[["PP.H0.abf"]],
    H1 = result$summary[["PP.H1.abf"]],
    H2 = result$summary[["PP.H2.abf"]],
    H3 = result$summary[["PP.H3.abf"]],
    H4 = result$summary[["PP.H4.abf"]]
  )
}

results <- rbindlist(list(
  run_coloc(
    "ra_irf5_qtd000519_eqtl_clean.csv",
    "Steinberg_2020_joint_tissue_QTD000519"
  ),
  run_coloc(
    "ra_irf5_gtex_whole_blood_eqtl_clean.csv",
    "GTEx_v8_whole_blood",
    eqtl_n = 670
  )
))
fwrite(
  results,
  file.path(table_dir, "ra_irf5_official_coloc_main_tissues.csv")
)
print(results)
