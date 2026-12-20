suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(data.table)
})

root <- normalizePath(file.path(getwd()), winslash = "/", mustWork = TRUE)
table_dir <- file.path(root, "results", "tables")
header_path <- file.path(root, "work", "1000g_chr7_header.part.gz")
panel_path <- file.path(
  root, "data", "raw", "1000G_EUR",
  "integrated_call_samples_v3.20130502.ALL.panel"
)
vcf_url <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/",
  "1000G_2504_high_coverage/working/20201028_3202_phased/",
  "CCDG_14151_B01_GRM_WGS_2020-08-05_chr7.filtered.",
  "shapeit2-duohmm-phased.vcf.gz"
)

gtex <- fread(file.path(
  table_dir, "ra_irf5_gtex_coloc_harmonized_variants.csv"
))
gtex <- gtex[
  !is.na(position_eqtl)
  & !is.na(ref)
  & !is.na(alt)
  & !is.na(beta_eqtl)
  & !is.na(se)
  & !is.na(beta_ra_aligned)
  & !is.na(standard_error)
  & pvalue < 5e-8
]
setorder(gtex, pvalue)
cat(
  "First GTEx variant:",
  gtex$position_eqtl[1],
  gtex$ref[1],
  gtex$alt[1],
  gtex$rsid[1],
  "\n"
)

header <- readLines(gzfile(header_path, "rt"), warn = FALSE)
header_line <- grep("^#CHROM", header, value = TRUE)[1]
vcf_samples <- strsplit(header_line, "\t", fixed = TRUE)[[1]][-(1:9)]

panel <- as.data.table(read.delim(
  panel_path,
  header = TRUE,
  fill = TRUE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
))
eur_samples <- panel[super_pop == "EUR", sample]
selected_samples <- intersect(vcf_samples, eur_samples)
if (length(selected_samples) < 400) {
  stop("Too few EUR samples were matched between VCF and panel.")
}
sample_columns <- match(selected_samples, vcf_samples) + 9L

tabix_file <- TabixFile(vcf_url, index = paste0(vcf_url, ".tbi"))
ranges <- GRanges(
  seqnames = "chr7",
  ranges = IRanges(
    start = min(gtex$position_eqtl),
    end = max(gtex$position_eqtl)
  )
)
region_lines <- scanTabix(tabix_file, param = ranges)[[1]]
cat("Regional VCF lines:", length(region_lines), "\n")
if (length(region_lines) > 0) {
  cat("First regional line:", substr(region_lines[1], 1, 200), "\n")
}
fields_by_position <- split(
  region_lines,
  vapply(
    strsplit(region_lines, "\t", fixed = TRUE),
    function(fields) fields[2],
    character(1)
  )
)
cat(
  "Lines at first GTEx position:",
  length(fields_by_position[[as.character(gtex$position_eqtl[1])]]),
  "\n"
)

match_variant <- function(position, ref, alt) {
  lines <- fields_by_position[[as.character(position)]]
  if (length(lines) == 0) {
    return(NULL)
  }
  for (line in lines) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    vcf_ref <- fields[4]
    vcf_alts <- strsplit(fields[5], ",", fixed = TRUE)[[1]]
    for (vcf_alt in vcf_alts) {
      if (
        (vcf_ref == ref && vcf_alt == alt)
        || (vcf_ref == alt && vcf_alt == ref)
      ) {
        return(list(
          fields = fields,
          vcf_ref = vcf_ref,
          vcf_alt = vcf_alt,
          allele_flipped = vcf_alt == ref
        ))
      }
    }
  }
  NULL
}

genotype_dosage <- function(fields, allele_flipped) {
  format_field <- strsplit(fields[9], ":", fixed = TRUE)[[1]]
  gt_index <- match("GT", format_field)
  if (is.na(gt_index)) {
    return(rep(NA_real_, length(sample_columns)))
  }
  genotype_strings <- fields[sample_columns]
  vapply(
    genotype_strings,
    function(value) {
      parts <- strsplit(value, ":", fixed = TRUE)[[1]]
      gt <- parts[gt_index]
      if (is.na(gt) || gt %in% c(".", "./.", ".|.")) {
        return(NA_real_)
      }
      dosage <- sum(strsplit(gt, "[|/]", perl = TRUE)[[1]] == "1")
      if (allele_flipped) {
        2 - dosage
      } else {
        dosage
      }
    },
    numeric(1)
  )
}

dosages <- list()
matched <- list()
for (i in seq_len(nrow(gtex))) {
  hit <- match_variant(gtex$position_eqtl[i], gtex$ref[i], gtex$alt[i])
  if (is.null(hit)) {
    next
  }
  if (i == 1) {
    cat(
      "First matched VCF variant:",
      hit$fields[2],
      hit$vcf_ref,
      hit$vcf_alt,
      "GT format:",
      hit$fields[9],
      "\n"
    )
  }
  if (
    nchar(hit$vcf_ref) != 1
    || nchar(hit$vcf_alt) != 1
  ) {
    next
  }
  dose <- genotype_dosage(hit$fields, hit$allele_flipped)
  if (i == 1) {
    cat("First dosage NAs:", sum(is.na(dose)), "of", length(dose), "\n")
  }
  if (mean(is.na(dose)) > 0.05) {
    next
  }
  allele_frequency <- mean(dose, na.rm = TRUE) / 2
  if (min(allele_frequency, 1 - allele_frequency) < 0.01) {
    next
  }
  dosages[[as.character(i)]] <- dose
  matched[[as.character(i)]] <- data.table(
    row_index = i,
    rsid = gtex$rsid[i],
    variant = gtex$variant[i],
    position = gtex$position_eqtl[i],
    ref = gtex$ref[i],
    alt = gtex$alt[i],
    beta_eqtl = gtex$beta_eqtl[i],
    se_eqtl = gtex$se[i],
    p_eqtl = gtex$pvalue[i],
    beta_ra_aligned = gtex$beta_ra_aligned[i],
    se_ra = gtex$standard_error[i],
    p_ra = gtex$p_value[i],
    eur_alt_frequency = allele_frequency
  )
}

matched <- rbindlist(matched)
cat("Variants with matched genotypes:", length(dosages), "\n")
if (length(dosages) == 0) {
  stop("No GTEx variants were matched to the 1000G regional VCF.")
}
dosage_matrix <- do.call(rbind, dosages)
ld_matrix <- cor(t(dosage_matrix), use = "pairwise.complete.obs")
rownames(ld_matrix) <- matched$rsid
colnames(ld_matrix) <- matched$rsid

select_instruments <- function(threshold, maximum = 12) {
  selected <- integer(0)
  for (i in seq_len(nrow(matched))) {
    if (length(selected) == 0) {
      selected <- c(selected, i)
    } else {
      correlations <- abs(ld_matrix[i, selected])
      if (max(correlations, na.rm = TRUE) < threshold) {
        selected <- c(selected, i)
      }
    }
    if (length(selected) >= maximum) {
      break
    }
  }
  selected
}

thresholds <- c(0.10, 0.20, 0.30, 0.50)
threshold_summary <- rbindlist(lapply(
  thresholds,
  function(threshold) {
    selected_threshold <- select_instruments(threshold)
    data.table(
      ld_r2_threshold = threshold,
      matched_variants = nrow(matched),
      independent_instruments = length(selected_threshold),
      selected_rsids = paste(matched$rsid[selected_threshold], collapse = ";")
    )
  }
))
fwrite(
  threshold_summary,
  file.path(table_dir, "ra_irf5_ld_clumping_summary.csv")
)

threshold_instruments <- rbindlist(lapply(
  thresholds,
  function(threshold) {
    selected_threshold <- select_instruments(threshold)
    output <- copy(matched[selected_threshold])
    output[, ld_r2_threshold := threshold]
    output[, instrument_order_within_threshold := seq_len(.N)]
    output
  }
))
fwrite(
  threshold_instruments,
  file.path(table_dir, "ra_irf5_ld_clumped_instruments_by_threshold.csv")
)

selected <- select_instruments(0.10)

instruments <- matched[selected]
instruments[, instrument_order := seq_len(.N)]
instruments[, ld_max_with_previous := vapply(
  seq_len(.N),
  function(i) {
    if (i == 1) {
      0
    } else {
      max(abs(ld_matrix[i, seq_len(i - 1)]), na.rm = TRUE)
    }
  },
  numeric(1)
)]

fwrite(
  instruments,
  file.path(table_dir, "ra_irf5_ld_clumped_instruments.csv")
)
selected_ld <- as.data.frame(ld_matrix[selected, selected])
selected_ld <- cbind(
  data.table(rsid = instruments$rsid),
  as.data.table(selected_ld)
)
fwrite(
  selected_ld,
  file.path(table_dir, "ra_irf5_instrument_ld_matrix.csv")
)

matched[, wald_ratio := beta_ra_aligned / beta_eqtl]
matched[, abs_ld_with_lead := abs(ld_matrix[, 1])]
fwrite(
  matched,
  file.path(table_dir, "ra_irf5_all_matched_eqtl_variants.csv")
)
full_ld <- as.data.frame(ld_matrix)
full_ld <- cbind(
  data.table(rsid = matched$rsid),
  as.data.table(full_ld)
)
fwrite(
  full_ld,
  file.path(table_dir, "ra_irf5_all_matched_ld_matrix.csv")
)

cat("Matched GTEx variants:", nrow(matched), "\n")
cat("Selected instruments:", nrow(instruments), "\n")
print(instruments)
print(threshold_summary)
