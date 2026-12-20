suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})

input <- "D:/TT paper/1128SPRA/data/raw/GSE296117/GSE296117_RA_geo.rds"
outdir <- "D:/TT paper/1128SPRA/data/processed/ra_treatment"
table_dir <- "D:/TT paper/1128SPRA/results/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input)
cat("Seurat object:", ncol(obj), "cells x", nrow(obj), "genes\n")
cat("Assays:", paste(Assays(obj), collapse = ","), "\n")

meta <- obj@meta.data
for (column in c("patient", "treatment", "drug", "celltype")) {
  cat("\n", column, "\n", sep = "")
  print(sort(table(meta[[column]], useNA = "ifany"), decreasing = TRUE))
}

meta$sample_group <- paste(
  meta$patient,
  meta$treatment,
  meta$drug,
  meta$celltype,
  sep = "|"
)
obj$sample_group <- meta$sample_group

group_meta <- unique(meta[, c(
  "patient", "treatment", "drug", "celltype", "sample_group"
)])
fwrite(
  group_meta,
  file.path(table_dir, "gse296117_sample_groups.csv")
)

aggregated <- AggregateExpression(
  obj,
  assays = "RNA",
  features = rownames(obj),
  group.by = "sample_group",
  slot = "counts",
  return.seurat = FALSE,
  verbose = TRUE
)
counts <- aggregated[[1]]
counts <- as(counts, "CsparseMatrix")
cat("Pseudobulk matrix:", nrow(counts), "genes x", ncol(counts), "pools\n")

saveRDS(
  counts,
  file.path(outdir, "gse296117_pseudobulk_counts.rds"),
  compress = "gzip"
)
counts_csv <- as.data.frame(as.matrix(counts))
counts_csv <- cbind(gene = rownames(counts_csv), counts_csv)
fwrite(
  counts_csv,
  file.path(outdir, "gse296117_pseudobulk_counts.csv.gz"),
  compress = "gzip"
)
