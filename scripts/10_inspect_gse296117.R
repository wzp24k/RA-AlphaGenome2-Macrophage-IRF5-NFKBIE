cat(R.version.string, "\n")
packages <- c(
  "Seurat", "SeuratObject", "readr", "data.table", "Matrix",
  "SingleCellExperiment", "SummarizedExperiment"
)
installed <- installed.packages()
available <- intersect(packages, rownames(installed))
print(installed[available, c("Package", "Version"), drop = FALSE])

path <- "D:/TT paper/1128SPRA/data/raw/GSE296117/GSE296117_RA_geo.rds"
obj <- readRDS(path)
cat("class:", paste(class(obj), collapse = ","), "\n")
cat("size bytes:", format(object.size(obj), units = "GB"), "\n")
if (inherits(obj, "Seurat")) {
  cat("cells:", ncol(obj), "genes/features:", nrow(obj), "\n")
  print(head(obj@meta.data))
  print(Assays(obj))
} else if (inherits(obj, "SingleCellExperiment")) {
  cat("cells:", ncol(obj), "features:", nrow(obj), "\n")
  print(head(colData(obj)))
} else if (is.list(obj)) {
  cat("names:\n")
  print(names(obj))
  cat("classes:\n")
  print(vapply(obj, function(x) paste(class(x), collapse = ","), character(1)))
}
