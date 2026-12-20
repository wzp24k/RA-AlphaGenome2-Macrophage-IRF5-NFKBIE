path <- "D:/TT paper/1128SPRA/data/raw/3dst_spatial/RA1_norm.exp.values.1"
obj <- tryCatch(
  readRDS(path),
  error = function(e1) tryCatch(
    readRDS(gzcon(file(path, "rb"))),
    error = function(e2) {
      cat("readRDS(path):", conditionMessage(e1), "\n")
      cat("readRDS(gzcon(file)):", conditionMessage(e2), "\n")
      stop(e2)
    }
  )
)
cat("class:", paste(class(obj), collapse = ","), "\n")
cat("dim:", paste(dim(obj), collapse = " x "), "\n")
print(obj[1:5, 1:5])
cat("rownames:", head(rownames(obj), 20), "\n")
cat("colnames:", head(colnames(obj), 20), "\n")
