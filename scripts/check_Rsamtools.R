packages <- c("Rsamtools", "GenomicRanges", "rtracklayer", "data.table", "coloc")
available <- rownames(installed.packages())
print(setNames(packages %in% available, packages))
