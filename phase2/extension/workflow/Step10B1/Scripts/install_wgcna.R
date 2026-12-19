# Run separately by author if WGCNA is missing. Does not update existing packages.
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("WGCNA", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  deps <- c("impute", "preprocessCore", "GO.db", "AnnotationDbi")
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
  install.packages("WGCNA")
}
stopifnot(requireNamespace("WGCNA", quietly = TRUE))
cat("WGCNA version:", as.character(packageVersion("WGCNA")), "\n")
