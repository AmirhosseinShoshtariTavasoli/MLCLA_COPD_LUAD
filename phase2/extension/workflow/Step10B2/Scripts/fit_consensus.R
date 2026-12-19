# The only fitting inputs are two frozen discovery rank matrices.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
loc <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
if (!requireNamespace("WGCNA", quietly = TRUE)) stop("Install WGCNA using Scripts/install_wgcna.R")
suppressPackageStartupMessages(library(WGCNA))
WGCNA::disableWGCNAThreads()
readRanks <- function(n, expected) {
  x <- read.delim(file.path(loc, paste0(n, "_ranks.tsv")), check.names = FALSE,
                  header = TRUE, stringsAsFactors = FALSE)
  stopifnot(nrow(x) == expected, ncol(x) == 1596L, !anyDuplicated(colnames(x)),
            all(grepl("^HGNC:[1-9][0-9]*$", colnames(x))), all(is.finite(as.matrix(x))),
            all(vapply(x, function(y) length(unique(y)) > 1L, logical(1))))
  x
}
copd <- readRanks("COPD", 17L)
luad <- readRanks("LUAD", 117L)
stopifnot(identical(colnames(copd), colnames(luad)))
multi <- list(COPD = list(data = copd), LUAD = list(data = luad))
gsg <- WGCNA::goodSamplesGenesMS(multi, verbose = 0)
stopifnot(isTRUE(gsg$allOK))
for (power in c(12L, 6L)) {
  set.seed(2026121912L)
  fit <- WGCNA::blockwiseConsensusModules(
    multi, blocks = rep(1L, ncol(copd)), randomSeed = 2026121912L,
    corType = "pearson", power = power, networkType = "signed",
    TOMType = "signed", TOMDenom = "min", saveIndividualTOMs = FALSE,
    networkCalibration = "single quantile", calibrationQuantile = 0.95,
    sampleForCalibration = FALSE, consensusQuantile = 0, useMean = FALSE,
    saveConsensusTOMs = FALSE, useDiskCache = FALSE,
    deepSplit = 2L, minModuleSize = 30L, mergeCutHeight = 0.25,
    pamStage = TRUE, pamRespectsDendro = TRUE, numericLabels = TRUE,
    impute = FALSE, nThreads = 1L, verbose = 2)
  lab <- fit$colors
  stopifnot(length(lab) == ncol(copd), is.numeric(lab), all(is.finite(lab)), all(lab >= 0),
            all(lab == as.integer(lab)), length(fit$goodGenes) == ncol(copd),
            all(fit$goodGenes), all(vapply(fit$goodSamples, all, logical(1))))
  write.csv(data.frame(gene = colnames(copd), module = as.integer(lab)),
            file.path(loc, paste0("wgcna_membership_power", power, ".csv")), row.names = FALSE)
  rm(fit); invisible(gc())
}
write.csv(data.frame(
    R_version = as.character(getRversion()),
    WGCNA_version = as.character(packageVersion("WGCNA")),
    fastcluster_version = as.character(packageVersion("fastcluster")),
    dynamicTreeCut_version = as.character(packageVersion("dynamicTreeCut")),
    platform = R.version$platform),
    file.path(loc, "runtime.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(loc, "sessionInfo.txt"))
