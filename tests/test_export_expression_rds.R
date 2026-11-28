#!/usr/bin/env Rscript
# Lossless conversions of sparse Seurat/SCE objects; deliberate normalized-only rejection.
suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(SingleCellExperiment)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
exporter <- file.path(dirname(normalizePath(script)), "..", "scripts", "cluster", "export_expression_rds.R")
root <- tempfile("rds-counts-")
dir.create(root)
counts <- Matrix(matrix(c(0, 1, 4, 2, 0, 6, 8, 0, 1, 0, 0, 1), nrow = 3, dimnames = list(c("geneB", "geneA",
  "geneC"), c("a2", "b2", "a1", "b1"))), sparse = TRUE)
capture <- c("one", "two", "one", "two")
check <- function(x, name, expected = TRUE, extra = character(), explicit_capture = TRUE, expected_symbols = rownames(counts)) {
  file <- file.path(root, paste0(name, ".rds"))
  saveRDS(x, file)
  target <- file.path(root, name)
  dir.create(target)
  txt <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(exporter, "--input",
    file, "--out", target, if (explicit_capture) c("--capture-field", "batch"), extra)), stdout = TRUE,
    stderr = TRUE))
  ok <- is.null(attr(txt, "status"))
  if (ok != expected)
    stop(paste(txt, collapse = "\n"))
  if (!ok)
    return(invisible())
  con <- gzfile(file.path(target, "matrix.mtx.gz"), "rt")
  y <- readMM(con)
  close(con)
  ids <- read.delim(file.path(target, "features.tsv.gz"), header = FALSE)
  bc <- read.delim(file.path(target, "barcodes.tsv.gz"), header = FALSE)
  cm <- read.delim(file.path(target, "cell_metadata.tsv.gz"))
  stopifnot(all(as.matrix(y) == as.matrix(counts)), identical(ids[[1]], rownames(counts)), identical(ids[[2]],
    expected_symbols), identical(bc[[1]], colnames(counts)), identical(cm[[if (explicit_capture)
    "capture" else "library_id"]], capture), identical(cm$barcode, colnames(counts)))
}
seu <- CreateSeuratObject(counts = counts)
seu$batch <- capture
check(seu, "seurat")
v3 <- CreateSeuratObject(counts = CreateAssayObject(counts = counts))
v3$batch <- capture
check(v3, "legacy_assay")
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- split(seu[["RNA"]], f = capture)
  check(seu, "split_counts")
  normalized <- CreateSeuratObject(counts = CreateAssay5Object(data = log1p(counts)))
  normalized$batch <- capture
  check(normalized, "normalized_seurat", FALSE)
}
sce <- SingleCellExperiment(assays = list(counts = counts), colData = data.frame(batch = capture, row.names = colnames(counts)))
rowData(sce)$symbol <- c("B", "A", "C")
check(sce, "sce", extra = c("--feature-name", "symbol"), expected_symbols = c("B", "A", "C"))
sce$library_id <- capture
rowData(sce)$symbol <- c("B", NA, "C")
check(sce, "auto_capture_partial_symbols", explicit_capture = FALSE, expected_symbols = c("B", "geneA",
  "C"))
bad <- SingleCellExperiment(assays = list(logcounts = log1p(counts)), colData = colData(sce))
check(bad, "normalized_sce", FALSE)
check(bad, "explicit_logcounts", FALSE, c("--assay", "logcounts"))
bad2 <- SingleCellExperiment(assays = list(counts = counts * 0.5), colData = colData(sce))
check(bad2, "fractional", FALSE)
unlink(root, recursive = TRUE)
cat("Seurat, split raw layers, SCE and rejection of transformed counts passed.\n")
