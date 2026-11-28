#!/usr/bin/env Rscript
# Export an original RNA count assay with its cell order intact. Run with --help for the CLI.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || "--help" %in% args) {
  cat("Rscript export_expression_rds.R --input FILE.rds --out EMPTY_DIR [--capture-field FIELD]\n",
    "  [--assay NAME] [--feature-id FIELD] [--feature-name FIELD]\n", "Seurat defaults to the RNA assay (or a sole assay) and its counts layer(s).\n",
    "SingleCellExperiment defaults to the counts assay. An explicit alternative must hold original counts.\n",
    sep = "")
  quit()
}
arg <- function(key) {
  i <- match(paste0("--", key), args)
  if (is.na(i))
    return(NULL)
  if (i >= length(args) || startsWith(args[i + 1], "--"))
    stop("Missing --", key, " value")
  args[i + 1]
}
clean_text <- function(x, label, unique_required = FALSE) {
  x <- as.character(x)
  if (!length(x) || anyNA(x) || any(!nzchar(x)) || any(grepl("[\r\n\t]", x)))
    stop("Missing/invalid ", label)
  if (unique_required && anyDuplicated(x))
    stop("Duplicate ", label)
  x
}
feature_field <- function(meta, field, fallback, label) {
  if (is.null(field))
    return(clean_text(fallback, label))
  if (!field %in% colnames(meta))
    stop("Missing feature metadata column: ", field)
  clean_text(meta[[field]], label)
}
write_table <- function(d, path, header) {
  con <- gzfile(path, "wt")
  on.exit(close(con))
  write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = header)
}
gzip_matrix <- function(x, out) {
  mtx <- file.path(out, "matrix.mtx")
  Matrix::writeMM(x, mtx)
  src <- file(mtx, "rb")
  dst <- gzfile(paste0(mtx, ".gz"), "wb")
  on.exit({
    close(src)
    close(dst)
    unlink(mtx)
  })
  repeat {
    bytes <- readBin(src, what = "raw", n = 4L * 1024L^2L)
    if (!length(bytes))
      break
    writeBin(bytes, dst)
  }
}

run <- function() {
  infile <- arg("input")
  out <- arg("out")
  if (is.null(infile) || is.null(out) || !file.exists(infile))
    stop("Provide --input FILE.rds and --out EMPTY_DIR")
  if (file.exists(out) && (!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE))))
    stop("--out must be empty or new")
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("rna-rds-", tmpdir = dirname(out))
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  obj <- readRDS(infile)
  chosen <- arg("assay")
  if (inherits(obj, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE))
      stop("Install SeuratObject to read Seurat objects")
    assays <- SeuratObject::Assays(obj)
    if (is.null(chosen)) {
      if ("RNA" %in% assays)
        chosen <- "RNA" else if (length(assays) == 1L)
        chosen <- assays else stop("Choose the original RNA assay with --assay")
    }
    if (!chosen %in% assays)
      stop("Unknown assay: ", chosen)
    a <- obj[[chosen]]
    if (inherits(a, "SCTAssay") || tolower(chosen) %in% c("sct", "integrated", "atac", "adt", "peaks"))
      stop("Choose the original RNA count assay")
    cells <- colnames(obj)[colnames(obj) %in% colnames(a)]
    cmd <- utils::packageVersion("SeuratObject")
    if (cmd >= "5.0.0" && inherits(a, "Assay5")) {
      layers <- SeuratObject::Layers(a, search = NA)
      layers <- grep("^counts($|\\.)", layers, value = TRUE)
      if (!length(layers))
        stop("This RNA assay has no original counts layer")
      if (length(layers) > 1L) {
        layer_cells <- unlist(lapply(layers, function(layer) colnames(SeuratObject::LayerData(a,
          layer = layer))), use.names = FALSE)
        if (anyDuplicated(layer_cells))
          stop("Overlapping raw-count layers require an explicit original RNA assay")
        a <- SeuratObject::JoinLayers(a, layers = "^counts($|\\.)", new = "counts")
        layers <- "counts"
      }
      x <- SeuratObject::LayerData(a, layer = layers)
    } else if (cmd >= "5.0.0") {
      x <- SeuratObject::LayerData(a, layer = "counts")
    } else {
      x <- SeuratObject::GetAssayData(a, slot = "counts")
    }
    if (!setequal(colnames(x), cells))
      stop("RNA cells are missing raw counts")
    x <- x[, cells, drop = FALSE]
    cm <- obj[[]][cells, , drop = FALSE]
    fm <- a[[]][rownames(x), , drop = FALSE]
  } else if (inherits(obj, "SingleCellExperiment")) {
    if (!requireNamespace("SingleCellExperiment", quietly = TRUE))
      stop("Install SingleCellExperiment to read this RDS")
    if (is.null(chosen))
      chosen <- "counts"
    if (!chosen %in% SummarizedExperiment::assayNames(obj))
      stop("Missing original count assay: ", chosen)
    if (grepl("log|norm|scale|correct|resid|tpm|fpkm|cpm", chosen, ignore.case = TRUE))
      stop("A transformed expression assay cannot supply raw counts")
    x <- SummarizedExperiment::assay(obj, chosen)
    cells <- colnames(obj)
    cm <- SummarizedExperiment::colData(obj)
    fm <- SummarizedExperiment::rowData(obj)
  } else {
    stop("Expected a Seurat or SingleCellExperiment RDS with original RNA counts")
  }
  if (!length(dim(x)) || !all(dim(x) > 0))
    stop("Raw count assay is empty")
  # Coercion goes directly from the source to compressed sparse columns; no dense copy is
  # requested.
  x <- tryCatch(as(x, "dgCMatrix"), error = function(e) stop("The raw count matrix cannot be converted to sparse format: ",
    conditionMessage(e)))
  if (any(!is.finite(x@x)) || any(x@x < 0 | x@x != floor(x@x)))
    stop("RNA input must contain finite nonnegative integer counts")
  cells <- clean_text(cells, "cell barcode")
  if (length(cells) != ncol(x))
    stop("Cell identifiers differ from count columns")
  capture_field <- arg("capture-field")
  md <- data.frame(barcode = cells)
  md_name <- "capture"
  if (is.null(capture_field)) {
    known_capture <- intersect(c("capture_id", "library_id"), colnames(cm))
    if (length(known_capture)) {
      capture_field <- known_capture[1]
      md_name <- capture_field
    }
  }
  if (!is.null(capture_field)) {
    if (!capture_field %in% colnames(cm))
      stop("Missing capture metadata column: ", capture_field)
    md[[md_name]] <- clean_text(cm[[capture_field]], "capture identifiers")
  }
  if (anyDuplicated(md))
    stop("Duplicate cell identifiers within capture; supply a capture field or unique original cell identifiers")
  id <- feature_field(fm, arg("feature-id"), rownames(x), "gene IDs")
  if (anyDuplicated(id))
    stop("Feature IDs must be unique; choose an original gene ID field using --feature-id")
  symbol_field <- arg("feature-name")
  if (is.null(symbol_field)) {
    known <- intersect(c("gene_symbol", "gene_name", "symbol", "gene_short_name", "Symbol"), colnames(fm))
    if (length(known))
      symbol_field <- known[1]
  }
  symbols <- id
  if (!is.null(symbol_field)) {
    if (!symbol_field %in% colnames(fm))
      stop("Missing feature metadata column: ", symbol_field)
    symbols <- as.character(fm[[symbol_field]])
    missing <- is.na(symbols) | !nzchar(symbols)
    symbols[missing] <- id[missing]
    symbols <- clean_text(symbols, "gene names")
  }
  if (length(id) != nrow(x) || length(symbols) != nrow(x))
    stop("Feature identifiers differ from count rows")
  write_table(data.frame(id = id, name = symbols, type = "Gene Expression"), file.path(stage, "features.tsv.gz"),
    FALSE)
  write_table(data.frame(barcode = cells), file.path(stage, "barcodes.tsv.gz"), FALSE)
  write_table(md, file.path(stage, "cell_metadata.tsv.gz"), TRUE)
  gzip_matrix(x, stage)
  if (!file.rename(stage, out))
    stop("Could not publish converted counts to ", out)
  message("Exported original RNA counts: ", nrow(x), " features x ", ncol(x), " cells from assay ",
    chosen)
}
run()
