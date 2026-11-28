# Fit scDblFinder once per capture. The caller supplies the cell-called 10x RNA H5.
read_discovery_counts <- function(path) {
  input <- hdf5r::H5File$new(path, mode = "r")
  on.exit(input$close_all())
  if (!input$exists("matrix") || !input[["matrix"]]$exists("features/feature_type")) {
    mat <- Seurat::Read10X_h5(path)
    if (is.list(mat)) stop("Supply a single-genome RNA feature matrix")
    groups <- names(input)
    if (length(groups) == 1L && input[[groups]]$exists("gene_names")) {
      attr(mat, "feature_symbols") <- input[[groups]][["gene_names"]][]
      attr(mat, "feature_ids") <- input[[groups]][["genes"]][]
    }
    return(mat)
  }
  rna <- input[["matrix/features/feature_type"]][] == "Gene Expression"
  if (!any(rna)) stop("No Gene Expression features in input")
  mat <- Matrix::sparseMatrix(i = input[["matrix/indices"]][], p = input[["matrix/indptr"]][],
                             x = as.numeric(input[["matrix/data"]][]), index1 = FALSE,
                             dims = input[["matrix/shape"]][])
  rownames(mat) <- make.unique(input[["matrix/features/name"]][])
  colnames(mat) <- input[["matrix/barcodes"]][]
  mat <- Matrix::drop0(mat[rna, , drop = FALSE])
  attr(mat, "feature_symbols") <- input[["matrix/features/name"]][][rna]
  if (input$exists("matrix/features/id")) attr(mat, "feature_ids") <- input[["matrix/features/id"]][][rna]
  mat
}

# Seurat replaces underscores and pipes with dashes; disambiguate the resulting
# row names before Seurat constructs the assay and retain their source identifiers.
discovery_feature_names <- function(counts) {
  input <- rownames(counts)
  symbol <- attr(counts, "feature_symbols", exact = TRUE)
  ids <- attr(counts, "feature_ids", exact = TRUE)
  data.frame(feature = make.unique(gsub("[_|]", "-", input)), input_feature = input,
             input_symbol = if (is.null(symbol)) input else symbol,
             input_id = if (is.null(ids)) rep(NA_character_, length(input)) else ids,
             stringsAsFactors = FALSE)
}

# Match original feature symbols or stable feature IDs. No organism-specific guess is
# made beyond the two conventional gene-symbol prefixes supported by this workflow.
mitochondrial_features <- function(counts, species, mt_genes = NULL, mt_pattern = NULL, skip_mt = FALSE) {
  if (sum(c(!is.null(mt_genes), !is.null(mt_pattern), skip_mt)) > 1L)
    stop("Choose one of --mt-genes, --mt-pattern, or --skip-mt")
  symbols <- attr(counts, "feature_symbols", exact = TRUE)
  if (is.null(symbols)) symbols <- rownames(counts)
  ids <- attr(counts, "feature_ids", exact = TRUE)
  mask <- rep(FALSE, nrow(counts))
  if (skip_mt) return(list(mask = mask, status = "skipped", source = "explicit --skip-mt"))
  if (!is.null(mt_genes)) {
    mask <- symbols %in% mt_genes | rownames(counts) %in% mt_genes
    if (!is.null(ids)) mask <- mask | ids %in% mt_genes
    if (!any(mask)) stop("No feature symbols or IDs matched --mt-genes")
    return(list(mask = mask, status = "assessed", source = "supplied gene list"))
  }
  explicit <- !is.null(mt_pattern)
  if (!explicit) {
    taxon <- tolower(trimws(species))
    mt_pattern <- if (taxon %in% c("human", "homo sapiens", "9606")) "^MT-" else
      if (taxon %in% c("mouse", "mus musculus", "10090")) "^mt-" else NULL
  }
  if (is.null(mt_pattern))
    return(list(mask = mask, status = "unavailable", source = "no mitochondrial annotation supplied"))
  if (!nzchar(mt_pattern)) stop("Empty --mt-pattern")
  mask <- grepl(mt_pattern, symbols)
  if (explicit && !is.null(ids)) mask <- mask | grepl(mt_pattern, ids)
  if (!any(mask) && explicit) stop("No feature symbols or IDs matched --mt-pattern")
  list(mask = mask, status = if (any(mask)) "assessed" else "unavailable",
       source = paste(if (explicit) "supplied pattern" else "conventional symbol pattern", mt_pattern))
}

fit_discovery_doublets <- function(h5, sample_id, species, min_features, max_mt, seed,
                                  mt_genes = NULL, mt_pattern = NULL, skip_mt = FALSE,
                                  platform = "droplet", count_unit = "umi") {
  counts <- read_discovery_counts(h5)
  if (any(!is.finite(counts@x) | counts@x <= 0 | counts@x != floor(counts@x))) {
    stop("Supply a nonnegative integer RNA count matrix")
  }
  if (anyDuplicated(colnames(counts))) stop("Duplicate input barcodes")
  library_size <- Matrix::colSums(counts)
  n_gene <- Matrix::colSums(counts > 0)
  mt <- mitochondrial_features(counts, species, mt_genes, mt_pattern, skip_mt)
  measured <- mt$status == "assessed"
  pct_mt <- rep(NA_real_, ncol(counts))
  if (measured) pct_mt[library_size > 0] <-
    100 * Matrix::colSums(counts[mt$mask, library_size > 0, drop = FALSE]) / library_size[library_size > 0]
  cells <- colnames(counts)
  md <- data.frame(barcode = cells, cell = cells, sample = sample_id,
                   nCount_RNA = library_size, nFeature_RNA = n_gene, percent.mt = pct_mt,
                   row.names = cells, stringsAsFactors = FALSE)
  md$pass_features <- library_size > 0 & n_gene >= min_features
  md$pass_mt <- if (measured) is.finite(pct_mt) & pct_mt < max_mt else NA
  use <- md$pass_features & (is.na(md$pass_mt) | md$pass_mt)
  if (!any(use)) stop("No RNA cells passed initial QC thresholds")
  md$scDblFinder.score <- NA_real_
  assess_doublets <- platform == "droplet" && count_unit == "umi"
  md$scDblFinder.class <- if (assess_doublets) NA_character_ else "not_assessed"
  if (!assess_doublets) return(list(counts = counts, md = md, mt = mt))
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts[, use, drop = FALSE]))
  set.seed(seed)
  fit <- withCallingHandlers(
    scDblFinder::scDblFinder(sce, clusters = FALSE,
                             BPPARAM = BiocParallel::SerialParam(RNGseed = seed)),
    warning = function(w) {
      if (grepl("xgb.*(error|fail)|training.*(error|fail)|could not train|all samples.*doublets",
                conditionMessage(w), ignore.case = TRUE)) stop(conditionMessage(w))
    })
  stopifnot(identical(colnames(fit), cells[use]), all(is.finite(fit$scDblFinder.score)),
            all(fit$scDblFinder.score >= 0 & fit$scDblFinder.score <= 1),
            all(fit$scDblFinder.class %in% c("singlet", "doublet")),
            length(unique(fit$scDblFinder.score)) > 1L)
  md$scDblFinder.class[use] <- as.character(fit$scDblFinder.class)
  md$scDblFinder.score[use] <- fit$scDblFinder.score
  list(counts = counts, md = md, mt = mt)
}
