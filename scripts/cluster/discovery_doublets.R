# Fit scDblFinder once per capture. The caller supplies the cell-called 10x RNA H5.
read_discovery_counts <- function(path) {
  input <- hdf5r::H5File$new(path, mode = "r")
  on.exit(input$close_all())
  if (!input$exists("matrix/features/feature_type")) {
    mat <- Seurat::Read10X_h5(path)
    if (is.list(mat)) stop("Supply a single-genome RNA feature matrix")
    return(mat)
  }
  rna <- input[["matrix/features/feature_type"]][] == "Gene Expression"
  if (!any(rna)) stop("No Gene Expression features in input")
  mat <- Matrix::sparseMatrix(i = input[["matrix/indices"]][], p = input[["matrix/indptr"]][],
                             x = as.numeric(input[["matrix/data"]][]), index1 = FALSE,
                             dims = input[["matrix/shape"]][])
  rownames(mat) <- make.unique(input[["matrix/features/name"]][])
  colnames(mat) <- input[["matrix/barcodes"]][]
  Matrix::drop0(mat[rna, , drop = FALSE])
}

fit_discovery_doublets <- function(h5, sample_id, species, min_features, max_mt, seed) {
  counts <- read_discovery_counts(h5)
  if (any(!is.finite(counts@x) | counts@x <= 0 | counts@x != floor(counts@x))) {
    stop("Supply integer RNA molecule counts")
  }
  if (anyDuplicated(colnames(counts))) stop("Duplicate input barcodes")
  n_umi <- Matrix::colSums(counts)
  n_gene <- Matrix::colSums(counts > 0)
  mt <- grepl(if (species == "human") "^MT-" else "^mt-", rownames(counts))
  if (!any(mt)) stop("No mitochondrial genes matched the species")
  pct_mt <- 100 * Matrix::colSums(counts[mt, , drop = FALSE]) / n_umi
  cells <- colnames(counts)
  md <- data.frame(barcode = cells, cell = cells, sample = sample_id,
                   nCount_RNA = n_umi, nFeature_RNA = n_gene, percent.mt = pct_mt,
                   row.names = cells, stringsAsFactors = FALSE)
  md$pass_features <- is.finite(n_gene) & n_gene >= min_features
  md$pass_mt <- is.finite(pct_mt) & pct_mt < max_mt
  use <- md$pass_features & md$pass_mt
  if (!any(use)) stop("No barcodes passed the gene and mitochondrial thresholds")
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
  md$scDblFinder.class <- NA_character_
  md$scDblFinder.score <- NA_real_
  md$scDblFinder.class[use] <- as.character(fit$scDblFinder.class)
  md$scDblFinder.score[use] <- fit$scDblFinder.score
  list(counts = counts, md = md)
}
