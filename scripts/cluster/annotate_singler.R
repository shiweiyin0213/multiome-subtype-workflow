#!/usr/bin/env Rscript
# Independent SingleR predictions on original RNA counts for all retained barcodes.
usage <- paste("Rscript annotate_singler.R --results DIR --species SPECIES --out DIR",
               "[--reference auto|hpca|mouse_rnaseq|reference.rds] [--cores 1]")
single_args <- function(args) {
  if (length(args) %% 2L) stop(usage)
  keys <- args[seq_along(args) %% 2L == 1L]
  values <- args[seq_along(args) %% 2L == 0L]
  if (anyDuplicated(keys) || any(!keys %in% paste0("--", c("results","species","out","reference","cores"))))
    stop(usage)
  opts <- as.list(setNames(values, sub("^--", "", keys)))
  for (k in c("results", "species", "out")) if (is.null(opts[[k]]) || !nzchar(opts[[k]])) stop(usage)
  if (is.null(opts$reference)) opts$reference <- "auto"
  if (is.null(opts$cores)) opts$cores <- "1"
  if (!grepl("^[1-9][0-9]*$", opts$cores) || is.na(suppressWarnings(as.integer(opts$cores)))) stop("Invalid --cores")
  opts$cores <- as.integer(opts$cores)
  opts
}
single_species <- function(x) {
  nm <- tolower(trimws(x))
  if (nm %in% c("human","homo sapiens","9606")) return("human")
  if (nm %in% c("mouse","mus musculus","10090")) return("mouse")
  nm
}
read_single_cells <- function(path) {
  tab <- utils::read.delim(path, check.names = FALSE, colClasses = "character", na.strings = character())
  ids <- tab$barcode
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Invalid discovery barcodes in ", path)
  ids
}
new_predictions <- function(barcodes, reason) {
  data.frame(barcode = barcodes, label = NA_character_, score = NA_real_, status = "unassigned",
             raw_label = NA_character_, first_label = NA_character_, delta_next = NA_real_, reason = reason,
             fine_label = NA_character_, fine_score = NA_real_, fine_status = "unassigned",
             fine_raw_label = NA_character_, fine_delta_next = NA_real_, stringsAsFactors = FALSE)
}
write_single_result <- function(pred, metadata, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tab <- tempfile(tmpdir = out)
  manifest <- tempfile(tmpdir = out)
  on.exit(unlink(c(tab, manifest)))
  utils::write.table(pred, tab, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  jsonlite::write_json(metadata, manifest, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")
  if (!file.rename(tab, file.path(out, "predictions.tsv")) || !file.rename(manifest, file.path(out, "metadata.json")))
    stop("Cannot publish SingleR outputs to ", out)
}
# Remove only the version suffix of an Ensembl gene ID; keep symbols such as HLA-DQA1 unchanged.
single_gene_id <- function(x) sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", trimws(as.character(x)))
read_query <- function(results, barcodes) {
  obj <- readRDS(file.path(results, "qc", "singlets.rds"))
  if (!inherits(obj, "Seurat") || !"RNA" %in% SeuratObject::Assays(obj)) stop("Expected retained Seurat RNA assay")
  a <- obj[["RNA"]]
  if (inherits(a, "Assay5")) {
    layers <- grep("^counts($|\\.)", SeuratObject::Layers(a, search = NA), value = TRUE)
    if (!length(layers)) stop("Missing RNA counts")
    if (length(layers) > 1L) {
      layer_ids <- unlist(lapply(layers, function(k) colnames(SeuratObject::LayerData(a, layer = k))))
      if (anyDuplicated(layer_ids)) stop("Overlapping counts layers")
      a <- SeuratObject::JoinLayers(a, layers = "^counts($|\\.)", new = "counts")
      layers <- "counts"
    }
    counts <- SeuratObject::LayerData(a, layer = layers)
  } else {
    counts <- SeuratObject::GetAssayData(a, slot = "counts")
  }
  if (anyDuplicated(colnames(counts)) || !setequal(colnames(counts), barcodes)) stop("Retained count and broad barcodes differ")
  counts <- as(counts[, barcodes, drop = FALSE], "dgCMatrix")
  if (any(!is.finite(counts@x)) || any(counts@x < 0) || any(counts@x != round(counts@x))) stop("Expected nonnegative integer counts")
  fm <- a[[]][rownames(counts), , drop = FALSE]
  fields <- intersect(c("input_symbol", "input_id", "input_feature"), names(fm))
  ids <- lapply(fm[, fields, drop = FALSE], single_gene_id)
  ids$assay_rownames <- single_gene_id(rownames(counts))
  list(counts = counts, ids = ids)
}
select_gene_ids <- function(ids, ref_names, species) {
  overlap <- function(x) length(intersect(x[!is.na(x) & nzchar(x)], ref_names))
  scores <- vapply(ids, overlap, integer(1))
  # For Ensembl-only matrices paired to a symbol reference (or vice versa), use
  # the organism annotation package. Ambiguous mappings are deliberately dropped.
  ens <- function(x) grepl("^ENS[A-Z]*G[0-9]+$", x)
  ref_ens <- mean(ens(ref_names)) > 0.9
  org <- switch(species, human = "org.Hs.eg.db", mouse = "org.Mm.eg.db", NULL)
  if (!is.null(org) && max(scores) < 0.2 * min(length(ref_names), length(ids[[1]]))) {
    for (name in names(ids)) {
      x <- ids[[name]]
      if ((mean(ens(x), na.rm = TRUE) > 0.9) == ref_ens) next
      if (!requireNamespace(org, quietly = TRUE)) stop("Install ", org, " or provide a reference in the query's gene namespace")
      db <- getExportedValue(org, org)
      from <- if (ref_ens) "SYMBOL" else "ENSEMBL"
      to <- if (ref_ens) "ENSEMBL" else "SYMBOL"
      keys <- intersect(unique(x), AnnotationDbi::keys(db, keytype = from))
      if (!length(keys)) next
      mapping <- suppressMessages(AnnotationDbi::mapIds(db, keys, to, from, multiVals = "asNA"))
      ids[[paste0(name, "_via_", org)]] <- unname(mapping[x])
    }
    scores <- vapply(ids, overlap, integer(1))
  }
  winner <- names(scores)[which.max(scores)]
  list(field = winner, ids = ids[[winner]], n = unname(max(scores)))
}
match_query_genes <- function(q, ref, species) {
  refnames <- single_gene_id(rownames(ref))
  if (!length(refnames) || anyNA(refnames) || any(!nzchar(refnames)) || anyDuplicated(refnames))
    stop("Reference requires unique gene names or unversioned IDs")
  rownames(ref) <- refnames
  matched <- select_gene_ids(q$ids, refnames, species)
  keep <- which(!is.na(matched$ids) & matched$ids %in% refnames)
  genes <- unique(matched$ids[keep])
  collapse <- Matrix::sparseMatrix(i = match(matched$ids[keep], genes), j = seq_along(keep), x = rep(1, length(keep)),
                                   dims = c(length(genes), length(keep)))
  test <- collapse %*% q$counts[keep, , drop = FALSE]
  dimnames(test) <- list(genes, colnames(q$counts))
  list(test = test, ref = ref[genes, ], field = matched$field, n = length(genes))
}
fit_labels <- function(test, ref, label_field, cores) {
  labels <- as.character(SummarizedExperiment::colData(ref)[[label_field]])
  valid <- !is.na(labels) & nzchar(labels)
  if (length(unique(labels[valid])) < 2L) stop("Reference field ", label_field, " needs at least two labels")
  pred <- SingleR::SingleR(test = test, ref = ref[, valid], labels = labels[valid], assay.type.ref = "logcounts",
                           de.method = "classic", quantile = 0.8, fine.tune = TRUE, prune = TRUE, num.threads = cores)
  if (!identical(colnames(test), rownames(pred))) stop("SingleR lost or reordered query barcodes")
  raw <- as.character(pred$labels)
  label <- as.character(pred$pruned.labels)
  score <- pred$scores[cbind(seq_along(raw), match(raw, colnames(pred$scores)))]
  label[!is.finite(score)] <- NA_character_
  first <- colnames(pred$scores)[max.col(as.matrix(pred$scores), ties.method = "first")]
  data.frame(label = label, score = as.numeric(score), status = ifelse(is.na(label), "unassigned", "called"),
             raw_label = raw, first_label = first, delta_next = as.numeric(pred$delta.next),
             reason = ifelse(!is.finite(score), "nonfinite_score", ifelse(is.na(label), "SingleR pruned", "")), stringsAsFactors = FALSE)
}
annotate_singler <- function(opt) {
  barcodes <- read_single_cells(file.path(opt$results, "analysis", "broad_cells.tsv"))
  species <- single_species(opt$species)
  reference <- opt$reference
  custom <- grepl("[.]rds$", reference, ignore.case = TRUE) || file.exists(reference)
  builtins <- c(human = "hpca", mouse = "mouse_rnaseq")
  if (identical(reference, "auto")) reference <- if (species %in% names(builtins)) unname(builtins[species]) else NULL
  meta <- list(tool = "SingleR", reference = reference, species = species, scope = "Broad primary-cell lineages; tumor-specific identities require additional evidence.",
               score_definition = "Initial Spearman-based quantile (0.8) score of the final raw label, before fine tuning; delta_next is the final fine-tuning margin.",
               counts = length(barcodes), cores = opt$cores, versions = list(R = as.character(getRversion())))
  if (is.null(reference) || (!custom && reference %in% builtins && !identical(reference, unname(builtins[species])))) {
    meta$status <- "unsupported_species"
    meta$scope <- "No compatible built-in reference for the selected species."
    pred <- new_predictions(barcodes, meta$status)
    pred$status <- pred$fine_status <- meta$status
    return(write_single_result(pred, meta, opt$out))
  }
  if (custom && !file.exists(reference)) stop("Local --reference RDS not found: ", reference)
  if (!custom && !reference %in% builtins) stop("Unknown --reference: ", reference)
  packages <- c("SingleR","SeuratObject","SummarizedExperiment","Matrix", if (!custom) "celldex")
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required R package: ", pkg)
    meta$versions[[pkg]] <- as.character(utils::packageVersion(pkg))
  }
  if (custom) {
    ref <- readRDS(reference)
    meta$reference_md5 <- unname(tools::md5sum(reference))
    meta$scope <- "User-supplied reference; coverage is determined by its annotated cell types."
  } else {
    meta$reference_version <- "2024-02-26"
    ref <- celldex::fetchReference(reference, meta$reference_version, realize.assays = TRUE)
  }
  if (!inherits(ref, "SummarizedExperiment") || !"logcounts" %in% SummarizedExperiment::assayNames(ref) ||
      !"label.main" %in% names(SummarizedExperiment::colData(ref))) stop("Reference RDS needs logcounts and colData label.main")
  ref_species <- S4Vectors::metadata(ref)$species
  if (!is.null(ref_species) && !identical(single_species(ref_species), species)) stop("Local reference species differs from --species")
  meta$n_reference_samples <- ncol(ref)
  meta$n_reference_genes <- nrow(ref)
  meta$reference_label_fields <- intersect(c("label.main","label.fine"), names(SummarizedExperiment::colData(ref)))
  q <- read_query(opt$results, barcodes)
  match <- match_query_genes(q, ref, species)
  rm(q, ref)
  meta$matched_gene_field <- match$field
  meta$shared_genes <- match$n
  meta$de_method <- "classic"
  # Input-coverage safeguards set by this workflow. An atlas-wide score from a
  # handful of features or a nearly empty cell is uninformative even when finite.
  meta$min_shared_genes <- min(meta$n_reference_genes, max(20L, ceiling(0.01 * meta$n_reference_genes)))
  meta$min_detected_shared_genes_per_cell <- min(meta$n_reference_genes, 10L)
  pred <- new_predictions(barcodes, "insufficient_detected_genes")
  pred$status <- pred$fine_status <- "insufficient_detected_genes"
  pred$n_detected_shared_genes <- as.integer(Matrix::colSums(match$test > 0))
  if (match$n < max(2L, meta$min_shared_genes)) {
    pred$reason <- pred$status <- pred$fine_status <- "insufficient_shared_genes"
  } else {
    ok <- which(pred$n_detected_shared_genes >= meta$min_detected_shared_genes_per_cell)
    if (length(ok)) {
      main <- fit_labels(match$test[, ok, drop = FALSE], match$ref, "label.main", opt$cores)
      pred[ok, names(main)] <- main
      pred$fine_status[ok] <- "not_available"
      if ("label.fine" %in% meta$reference_label_fields) {
        fine_values <- as.character(SummarizedExperiment::colData(match$ref)$label.fine)
        if (length(unique(fine_values[!is.na(fine_values) & nzchar(fine_values)])) >= 2) {
          fine <- fit_labels(match$test[, ok, drop = FALSE], match$ref, "label.fine", opt$cores)
          columns <- c("label","score","status","raw_label","delta_next")
          pred[ok, paste0("fine_",columns)] <- fine[,columns]
        }
      }
    }
  }
  meta$status <- if (match$n < max(2L, meta$min_shared_genes)) "insufficient_shared_genes" else "complete"
  meta$called <- sum(pred$status == "called")
  meta$pruned_or_unassigned <- sum(pred$status == "unassigned")
  meta$not_assessed <- sum(!pred$status %in% c("called", "unassigned"))
  write_single_result(pred, meta, opt$out)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || "--help" %in% args) cat(usage, "\n") else annotate_singler(single_args(args))
}
