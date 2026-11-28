#!/usr/bin/env Rscript
# Single-library clustering and marker review. See --help for the two-stage CLI.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || "--help" %in% args) {
  cat("Rscript expression_clusters.R --stage broad|subgroups|labels --out DIR\n", "  broad and subgroups need --singlets RNA_SEURAT.rds [--panel lineage_gene.tsv]\n",
    "  subgroups accepts --broad-review FILE (cluster,broad_label,reason)\n", "  subgroups and labels accept --subgroup-review FILE (parent,cluster,subgroup_label,reason)\n",
    "  optional --normalization log|sct (use sct for raw UMI counts), --seed 42 --min-parent 80 --min-child 20 --stability-repeats 10 (0 disables)\n",
    sep = "")
  quit()
}
arg <- function(key, default = NULL) {
  i <- match(paste0("--", key), args)
  if (is.na(i))
    return(default)
  if (i >= length(args) || startsWith(args[i + 1], "--"))
    stop("Missing value for --", key)
  args[i + 1]
}
stage <- match.arg(arg("stage"), c("broad", "subgroups", "labels"))
out <- arg("out")
stopifnot(length(out) == 1)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tab <- function(x,name) {
  target <- tempfile(tmpdir=out)
  on.exit(unlink(target))
  write.table(x,target,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  if (!file.rename(target,file.path(out,name))) stop("Cannot publish output table ",name)
}
read_tab <- function(name) read.delim(file.path(out, name), check.names = FALSE, stringsAsFactors = FALSE,
  colClasses = "character")
seed <- as.integer(arg("seed", 42))
min_parent <- as.integer(arg("min-parent", 80))
min_child <- as.integer(arg("min-child", 20))
stopifnot(is.finite(seed), min_parent >= 25, min_child >= 5)
options(future.globals.maxSize = 16 * 1024^3)
stability_repeats <- as.integer(arg("stability-repeats", 10))
stopifnot(is.finite(stability_repeats), stability_repeats == 0L || stability_repeats >= 3L)
set.seed(seed)

apply_review <- function(ann, review, keys, label) {
  if (is.null(review))
    return(ann)
  r <- read.delim(review, stringsAsFactors = FALSE, colClasses = "character", check.names = FALSE)
  stopifnot(all(c(keys, label, "reason") %in% names(r)), !anyNA(r[, c(keys, label, "reason")]), all(nzchar(trimws(r[[label]]))),
    all(nzchar(trimws(r$reason))))
  make_key <- function(d) do.call(paste, c(d[keys], sep = "\r"))
  stopifnot(!anyDuplicated(make_key(r)))
  i <- match(make_key(r), make_key(ann))
  if (anyNA(i))
    stop("Review has unknown cluster IDs: ", paste(make_key(r)[is.na(i)], collapse = ", "))
  ann[[label]][i] <- r[[label]]
  ann$reason[i] <- r$reason
  ann$source[i] <- "manual_review"
  ann
}
refresh_sub_labels <- function(review, preserve = FALSE) {
  file <- if (preserve && file.exists(file.path(out, "subgroup_annotations.tsv")))
    "subgroup_annotations.tsv" else "subgroup_proposals.tsv"
  ann <- apply_review(read_tab(file), review, c("parent", "cluster"), "subgroup_label")
  write_tab(ann, "subgroup_annotations.tsv")
  key <- function(p, g) paste(p, g, sep = "\r")
  for (file in c("subgroup_cells.tsv", "subgroup_dot.tsv")) {
    d <- read_tab(file)
    id <- if (file == "subgroup_cells.tsv")
      d$subcluster else d$cluster
    d$subgroup_label <- ann$subgroup_label[match(key(d$parent, id), key(ann$parent, ann$cluster))]
    write_tab(d, file)
  }
}
if (stage == "labels") {
  refresh_sub_labels(arg("subgroup-review"), preserve = TRUE)
  quit()
}

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
helper_dir <- dirname(normalizePath(script_path))
source(file.path(helper_dir, "expression_marker_tables.R"))
source(file.path(helper_dir, "expression_panel_review.R"))
source(file.path(helper_dir, "expression_stability.R"))

previous_norm <- if (stage == "subgroups") read_tab("broad_input.tsv")$normalization else NULL
default_norm <- if (stage == "subgroups") {
  if (is.null(previous_norm))
    "sct" else previous_norm[1]
} else "log"
normalization <- match.arg(arg("normalization", default_norm), c("sct", "log"))
panel_file <- arg("panel")
singlet_file <- arg("singlets")
stopifnot(file.exists(singlet_file))
if (!is.null(panel_file) && !file.exists(panel_file)) stop("Missing marker panel: ", panel_file)
inputs <- data.frame(singlets_md5 = unname(tools::md5sum(singlet_file)), panel_md5 = if (is.null(panel_file)) "absent" else unname(tools::md5sum(panel_file)))
inputs$normalization <- normalization
if (stage == "subgroups") {
  previous <- read_tab("broad_input.tsv")
  if (!"normalization" %in% names(previous))
    previous$normalization <- "sct"
  if (!identical(inputs, previous))
    stop("Input RDS, panel or normalization changed. Refit the broad stage first.")
}
panel <- if (is.null(panel_file)) data.frame(lineage = character(), gene = character()) else unique(read.delim(panel_file,
  stringsAsFactors = FALSE))
stopifnot(all(c("lineage", "gene") %in% names(panel)), !anyNA(panel[c("lineage", "gene")]))
qc <- readRDS(singlet_file)
counts <- GetAssayData(qc, assay = "RNA", layer = "counts")
meta <- qc[[]][colnames(counts), , drop = FALSE]
feature_meta <- qc[["RNA"]][[]]
available_ids <- intersect(c("input_feature", "input_symbol", "input_id"), names(feature_meta))
features <- data.frame(feature = rownames(counts), feature_meta[rownames(counts), available_ids, drop = FALSE],
  row.names = NULL)
resolved <- resolve_panel_features(panel, features)
if (stage == "broad") {
  write_tab(features, "feature_map.tsv")
  write_tab(resolved$audit, "panel_coverage.tsv")
}
if (nrow(panel) && !nrow(resolved$panel)) warning("Zero unambiguous panel genes matched. Using data-derived markers for review.")
panel <- resolved$panel
rm(qc)
invisible(gc())
stopifnot(identical(rownames(meta), colnames(counts)), !anyDuplicated(colnames(counts)))

fit <- function(cells, scope, parent) {
  n <- length(cells)
  message("Fitting ", scope, " / ", parent, " on ", n, " cells")
  x <- CreateSeuratObject(counts = counts[, cells, drop = FALSE], min.cells = 1)
  mt <- if ("percent.mt" %in% names(meta))
    meta[cells, "percent.mt"] else NULL
  regression_reason <- "mitochondrial percentage unavailable or skipped"
  regress <- NULL
  if (is.numeric(mt) && length(mt) == n && all(is.finite(mt))) {
    regression_reason <- "constant mitochondrial percentage"
    if (sd(mt) > 0) {
      x$percent.mt <- mt
      regress <- "percent.mt"
      regression_reason <- "complete and variable mitochondrial percentage"
    }
  }
  nfeatures <- min(2000L, nrow(x) - 1L)
  if (normalization == "sct") {
    x <- SCTransform(x, method = "glmGamPoi", vst.flavor = "v2", variable.features.n = nfeatures,
      ncells = min(3000, n), vars.to.regress = regress, seed.use = seed, verbose = FALSE)
  } else {
    x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)
    x <- ScaleData(x, features = VariableFeatures(x), vars.to.regress = regress, verbose = FALSE)
  }
  max_pcs <- if (scope == "broad")
    20L else min(15L, max(5L, floor(n/15)))
  pcs <- min(max_pcs, n - 2L, length(VariableFeatures(x)) - 1L)
  stopifnot(pcs >= 2)
  k <- min(n - 1L, 20L, max(8L, floor(sqrt(n))))
  x <- RunPCA(x, npcs = pcs, seed.use = seed, verbose = FALSE)
  pcs <- ncol(Embeddings(x, "pca"))
  dims <- seq_len(pcs)
  x <- FindNeighbors(x, dims = dims, k.param = k, verbose = FALSE)
  x <- RunUMAP(x, dims = dims, n.neighbors = min(n - 1L, 30L), seed.use = seed, verbose = FALSE)
  grid <- if (scope == "broad")
    c(0.4, 0.6, 0.8) else c(0.25, 0.4, 0.6)
  selected <- 2L
  groups <- lapply(grid, function(r) {
    z <- FindClusters(x[[paste0(DefaultAssay(x), "_snn")]], resolution = r, algorithm = 1L, random.seed = seed,
      verbose = FALSE)
    as.character(z[colnames(x), 1])
  })
  cluster <- groups[[selected]]
  sweep <- data.frame(scope = scope, parent = parent, resolution = grid, selected = seq_along(grid) ==
    selected, n_cells = n, n_clusters = vapply(groups, function(z) length(unique(z)), integer(1)),
    min_size = vapply(groups, function(z) min(table(z)), integer(1)), ari_vs_selected = vapply(groups,
      adjusted_rand, numeric(1), y = cluster), n_pcs = pcs, k = k, seed = seed, regressed = if (is.null(regress))
      "none" else regress, regression_reason = regression_reason, normalization = normalization)
  umap <- Embeddings(x, "umap")[colnames(x), , drop = FALSE]
  coords <- data.frame(barcode = colnames(x), cluster = cluster, umap_1 = umap[, 1], umap_2 = umap[,
    2], row.names = NULL)
  list(cells = coords, sweep = sweep, pcs = Embeddings(x, "pca")[colnames(x), , drop = FALSE])
}

# Retain aggregate expression for unrestricted review of genes outside the plotting panel.  Each
# group includes all features detected in at least one cell anywhere in its fit.
rna_summary <- function(tab, parent = NULL) {
  genes <- rownames(tab$pct)[rowSums(tab$pct) > 0]
  d <- expand.grid(gene = genes, cluster = colnames(tab$pct), stringsAsFactors = FALSE)
  d$pct <- 100 * c(tab$pct[genes, , drop = FALSE])
  d$avg_expr <- log1p(c(tab$mean[genes, , drop = FALSE]))
  if (!is.null(parent))
    d$parent <- parent
  d
}
write_gzip <- function(x, name) {
  con <- gzfile(file.path(out, name), "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

dot_table <- function(tab) {
  genes <- union(panel$gene, tab$markers$gene[tab$markers$rank <= 5])
  for (id in setdiff(colnames(tab$mean), tab$markers$cluster)) {
    genes <- union(genes, expression_leaders(tab, id))
  }
  genes <- intersect(genes, rownames(tab$mean))
  d <- expand.grid(gene = genes, cluster = colnames(tab$mean), stringsAsFactors = FALSE)
  d$pct <- 100 * c(tab$pct[genes, , drop = FALSE])
  d$avg_expr <- log1p(c(tab$mean[genes, , drop = FALSE]))
  d
}
if (stage == "broad") {
  fit1 <- fit(colnames(counts), "broad", "all")
  stopifnot(!anyNA(fit1$cells$cluster))
  t1 <- marker_tables(counts, fit1$cells$barcode, fit1$cells$cluster)
  b <- broad_panel(counts, panel, fit1$cells$barcode, fit1$cells$cluster, t1)
  an <- apply_review(b$ann, arg("broad-review"), "cluster", "broad_label")
  write_tab(inputs, "broad_input.tsv")
  write_gzip(rna_summary(t1), "broad_rna_means.tsv.gz")
  d <- dot_table(t1)
  d$broad_label <- an$broad_label[match(d$cluster, an$cluster)]
  fit1$cells$broad_label <- an$broad_label[match(fit1$cells$cluster, an$cluster)]
  write_tab(fit1$cells, "broad_cells.tsv")
  write_tab(t1$markers, "broad_markers.tsv")
  write_tab(b$ann, "broad_proposals.tsv")
  write_tab(an, "broad_annotations.tsv")
  write_tab(d, "broad_dot.tsv")
  write_tab(b$evidence, "broad_panel_evidence.tsv")
  write_tab(fit1$sweep, "broad_sweep.tsv")
  write_tab(fit1$sweep, "resolution_sweep.tsv")
  method_text <- if (normalization == "sct") {
    paste0("SCTransform v2 (sctransform ", packageVersion("sctransform"), ", glmGamPoi ", packageVersion("glmGamPoi"),
      "). Each fit uses up to 2,000 variable genes and 3,000 cells for model estimation.")
  } else {
    "RNA LogNormalize at 10,000 counts per cell, up to 2,000 variable genes by vst, then centering and scaling."
  }
  writeLines(c("Single-library raw RNA counts. Each fit starts independently from original counts of the included cells.",
    paste0("Seurat ", packageVersion("Seurat"), ". ", method_text, " The regression uses mitochondrial percentage when complete and variable. Each fit records actual covariates in resolution_sweep.tsv."),
    paste0("The broad fit used ", fit1$sweep$regressed[1], " (", fit1$sweep$regression_reason[1],
      ")."), paste0("Broad PCA uses up to 20 components. Within-parent fits target floor(n/15) components bounded between 5 and 15. The neighbor count is floor(sqrt(n)) bounded between 8 and 20 and capped at n-1. Louvain clustering uses the shared-neighbor graph and UMAP uses the same PCs. The random seed was ",
      seed, "."), "Broad resolution 0.6 compared with 0.4 and 0.8. Within-parent fits compare resolution 0.4 with 0.25 and 0.6. ARI on identical cells quantifies sensitivity to resolution on the same graph.",
    "Markers use all cells and library normalization to 10,000 RNA counts per cell. A two-sided asymptotic Wilcoxon rank-sum test with tie correction supplies the test statistic without continuity correction. The monotone log1p transformation preserves ranks. BH adjustment per cluster using the number of input genes. Contrasts are one cluster versus all other cells in the broad fit or same parent. These cell-level P values describe the fitted clusters in this library.",
    "Report positive markers with BH adjusted P < 0.05, minimum within-cluster detection 10%, and log2 fold change >=0.25 (ratio of mean normalized counts, adding 1 to both means). Rank by descending fold change, then detection difference, adjusted P and gene name, up to 50 markers. Dot size = % cells with counts >0; dot expression = log1p(mean normalized counts).",
    "When a cluster has no eligible positive markers, the dot summaries additionally display its top five genes by mean normalized expression. For a single broad cluster the annotation table lists descriptive expression leaders because there is no comparison group.",
    "Broad proposals require at least two panel genes detected in 15% with an 8 percentage-point excess, 20% of cells coexpressing two panel genes, and an 8-point mean excess. A top-50 marker overlap supports a call. Independent of marker rank, direct evidence can also qualify a call when at least half the measured panel (minimum two genes) shows >=30% detection and >=15-point excess, >=40% of cells coexpress two markers, and mean excess is >=18 points. A competing plausible panel with at least 70% of the best mean excess leaves the identity unresolved. Manual review can override with a reason.",
    "Within-parent fits use the minimum parent and child sizes in subgroup_settings.tsv. Every proposed group must have three positive markers with log2FC >=0.5, detection excess >=0.10 and BH adjusted P <0.05. An adjacent resolution must give ARI >=0.70.",
    "Multigroup parent fits use repeated 80% cell subsamples. Neighbors, the shared-neighbor graph and Louvain groups are recomputed on the original parent PCA coordinates at the selected resolution. Supporting a split requires median adjusted Rand index >=0.70 and median best-match Jaccard >=0.60 for each reference cluster. Jaccard compares memberships among sampled cells. An absent reference cluster receives zero. The repeat count is recorded in subgroup_settings.tsv. Disabling resampling leaves the split unassessed. These scores quantify reproducibility conditional on the fitted PCA. Technical effects can also recur.",
    "Subgroup working labels use the two highest-ranked positive genes, excluding conventional mitochondrial and ribosomal protein symbol prefixes where recognized. Manual review can name interpretable programmes. These within-capture programmes describe transcript abundance. Cell origins and biological identities require sample-appropriate corroboration."),
    file.path(out, "methods.txt"))
  writeLines(capture.output(sessionInfo()), file.path(out, "analysis_session.txt"))
  message("BROAD COMPLETE")
  quit()
}
broad <- read_tab("broad_cells.tsv")
stopifnot(setequal(broad$barcode, colnames(counts)), !anyDuplicated(broad$barcode))
ann <- apply_review(read_tab("broad_annotations.tsv"), arg("broad-review"), "cluster", "broad_label")
broad$broad_label <- ann$broad_label[match(broad$cluster, ann$cluster)]
d <- read_tab("broad_dot.tsv")
d$broad_label <- ann$broad_label[match(d$cluster, ann$cluster)]
results <- list()
markers <- list()
annotations <- list()
dots <- list()
states <- list()
sweeps <- list()
all_genes <- list()
resamples <- list()
# Heterogeneous unresolved broad clusters are separate parents, so unrelated ambiguous cells cannot
# create an apparently strong split solely because they shared the unresolved label.
broad$parent <- ifelse(broad$broad_label == "unresolved", paste0("unresolved C", broad$cluster), broad$broad_label)
for (parent in sort(unique(broad$parent))) {
  ids <- broad$barcode[broad$parent == parent]
  n <- length(ids)
  if (n < min_parent) {
    status <- "below_minimum"
    reason <- paste("Fewer than", min_parent, "cells")
    x <- data.frame(barcode = ids, cluster = "unfit", umap_1 = NA_real_, umap_2 = NA_real_)
    n_clusters <- 0L
    resamples[[parent]] <- empty_stability(parent, "unfit", "below_minimum")
    a <- data.frame(cluster = "unfit", subgroup_label = paste(parent, "| insufficient cells"), n_cells = n,
      source = "not_fitted", reason = reason, top_genes = "", n_distinguishing_markers = NA_integer_)
  } else {
    f <- fit(ids, "subgroup", parent)
    x <- f$cells
    sweeps[[parent]] <- f$sweep
    t2 <- marker_tables(counts, x$barcode, x$cluster)
    cl <- colnames(t2$mean)
    n_clusters <- length(cl)
    sizes <- as.numeric(table(factor(x$cluster, levels = cl)))
    selected <- f$sweep[f$sweep$selected, , drop = FALSE]
    resampled <- subsample_stability(f$pcs, x$cluster, parent, selected$resolution, selected$k, stability_repeats,
      seed)
    resamples[[parent]] <- resampled
    check <- c(multiple_clusters = n_clusters > 1L, adequate_size = all(sizes >= min_child), stable_resolution = any(f$sweep$ari_vs_selected[!f$sweep$selected] >=
      0.7), distinguishing_markers = all(t2$hits >= 3), resample_stability = all(resampled$summary$assessment ==
      "passed"))
    supported <- all(check)
    status <- if (supported)
      "supported_partition" else if (!stability_repeats && n_clusters > 1L)
      "stability_not_assessed" else "no_supported_split"
    reason <- if (supported)
      "Size, resolution agreement, positive markers and subsample reproducibility met the criteria" else paste("Unmet criteria include", paste(names(check)[!check], collapse = ", "))
    top <- top_genes(t2$markers, cl)
    interpretable <- subset(t2$markers, !grepl("^(mt-|rpl[0-9]|rps[0-9])", gene, ignore.case = TRUE))
    tag <- top_genes(interpretable, cl, 2)
    tag[!nzchar(tag)] <- "program unresolved"
    lab <- if (supported)
      paste0(parent, " | ", tag, " (", cl, ")") else rep(paste(parent, "|", if (status == "stability_not_assessed") "stability unassessed" else "no supported split"),
      n_clusters)
    source <- if (supported)
      "marker_program" else if (status == "stability_not_assessed")
      "unassessed_partition" else "unsupported_partition"
    a <- data.frame(cluster = cl, subgroup_label = unname(lab), n_cells = sizes, source = source,
      reason = reason, top_genes = unname(top), n_distinguishing_markers = t2$hits)
    m <- t2$markers
    m$parent <- rep(parent, nrow(m))
    markers[[parent]] <- m
    all_genes[[parent]] <- rna_summary(t2, parent)
    dt <- dot_table(t2)
    dt$parent <- parent
    dt$subgroup_label <- a$subgroup_label[match(dt$cluster, a$cluster)]
    dots[[parent]] <- dt
  }
  x$parent <- parent
  x$subgroup_label <- a$subgroup_label[match(x$cluster, a$cluster)]
  names(x)[names(x) == "cluster"] <- "subcluster"
  results[[parent]] <- x
  a$parent <- parent
  annotations[[parent]] <- a
  states[[parent]] <- data.frame(parent = parent, n_cells = n, n_clusters = n_clusters, status = status,
    reason = reason)
}
bind <- function(li) {
  if (length(li))
    do.call(rbind, unname(li)) else NULL
}
rna <- bind(all_genes)
if (is.null(rna)) rna <- data.frame(gene = character(), cluster = character(), pct = numeric(), avg_expr = numeric(),
  parent = character())
write_gzip(rna, "subgroup_rna_means.tsv.gz")
# An unsuccessful fit leaves existing broad review tables intact.
write_tab(broad[,setdiff(names(broad),"parent"),drop=FALSE],"broad_cells.tsv")
write_tab(ann,"broad_annotations.tsv")
write_tab(d,"broad_dot.tsv")
write_tab(data.frame(min_parent = min_parent, min_child = min_child, seed = seed, normalization = normalization,
  stability_repeats = stability_repeats, resample_fraction = 0.8, median_ari_min = 0.7, median_jaccard_min = 0.6),
  "subgroup_settings.tsv")
for (measure in c("runs", "jaccard", "summary")) {
  write_tab(bind(lapply(resamples, "[[", measure)), paste0("subgroup_resample_", measure, ".tsv"))
}
write_tab(bind(results), "subgroup_cells.tsv")
write_tab(bind(annotations), "subgroup_proposals.tsv")
write_tab(bind(states), "subgroup_status.tsv")
sm <- bind(markers)
if (is.null(sm)) sm <- data.frame(cluster = character(), rank = integer(), gene = character(), avg_log2FC = numeric(),
  pct_in = numeric(), pct_out = numeric(), p_adj = numeric(), parent = character())
write_tab(sm, "subgroup_markers.tsv")
sdots <- bind(dots)
if (is.null(sdots)) sdots <- data.frame(gene = character(), cluster = character(), pct = numeric(), avg_expr = numeric(),
  parent = character(), subgroup_label = character())
write_tab(sdots, "subgroup_dot.tsv")
previous_sweep <- read_tab("broad_sweep.tsv")
if (!"regression_reason" %in% names(previous_sweep)) previous_sweep$regression_reason <- "recorded in broad fit"
if (!"normalization" %in% names(previous_sweep)) previous_sweep$normalization <- "sct"
write_tab(rbind(previous_sweep, bind(sweeps)), "resolution_sweep.tsv")
refresh_sub_labels(arg("subgroup-review"))
message("SUBGROUPS COMPLETE")
