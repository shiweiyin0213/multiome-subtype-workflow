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
    "  optional --seed 42 --min-parent 80 --min-child 20\n", sep = "")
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
write_tab <- function(x, name) write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE,
  na = "NA")
read_tab <- function(name) read.delim(file.path(out, name), check.names = FALSE, stringsAsFactors = FALSE,
  colClasses = "character")
seed <- as.integer(arg("seed", 42))
min_parent <- as.integer(arg("min-parent", 80))
min_child <- as.integer(arg("min-child", 20))
stopifnot(is.finite(seed), min_parent >= 25, min_child >= 5)
options(future.globals.maxSize = 16 * 1024^3)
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
refresh_sub_labels <- function(review) {
  ann <- apply_review(read_tab("subgroup_proposals.tsv"), review, c("parent", "cluster"), "subgroup_label")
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
  refresh_sub_labels(arg("subgroup-review"))
  quit()
}

panel_file <- arg("panel")
singlet_file <- arg("singlets")
stopifnot(file.exists(singlet_file))
if (!is.null(panel_file) && !file.exists(panel_file)) stop("Missing marker panel: ", panel_file)
inputs <- data.frame(singlets_md5 = unname(tools::md5sum(singlet_file)), panel_md5 = if (is.null(panel_file)) "absent" else unname(tools::md5sum(panel_file)))
if (stage == "subgroups" && !identical(inputs, read_tab("broad_input.tsv"))) {
  stop("Input RDS or marker panel changed since broad clustering. Refit the broad stage first.")
}
panel <- if (is.null(panel_file)) data.frame(lineage=character(),gene=character()) else unique(read.delim(panel_file,stringsAsFactors=FALSE))
stopifnot(all(c("lineage", "gene") %in% names(panel)), !anyNA(panel[c("lineage", "gene")]))
qc <- readRDS(singlet_file)
counts <- GetAssayData(qc, assay = "RNA", layer = "counts")
meta <- qc[[]][colnames(counts), , drop = FALSE]
rm(qc)
invisible(gc())
stopifnot("percent.mt" %in% names(meta), all(is.finite(meta$percent.mt)), identical(rownames(meta), colnames(counts)),
  !anyDuplicated(colnames(counts)))
if (nrow(panel) && !any(panel$gene %in% rownames(counts))) warning("Zero panel genes matched RNA gene IDs. Using data-derived markers for review.")

adjusted_rand <- function(x, y) {
  pairs <- function(n) sum(n * (n - 1)/2)
  t <- table(x, y)
  a <- pairs(rowSums(t))
  b <- pairs(colSums(t))
  expected <- a * b/pairs(sum(t))
  denom <- (a + b)/2 - expected
  if (denom == 0)
    return(1)
  (pairs(t) - expected)/denom
}
fit <- function(cells, scope, parent) {
  n <- length(cells)
  message("Fitting ", scope, " / ", parent, " on ", n, " cells")
  x <- CreateSeuratObject(counts = counts[, cells, drop = FALSE], meta.data = meta[cells, "percent.mt",
    drop = FALSE], min.cells = 1)
  regress <- if (sd(x$percent.mt) > 0)
    "percent.mt" else NULL
  x <- SCTransform(x, method = "glmGamPoi", vst.flavor = "v2", variable.features.n = min(2000, nrow(x) -
    1L), ncells = min(3000, n), vars.to.regress = regress, seed.use = seed, verbose = FALSE)
  max_pcs <- if (scope == "broad")
    20L else min(15L, max(5L, floor(n/15)))
  pcs <- min(max_pcs, n - 2L, length(VariableFeatures(x)) - 1L)
  stopifnot(pcs >= 2)
  k <- min(20L, max(8L, floor(sqrt(n))))
  x <- RunPCA(x, npcs = pcs, seed.use = seed, verbose = FALSE)
  pcs <- ncol(Embeddings(x, "pca"))
  dims <- seq_len(pcs)
  x <- FindNeighbors(x, dims = dims, k.param = k, verbose = FALSE)
  x <- RunUMAP(x, dims = dims, n.neighbors = min(n - 1L, 30L), seed.use = seed, verbose = FALSE)
  grid <- if (scope == "broad")
    c(0.4, 0.6, 0.8) else c(0.25, 0.4, 0.6)
  selected <- 2L
  groups <- lapply(grid, function(r) {
    z <- FindClusters(x[["SCT_snn"]], resolution = r, algorithm = 1L, random.seed = seed, verbose = FALSE)
    as.character(z[colnames(x), 1])
  })
  cluster <- groups[[selected]]
  sweep <- data.frame(scope = scope, parent = parent, resolution = grid, selected = seq_along(grid) == selected,
    n_cells = n, n_clusters = vapply(groups, function(z) length(unique(z)), integer(1)), min_size = vapply(groups,
      function(z) min(table(z)), integer(1)), ari_vs_selected = vapply(groups, adjusted_rand, numeric(1),
      y = cluster), n_pcs = pcs, k = k, seed = seed, regressed = if (is.null(regress))
      "none" else regress)
  umap <- Embeddings(x, "umap")
  coords <- data.frame(barcode = colnames(x), cluster = cluster, umap_1 = umap[, 1], umap_2 = umap[, 2],
    row.names = NULL)
  list(cells = coords, sweep = sweep)
}

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(dirname(normalizePath(script_path)),"expression_marker_tables.R"))

# Retain aggregate expression for unrestricted review of genes outside the plotting panel.  Each group
# includes all features detected in at least one cell anywhere in its fit.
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

expression_leaders <- function(tab, cluster, limit=5) {
  x <- tab$mean[,cluster]
  head(names(x)[order(-x,names(x))][seq_len(sum(x>0))], limit)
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
top_genes <- function(markers, clusters, limit = 10) vapply(clusters, function(i) paste(head(markers$gene[markers$cluster ==
  i], limit), collapse = ", "), "")

broad_panel <- function(cells, groups, tab) {
  panel <- panel[panel$gene %in% rownames(counts), , drop = FALSE]
  n <- length(cells)
  lev <- colnames(tab$pct)
  per_group <- as.numeric(table(factor(groups, levels = lev)))
  if (!nrow(panel) || length(lev) == 1L) {
    genes <- top_genes(tab$markers, lev)
    reason <- "No matching lineage panel. Review this cluster's enriched genes before assigning a broad identity."
    source <- "marker_review_needed"
    if (length(lev) == 1L) {
      genes <- paste(expression_leaders(tab,lev,10), collapse=", ")
      reason <- "Only one broad cluster. The listed genes lead by mean expression; differential enrichment has no comparator."
      source <- "single_cluster_expression"
    }
    ann <- data.frame(cluster=lev,broad_label="unresolved",n_cells=per_group,source=source,reason=reason,top_genes=unname(genes))
    evidence <- data.frame(lineage=character(),cluster=character(),n_panel=integer(),enriched_genes=integer(),
                           mean_detection=numeric(),mean_excess=numeric(),co_detected=numeric(),top50_overlap=integer())
    return(list(evidence=evidence,ann=ann))
  }
  d <- lapply(split(panel$gene, panel$lineage), function(genes) {
    pct <- tab$pct[genes, , drop = FALSE]
    detected <- rowSums(sweep(pct, 2, per_group, "*"))
    outside <- sweep(matrix(detected, nrow = nrow(pct), ncol = ncol(pct)) - sweep(pct, 2, per_group, "*"),
      2, n - per_group, "/")
    co <- colSums(counts[genes, cells, drop = FALSE] > 0) >= 2
    data.frame(cluster = lev, n_panel = length(genes), enriched_genes = colSums(pct >= 0.15 & pct - outside >=
      0.08), mean_detection = colMeans(pct), mean_excess = colMeans(pct - outside), co_detected = as.numeric(tapply(co,
      factor(groups, levels = lev), mean)), top50_overlap = vapply(lev, function(g) sum(genes %in% tab$markers$gene[tab$markers$cluster ==
      g]), integer(1)))
  })
  evidence <- do.call(rbind, lapply(names(d), function(lab) data.frame(lineage = lab, d[[lab]])))
  ann <- do.call(rbind, lapply(seq_along(lev), function(i) {
    z <- evidence[evidence$cluster == lev[i], ]
    z <- z[order(-z$mean_excess, -z$co_detected, z$lineage), ]
    ok <- z$enriched_genes >= 2 & z$co_detected >= 0.2 & z$top50_overlap >= 1 & z$mean_excess >= 0.08
    z <- z[which(ok), ]
    ambig <- nrow(z) > 1 && z$mean_excess[2] >= 0.7 * z$mean_excess[1]
    label <- if (!nrow(z) || ambig)
      "unresolved" else z$lineage[1]
    reason <- if (!nrow(z))
      "No programme met the detection, coexpression and marker-overlap criteria" else if (ambig)
      paste("Competing programmes:", paste(z$lineage[1:2], collapse = ", ")) else paste("Enriched panel markers and coexpression support", label)
    data.frame(cluster = lev[i], broad_label = label, n_cells = per_group[i], source = "panel_proposal",
      reason = reason, top_genes = top_genes(tab$markers, lev[i]))
  }))
  list(evidence = evidence, ann = ann)
}
if (stage == "broad") {
  fit1 <- fit(colnames(counts), "broad", "all")
  stopifnot(!anyNA(fit1$cells$cluster))
  t1 <- marker_tables(counts, fit1$cells$barcode, fit1$cells$cluster)
  b <- broad_panel(fit1$cells$barcode, fit1$cells$cluster, t1)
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
  writeLines(c("Single-library raw RNA counts; each fit starts independently from original counts of the included cells. No integration or reference projection.",
    paste0("Seurat ", packageVersion("Seurat"), ", sctransform ", packageVersion("sctransform"), ", glmGamPoi ",
      packageVersion("glmGamPoi"), ". SCTransform v2, glmGamPoi, 2,000 variable genes (up to 3,000 cells for model fitting); percent.mt regressed if variable. No cell cycle, ribosomal or hemoglobin covariates."),
    paste0("Broad SCT PCA uses up to 20 PCs; within-parent up to 15 and floor(n/15), with a minimum target of 5. k = min(20,max(8,floor(sqrt(n)))); SNN Louvain (algorithm 1), UMAP on matching SCT PCs. Seed ",
      seed, "."), "Broad resolution 0.6 compared with 0.4 and 0.8. Within-parent resolution 0.4 compared with 0.25 and 0.6; ARI on identical cells quantifies sensitivity to resolution on the same graph.",
    "Markers: all cells, library normalization to 10,000 RNA counts per cell; two-sided asymptotic Wilcoxon rank-sum with tie correction, no continuity correction. The monotone log1p transformation preserves ranks. BH adjustment per cluster using the number of input genes. Contrasts are one cluster versus all other cells in the broad fit or same parent. These cell-level P values describe the fitted clusters in this library.",
    "Report positive markers with BH adjusted P < 0.05, minimum within-cluster detection 10%, and log2 fold change >=0.25 (ratio of mean normalized counts, adding 1 to both means); rank by descending fold change, then detection difference, adjusted P and gene name, up to 50 markers. Dot size = % cells with counts >0; dot expression = log1p(mean normalized counts).",
    "When a cluster has no eligible positive markers, the dot summaries additionally display its top five genes by mean normalized expression. A single broad cluster has no comparison group; its annotation table lists descriptive expression leaders.",
    "Broad proposals, when a matching panel is supplied: at least 2 genes detected in >=15% with >=8 percentage points of excess over other cells, >=20% of cells coexpress >=2 panel genes, at least one marker in top 50, and mean panel detection excess >=8 points. Two qualifying panels within 70% of the largest mean excess are flagged unresolved. Review can override with a written reason.",
    paste0("Within-parent fits require at least ", min_parent, " cells. To support a split all clusters must have >=",
      min_child, " cells and >=3 positive markers with log2FC>=0.5, detection difference>=0.10 and BH P<0.05; at least one adjacent resolution must give ARI>=0.70. Unsupported splits are retained as diagnostic partitions only."),
    "Subgroup working labels use the two highest-ranked positive genes, with mitochondrial and ribosomal protein genes excluded from names. Manual review can name interpretable programmes. RNA expression alone does not establish malignancy or clonal identity."),
    file.path(out, "methods.txt"))
  writeLines(capture.output(sessionInfo()), file.path(out, "analysis_session.txt"))
  message("BROAD COMPLETE")
  quit()
}
broad <- read_tab("broad_cells.tsv")
stopifnot(setequal(broad$barcode, colnames(counts)), !anyDuplicated(broad$barcode))
ann <- apply_review(read_tab("broad_proposals.tsv"), arg("broad-review"), "cluster", "broad_label")
broad$broad_label <- ann$broad_label[match(broad$cluster, ann$cluster)]
write_tab(broad, "broad_cells.tsv")
write_tab(ann, "broad_annotations.tsv")
d <- read_tab("broad_dot.tsv")
d$broad_label <- ann$broad_label[match(d$cluster, ann$cluster)]
write_tab(d, "broad_dot.tsv")
results <- list()
markers <- list()
annotations <- list()
dots <- list()
states <- list()
sweeps <- list()
all_genes <- list()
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
    check <- c(multiple_clusters = n_clusters > 1L, adequate_size = all(sizes >= min_child), stable_resolution = any(f$sweep$ari_vs_selected[!f$sweep$selected] >=
      0.7), distinguishing_markers = all(t2$hits >= 3))
    supported <- all(check)
    status <- if (supported)
      "supported_partition" else "no_supported_split"
    reason <- if (supported)
      "Cluster size, adjacent-resolution agreement and positive-marker criteria met" else paste("Failed:", paste(names(check)[!check], collapse = ", "))
    top <- top_genes(t2$markers, cl)
    interpretable <- subset(t2$markers, !grepl("^(MT-|mt-|RPL[0-9]|RPS[0-9]|Rpl[0-9]|Rps[0-9])", gene))
    tag <- top_genes(interpretable, cl, 2)
    lab <- if (supported)
      paste0(parent, " | ", tag, " (", cl, ")") else rep(paste(parent, "| no supported split"), n_clusters)
    a <- data.frame(cluster = cl, subgroup_label = unname(lab), n_cells = sizes, source = if (supported)
      "marker_program" else "unsupported_partition", reason = reason, top_genes = unname(top), n_distinguishing_markers = t2$hits)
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
write_tab(data.frame(min_parent = min_parent, min_child = min_child, seed = seed), "subgroup_settings.tsv")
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
write_tab(rbind(read_tab("broad_sweep.tsv"), bind(sweeps)), "resolution_sweep.tsv")
refresh_sub_labels(arg("subgroup-review"))
message("SUBGROUPS COMPLETE")
