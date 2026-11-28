# Module 4: independent checks of the groups. Each check uses a DIFFERENT gene source from the one that named the groups.
#
# Rscript validate.R --in r_in --out r_out [--steps metaneighbor,hicat,singler] [--exclude-genes file]
#   [--panels panels.tsv] [--ref-dir ref_in --ref-label-col label]
# r_in  : counts.mtx.gz (genes x cells), genes.txt, meta.tsv (cell, group, label)   <- select_cohort.py export
# ref_in: same layout for a reference dataset (SingleR); its meta.tsv needs the --ref-label-col column
#
# metaneighbor: MetaNeighborUS across groups (study = group, type = label) on variable genes, once with all variable
#               genes and once with panel genes + excluded genes removed. AUROC 0.5 = chance; a group "replicates" if its
#               best match in every other group is the same-named group with AUROC >= 0.80 (one_vs_best >= 0.60).
# hicat       : scrattch.hicat consensus clustering (100 x 80%) per group at de.score 150 and 80 -> co-clustering matrix
#               and ARI vs the labels. Optional; needs scrattch.hicat (GitHub AllenInstitute/scrattch.hicat).
# singler     : SingleR per cell against a reference (e.g. origin classes). Optional.
suppressPackageStartupMessages({library(Matrix); library(data.table)})
a <- commandArgs(TRUE); get <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1] }
ind <- get("in"); out <- get("out"); steps <- strsplit(get("steps", "metaneighbor"), ",")[[1]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rd <- function(d) { X <- as(readMM(file.path(d, "counts.mtx.gz")), "CsparseMatrix"); rownames(X) <- readLines(file.path(d, "genes.txt"))
  m <- fread(file.path(d, "meta.tsv")); colnames(X) <- m$cell; list(X = X, m = m) }
D <- rd(ind); X <- D$X; meta <- D$m
tech <- grepl("^(mt-|MT-|Rp[ls][0-9]|RP[LS][0-9]|Hb[ab]-|HB[AB][0-9]|Gm[0-9])|Rik$", rownames(X))
excl <- if (!is.null(get("exclude-genes"))) readLines(get("exclude-genes")) else character(0)
pan <- if (!is.null(get("panels"))) unique(fread(get("panels"))$gene) else character(0)
logn <- function(X) { s <- Matrix::colSums(X); s[s == 0] <- 1; Y <- X %*% Diagonal(x = 1e4 / s); Y@x <- log1p(Y@x); dimnames(Y) <- dimnames(X); Y }

if ("metaneighbor" %in% steps) {
  suppressPackageStartupMessages({library(MetaNeighbor); library(SummarizedExperiment)})
  keep <- !tech & !(rownames(X) %in% excl)
  se <- SummarizedExperiment(assays = list(logcounts = logn(X[keep, ])), colData = DataFrame(study = meta$group, type = meta$label))
  vg <- variableGenes(dat = se, exp_labels = se$study)
  for (nm in c("variable_genes", "variable_minus_panels")) {
    g <- if (nm == "variable_genes") vg else setdiff(vg, pan)
    au <- MetaNeighborUS(var_genes = g, dat = se, study_id = se$study, cell_type = se$type, fast_version = TRUE)
    ob <- MetaNeighborUS(var_genes = g, dat = se, study_id = se$study, cell_type = se$type, fast_version = TRUE, one_vs_best = TRUE, symmetric_output = FALSE)
    fwrite(data.table(row = rownames(au), au), file.path(out, paste0("metaneighbor_auroc_", nm, ".tsv")), sep = "\t")
    fwrite(data.table(row = rownames(ob), ob), file.path(out, paste0("metaneighbor_one_vs_best_", nm, ".tsv")), sep = "\t")
    cat("MetaNeighbor", nm, length(g), "genes\n"); print(round(au, 2))
  }
}
if ("hicat" %in% steps) {
  suppressPackageStartupMessages(library(scrattch.hicat))
  res <- list()
  for (g in unique(meta$group)) for (th in c(150, 80)) {
    cells <- meta$cell[meta$group == g]; cnt <- X[!tech & !(rownames(X) %in% excl), cells]; cnt <- cnt[rowSums(cnt > 0) >= 3, ]
    p <- de_param(padj.th = 0.01, lfc.th = 1, low.th = 1, q1.th = 0.4, q.diff.th = 0.7, de.score.th = th, min.cells = 10)
    set.seed(1); cons <- run_consensus_clust(norm.dat = logCPM(cnt), counts = cnt, niter = 100, sample.frac = 0.8, de.param = p,
                                             output_dir = file.path(out, paste0("hicat_", g, "_de", th)), mc.cores = 1, dim.method = "pca", override = TRUE)
    cl <- setNames(as.character(cons$cl.result$cl[cells]), cells)
    res[[paste(g, th)]] <- data.table(cell = cells, group = g, de_score_th = th, hicat = cl, label = meta$label[match(cells, meta$cell)])
    cat("hicat", g, "de", th, "k =", length(unique(cl)), "\n")
  }
  H <- rbindlist(res); fwrite(H, file.path(out, "hicat_assignments.tsv"), sep = "\t")
  if (requireNamespace("mclust", quietly = TRUE)) print(H[, .(ARI = mclust::adjustedRandIndex(hicat, label)), by = .(group, de_score_th)])
}
if ("singler" %in% steps) {
  suppressPackageStartupMessages({library(SingleR); library(SingleCellExperiment); library(scuttle)})
  R <- rd(get("ref-dir")); lc <- get("ref-label-col", "label"); cg <- intersect(rownames(X), rownames(R$X))
  qry <- logNormCounts(SingleCellExperiment(list(counts = X[cg, ]))); ref <- logNormCounts(SingleCellExperiment(list(counts = R$X[cg, ])))
  ref <- aggregateReference(ref, labels = R$m[[lc]], ncenters = 50)
  r <- SingleR(test = qry, ref = ref, labels = ref$label, de.method = "classic")
  sc <- r$scores; best <- apply(sc, 1, max); second <- apply(sc, 1, function(v) sort(v, decreasing = TRUE)[2])
  fwrite(data.table(cell = colnames(X), label = meta$label, group = meta$group, singler = r$pruned.labels, margin = best - second),
         file.path(out, "singler_calls.tsv"), sep = "\t"); print(table(meta$label, r$pruned.labels, useNA = "ifany"))
}
cat("VALIDATE_DONE\n")
