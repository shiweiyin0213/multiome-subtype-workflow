# Module 0c: SCTransform + anchor integration across libraries, for BROAD cell classes only.
# (Liu et al. 2026 qc_clustering_integrated.Rmd, generalised; Hao et al. 2021 Seurat v4/v5.)
#
# Run per library first, then once jointly:
#   Rscript integrate_broad.R --samples samples.tsv --out OUT --task <sample>   (one job per library)
#   Rscript integrate_broad.R --samples samples.tsv --out OUT --task joint
# samples.tsv: columns sample, qc_rds   (qc_rds = qc_annotated.rds from qc_library.R)
# Optional: --regress percent.mt[,percent.rbc,...]  --nfeatures 3000  --res 3  --max-doublet-frac 0.5  --max-damaged-frac 0.5
#
# Removal rule (applied after integration): drop whole clusters (res 3) whose majority are doublets or damaged nuclei,
# then individual doublets and nuclei with <= 200 genes. Writes barcode_filter_audit.tsv.gz with a reason per nucleus.
# Do NOT use this integrated space to call subtypes when samples are different ages/conditions: integration
# removes the very differences between groups. Subtypes are found per group (run_clustering.py).
suppressPackageStartupMessages(library(Seurat))
a <- commandArgs(TRUE); get <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1] }
S <- read.delim(get("samples")); out <- get("out"); task <- get("task")
regress <- strsplit(get("regress", "percent.mt"), ",")[[1]]; nfeat <- as.integer(get("nfeatures", 3000)); res <- as.numeric(get("res", 3))
max_dbl <- as.numeric(get("max-doublet-frac", 0.5)); max_dmg <- as.numeric(get("max-damaged-frac", 0.5))
if (startsWith(normalizePath(out, mustWork = FALSE), normalizePath("~"))) stop("OUT is inside home; use a work/scratch path")
dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
sct_file <- function(id) file.path(out, "checkpoints", paste0(id, "_SCT.rds"))
options(future.globals.maxSize = 64 * 1024^3); set.seed(42)

if (task %in% S$sample) {
  stopifnot(requireNamespace("glmGamPoi", quietly = TRUE))
  x <- readRDS(S$qc_rds[S$sample == task]); x$source_barcode <- colnames(x); x$sample <- task
  DefaultAssay(x) <- "RNA"; for (nm in c(Reductions(x), Graphs(x))) x[[nm]] <- NULL
  x <- RenameCells(x, new.names = paste(task, x$source_barcode, sep = ":"))
  x <- SCTransform(x, method = "glmGamPoi", vars.to.regress = intersect(regress, colnames(x[[]])), verbose = FALSE)
  saveRDS(x, sct_file(task)); cat("SCT_DONE", task, ncol(x), "\n"); quit(save = "no")
}
stopifnot(task == "joint", all(file.exists(vapply(S$sample, sct_file, ""))))
obj <- setNames(lapply(S$sample, function(s) readRDS(sct_file(s))), S$sample)
feat <- SelectIntegrationFeatures(object.list = obj, nfeatures = nfeat)
obj <- PrepSCTIntegration(object.list = obj, anchor.features = feat)
anch <- FindIntegrationAnchors(object.list = obj, normalization.method = "SCT", anchor.features = feat)
x <- IntegrateData(anchorset = anch, normalization.method = "SCT"); rm(obj, anch); invisible(gc())
saveRDS(x, file.path(out, "checkpoints", "integrated_before_clustering.rds"))
DefaultAssay(x) <- "integrated"; x <- RunPCA(x, npcs = 50, verbose = FALSE) |> FindNeighbors(dims = 1:50, verbose = FALSE) |> FindClusters(resolution = res, verbose = FALSE)
m <- x[[]]; cl <- as.character(m$seurat_clusters)
dbl <- tapply(m$scDblFinder.class == "doublet", cl, mean); dmg <- tapply(m$cell_status == "damaged_cell", cl, mean)
bad <- names(which(dbl > max_dbl | dmg > max_dmg))
reason <- ifelse(cl %in% bad, "cluster_majority_doublet_or_damaged", ifelse(m$scDblFinder.class != "singlet", "individual_doublet",
                 ifelse(m$nFeature_RNA <= 200, "genes_le_200", "retained")))
aud <- data.frame(cell = colnames(x), sample = m$sample, cluster = cl, scDblFinder.class = m$scDblFinder.class, cell_status = m$cell_status,
                  nFeature_RNA = m$nFeature_RNA, nCount_RNA = m$nCount_RNA, percent.mt = m$percent.mt, reason = reason)
con <- gzfile(file.path(out, "barcode_filter_audit.tsv.gz"), "wt"); write.table(aud, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
print(table(aud$sample, aud$reason))
x <- subset(x, cells = aud$cell[reason == "retained"]) |> RunPCA(npcs = 50, verbose = FALSE) |> RunUMAP(dims = 1:50, verbose = FALSE)
saveRDS(x, file.path(out, "integrated_umap.rds"))
# export for the python modules: integrated PCs, UMAP, metadata, raw RNA counts
pcs <- Embeddings(x, "pca"); um <- Embeddings(x, "umap"); md <- x[[]]
write.table(data.frame(cell = rownames(pcs), pcs), gzfile(file.path(out, "pca.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(cell = rownames(um), um, md[rownames(um), c("sample", "nFeature_RNA", "nCount_RNA", "percent.mt")]),
            gzfile(file.path(out, "meta_umap.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
cnt <- do.call(cbind, lapply(Layers(x[["RNA"]], search = "counts"), function(l) LayerData(x, assay = "RNA", layer = l)))
cnt <- cnt[, colnames(x)]; Matrix::writeMM(cnt, file.path(out, "rna_counts.mtx")); system(paste("gzip -f", shQuote(file.path(out, "rna_counts.mtx"))))
writeLines(rownames(cnt), file.path(out, "rna_genes.txt")); writeLines(colnames(cnt), file.path(out, "rna_cells.txt"))
cat("INTEGRATION_DONE", ncol(x), "nuclei retained;", length(bad), "clusters removed\n")
