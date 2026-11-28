# Module 0b: per-library QC after CellBender (Liu et al. 2026 qc_clustering_integrated.Rmd, generalised).
#
# Rscript qc_library.R --h5 cellbender_filtered.h5 --sample S --out OUT \
#   [--species auto|mouse|human] [--input-kind cellbender|10x] [--python python3] \
#   [--min-features 200] [--min-cells 3] [--max-mt 10] \
#   [--bam possorted_genome_bam.bam] [--rescue-genes Hba-a1,Hbb-bs] [--cores 8]
#
# Steps: CreateSeuratObject(min.cells, min.features) -> percent.mt / percent.rbc filter mt < max-mt ->
#   preclustering (2,000 HVG, regress percent.mt, 50 PCs, res 3) -> scDblFinder(cluster = FALSE) ->
#   DropletQC nuclear fraction (only with --bam) -> identify_empty_drops -> identify_damaged_cells.
# Nothing is removed for doublets / damage here: they are only flagged. Removal happens after integration,
# per cluster (integrate_broad.R), because single-nucleus damage calls are noisy.
# Outputs: OUT/qc_annotated.rds, OUT/qc_barcodes.tsv.gz, OUT/qc_summary.tsv, OUT/*.png
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
a <- commandArgs(TRUE); get <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1] }
h5 <- get("h5"); sample <- get("sample"); out <- get("out")
stopifnot(!is.null(h5), !is.null(sample), !is.null(out), file.exists(h5))
if (startsWith(normalizePath(out, mustWork = FALSE), normalizePath("~"))) stop("OUT is inside home; use a work/scratch path")
min_feat <- as.numeric(get("min-features", 200)); min_cells <- as.numeric(get("min-cells", 3))
max_mt <- as.numeric(get("max-mt", 10)); bam <- get("bam"); cores <- as.integer(get("cores", 8))
rescue <- if (is.null(get("rescue-genes"))) character(0) else strsplit(get("rescue-genes"), ",")[[1]]
dir.create(out, recursive = TRUE, showWarnings = FALSE); set.seed(42)
input_kind <- match.arg(get("input-kind", "cellbender"), c("cellbender", "10x"))
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
router <- file.path(script_dir, "..", "select_references.py")
species <- system2(get("python", "python3"),
                   shQuote(c(router, "--h5", h5, "--species", get("species", "auto"),
                             "--out", file.path(out, "species.json"), "--print-species")), stdout = TRUE)
if (!is.null(attr(species, "status")) || length(species) != 1 || !species %in% c("human", "mouse"))
  stop("RNA species could not be resolved. See the species check above.")
mt_pat <- if (species == "mouse") "^mt-" else "^MT-"
rbc_pat <- if (species == "mouse") "^Hb[ab]-" else "^HB(A1|A2|B|D|E1|G1|G2|M|Q1|Z)$"

m <- if (input_kind == "cellbender") scCustomize::Read_CellBender_h5_Mat(file_name = h5) else Seurat::Read10X_h5(h5)
if (is.list(m)) {
  if (!"Gene Expression" %in% names(m)) stop("No unique Gene Expression matrix for RNA QC.")
  m <- m[["Gene Expression"]]
}
x <- CreateSeuratObject(counts = m, min.cells = min_cells, min.features = min_feat, project = sample)
x <- PercentageFeatureSet(x, pattern = mt_pat, col.name = "percent.mt")
x <- PercentageFeatureSet(x, pattern = rbc_pat, col.name = "percent.rbc")
if (!any(grepl(mt_pat, rownames(x)))) stop("no mitochondrial genes match ", mt_pat, " - wrong --species?")
n_in <- ncol(m); n_created <- ncol(x)
ggsave(file.path(out, "1_violin_before_mt.png"), VlnPlot(x, c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.01), width = 8, height = 5)
x <- subset(x, subset = percent.mt < max_mt)

x <- NormalizeData(x, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
x <- ScaleData(x, vars.to.regress = "percent.mt", verbose = FALSE) |> RunPCA(npcs = 50, verbose = FALSE)
x <- FindNeighbors(x, dims = 1:50, verbose = FALSE) |> FindClusters(resolution = 3, verbose = FALSE) |> RunUMAP(dims = 1:50, verbose = FALSE)

sce <- scDblFinder::scDblFinder(as.SingleCellExperiment(x), clusters = FALSE)
x$scDblFinder.class <- sce$scDblFinder.class; x$scDblFinder.score <- sce$scDblFinder.score

x$cell_status <- "not_assessed"
if (!is.null(bam)) {
  stopifnot(file.exists(bam))
  nf <- DropletQC::nuclear_fraction_tags(bam = bam, barcodes = colnames(x), cores = cores, tiles = 100, verbose = FALSE)
  x$nuclear_fraction_droplet_qc <- nf[colnames(x), 1]
  ed <- DropletQC::identify_empty_drops(nf_umi = data.frame(nf = x$nuclear_fraction_droplet_qc, umi = x$nCount_RNA),
                                        nf_rescue = 0, umi_rescue = 0)
  if (length(rescue)) {   # low-RNA cell types (e.g. erythroid) look like empty drops; keep them as cells
    rr <- intersect(rescue, rownames(x)); hit <- Matrix::colSums(GetAssayData(x, layer = "counts")[rr, , drop = FALSE] > 0) >= 2
    ed$cell_status[hit & ed$cell_status == "empty_droplet"] <- "cell"
  }
  ed$cell_type <- as.character(Idents(x))
  dc <- DropletQC::identify_damaged_cells(ed, verbose = FALSE, output_plots = FALSE)
  dcd <- if (is.data.frame(dc)) dc else dc[[1]]          # return type differs between DropletQC versions
  stopifnot(nrow(dcd) == ncol(x)); x$cell_status <- as.character(dcd$cell_status)
}
md <- x[[]]; md$barcode <- colnames(x)
con <- gzfile(file.path(out, "qc_barcodes.tsv.gz"), "wt"); write.table(md, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
s <- data.frame(sample = sample, species = species, input_kind = input_kind, input_barcodes = n_in,
                cellbender_barcodes = if (input_kind == "cellbender") n_in else NA_integer_,
                after_min_features = n_created, after_mt = ncol(x),
                doublets = sum(x$scDblFinder.class == "doublet"), damaged = sum(x$cell_status == "damaged_cell"),
                empty = sum(x$cell_status == "empty_droplet"), median_genes = median(x$nFeature_RNA), median_mt = median(x$percent.mt))
write.table(s, file.path(out, "qc_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(s)
ggsave(file.path(out, "2_umap_qc.png"), DimPlot(x, group.by = c("scDblFinder.class", "cell_status")), width = 11, height = 5)
saveRDS(x, file.path(out, "qc_annotated.rds")); cat("QC_DONE\n")
