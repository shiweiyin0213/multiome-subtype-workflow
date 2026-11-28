# QC for one capture. --h5 supplies already-called 10x-format barcodes.
# --input-kind cellranger|cellbender; --assay whole-cell|nuclei; --species human|mouse.
# Optional --raw-h5 supplies a matching Cell Ranger raw matrix for an emptyDrops
# sensitivity check. The called whitelist defines the cohort. A raw-only matrix
# must undergo cell calling before this entry point.
# Optional --bam or --nuclear-fraction (TSV barcode,nuclear_fraction) supplies
# whole-cell DropletQC evidence; --damage-groups (TSV barcode,group) is optional.
args <- commandArgs(TRUE)
arg <- function(key, default = NULL) {
  i <- match(paste0("--", key), args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing argument for --", key)
  args[i + 1L]
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "discovery_doublets.R"))
source(file.path(dirname(normalizePath(script)), "discovery_droplets.R"))
h5 <- normalizePath(arg("h5"), mustWork = TRUE)
if (grepl("^raw[_.-]", basename(h5), ignore.case = TRUE)) stop("--h5 requires a called-barcode matrix")
sample_id <- arg("sample")
species <- match.arg(arg("species"), c("human", "mouse"))
assay <- match.arg(arg("assay"), c("whole-cell", "nuclei"))
input_kind <- match.arg(arg("input-kind", "cellranger"), c("cellranger", "cellbender"))
out <- arg("out")
stopifnot(length(out) == 1L, length(sample_id) == 1L, nzchar(sample_id))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
min_features <- as.numeric(arg("min-features", 200))
max_mt <- as.numeric(arg("max-mt", 20))
seed <- as.integer(arg("seed", 42))
cores <- as.integer(arg("cores", 4))
stopifnot(is.finite(min_features), min_features >= 0, is.finite(max_mt), max_mt > 0, max_mt <= 100,
          is.finite(seed), cores >= 1L)
bam <- arg("bam")
nf_path <- arg("nuclear-fraction")
groups <- arg("damage-groups")
if (!is.null(bam) && !is.null(nf_path)) stop("Choose one source of nuclear fractions")
if (!is.null(groups) && is.null(nf_path) && is.null(bam)) stop("--damage-groups needs nuclear fractions")
if (assay == "nuclei" && (!is.null(bam) || !is.null(nf_path))) stop("Damage model requires whole cells")
cache <- arg("doublet-cache")
cfg <- list(h5 = h5, md5 = unname(tools::md5sum(h5)), sample_id = sample_id, species = species,
            min_features = min_features, max_mt = max_mt, seed = seed)
if (!is.null(cache) && file.exists(cache)) {
  cached <- readRDS(cache)
  if (!identical(cached$settings, cfg)) stop("Doublet checkpoint input or settings differ")
  q <- cached$data
  rm(cached)
} else {
  q <- do.call(fit_discovery_doublets, cfg[setdiff(names(cfg), "md5")])
  if (!is.null(cache)) {
    dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(tmpdir = dirname(cache))
    saveRDS(list(settings = cfg, data = q), tmp, compress = FALSE)
    stopifnot(file.rename(tmp, cache))
  }
}
raw_path <- arg("raw-h5")
raw_status <- "Unfiltered droplets were not supplied. The analysis used the input barcode calls."
if (!is.null(raw_path)) {
  raw <- read_discovery_counts(raw_path)
  same_features <- identical(rownames(raw), rownames(q$counts))
  pos <- match(colnames(q$counts), colnames(raw))
  if (!same_features || anyNA(pos) || ncol(raw) <= ncol(q$counts)) stop("Raw/filtered features or barcodes disagree")
  delta <- raw[, pos, drop = FALSE] - q$counts
  if ((input_kind == "cellranger" && Matrix::nnzero(delta) > 0L) ||
      (input_kind == "cellbender" && any(delta@x < 0))) stop("Raw and called molecule counts disagree")
  set.seed(seed)
  e <- DropletUtils::emptyDrops(raw, lower = 100, niters = 10000)
  stopifnot(identical(rownames(e), colnames(raw)))
  q$md$emptyDrops_FDR <- e$FDR[pos]
  raw_status <- sprintf("The matched raw matrix contained %d droplets. In an independent emptyDrops sensitivity check, %d input barcodes had FDR <= 0.01. The provided calls defined the starting cohort.", ncol(raw), sum(e$FDR[pos] <= 0.01, na.rm = TRUE))
  rm(raw, e, delta)
}
droplets <- apply_discovery_droplets(q$md, q$counts, bam, nf_path, groups, assay, seed, cores)
md <- droplets$md
fit_ok <- md$pass_features & md$pass_mt
singlet <- fit_ok & !is.na(md$scDblFinder.class) & md$scDblFinder.class == "singlet"
md$retained <- singlet & !md$dropletqc_high_confidence_empty
md$qc_disposition <- "retained"
md$qc_disposition[!md$pass_features] <- "low_features"
md$qc_disposition[md$pass_features & !md$pass_mt] <- "high_mitochondrial"
md$qc_disposition[which(md$scDblFinder.class == "doublet")] <- "doublet"
md$qc_disposition[md$dropletqc_high_confidence_empty] <- "empty_droplet"
stopifnot(identical(md$retained, md$qc_disposition == "retained"), any(md$retained))
write_tsv <- function(x, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(md, file.path(out, "qc_cells.tsv.gz"))
flow <- data.frame(step = c(paste0("input_", input_kind, "_filtered"), "after_min_features",
                             "after_mitochondrial_filter", "after_scDblFinder_singlets", "retained_singlets"),
                   n = c(nrow(md), sum(md$pass_features), sum(fit_ok), sum(singlet), sum(md$retained)))
write_tsv(flow, file.path(out, "qc_flow.tsv"))
write_tsv(as.data.frame(table(md$qc_disposition), stringsAsFactors = FALSE), file.path(out, "qc_disposition.tsv"))
sample_methods <- arg("library-notes")
methods <- c(
  sprintf("%s used %d barcodes from the %s-filtered RNA matrix. Each barcode needed at least %d detected genes and less than %g%% mitochondrial UMIs.", sample_id, nrow(md), if (input_kind == "cellranger") "Cell Ranger" else "CellBender", min_features, max_mt),
  raw_status,
  if (input_kind == "cellranger") "RNA UMIs were used as counted. No ambient-RNA subtraction was applied." else "The input contains CellBender-corrected counts.",
  sprintf("scDblFinder used random artificial doublets within this capture and removed %d of %d quality-filtered barcodes.", sum(fit_ok & !singlet), sum(fit_ok)))
if (droplets$empty_status == "not_assessed") {
  methods <- c(methods, if (assay == "nuclei") "DropletQC whole-cell damage modelling was inapplicable to isolated nuclei." else "DropletQC required a sample-matched tagged GEX BAM or nuclear-fraction table. Neither was supplied, so droplet damage and residual empties were unassessed.")
} else {
  groups_tested <- sum(md$dropletqc_damage %in% c("cell", "damaged_cell"))
  methods <- c(methods, sprintf("DropletQC assessed %d of %d singlets with positive nuclear-fraction evidence. Its density model %s a separate low-fraction peak. The prespecified empty-droplet gate required a resolved density trough, a DropletQC empty call, nuclear fraction at most 0.05 and at most 1,000 UMIs. It removed %d singlets.", sum(!is.na(md$dropletqc_empty_candidate)), sum(singlet), if (droplets$density_resolved) "detected" else "did not detect", sum(md$dropletqc_high_confidence_empty)),
    sprintf("Damage models used %s and included %d barcodes in groups of at least 30 with informative UMI and nuclear-fraction variation. DropletQC flagged %d cells as potentially damaged. These calls remain available for review among the retained singlets.", droplets$damage_group_source, groups_tested, sum(md$dropletqc_damage == "damaged_cell")))
}
if (!is.null(sample_methods)) methods <- c(methods, readLines(sample_methods, warn = FALSE))
writeLines(methods, file.path(out, "methods.txt"))
settings <- c(sample = sample_id, h5 = h5, input_md5 = cfg$md5, input_kind = input_kind,
              species = species, assay = assay, min_features = min_features, max_mt = max_mt, seed = seed, cores = cores,
              raw_h5 = if (is.null(raw_path)) "none" else raw_path,
              nuclear_fraction_tsv = if (is.null(nf_path)) "none" else nf_path,
              bam = if (is.null(bam)) "none" else bam, empty_status = droplets$empty_status,
              density_resolved = droplets$density_resolved, damage_status = droplets$damage_status,
              damage_groups = droplets$damage_group_source, scDblFinder_version = as.character(packageVersion("scDblFinder")),
              xgboost_version = as.character(packageVersion("xgboost")))
write_tsv(data.frame(key = names(settings), value = unname(settings)), file.path(out, "qc_settings.tsv"))
kept <- md[md$retained, , drop = FALSE]
s <- Seurat::CreateSeuratObject(counts = q$counts[, kept$barcode, drop = FALSE], project = sample_id,
                                min.cells = 0, min.features = 0, meta.data = kept)
m <- SeuratObject::LayerData(s, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(s), kept$barcode), all(Matrix::colSums(m) == kept$nCount_RNA),
          all(Matrix::colSums(m > 0) == kept$nFeature_RNA), all(s$scDblFinder.class == "singlet"))
tmp <- tempfile(tmpdir = out)
saveRDS(s, tmp)
stopifnot(file.rename(tmp, file.path(out, "singlets.rds")))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
print(flow)
