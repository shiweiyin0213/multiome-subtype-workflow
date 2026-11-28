# QC for one capture or collection of wells. --h5 supplies a called-cell matrix.
# --input-kind cellranger|cellbender|counts; --platform droplet|plate|unknown;
# --count-unit umi|reads|unknown; --assay whole-cell|nuclei|unknown; --species TAXON.
# Set mitochondrial annotation with --mt-genes FILE or --mt-pattern REGEX, or
# bypass it with --skip-mt. Unavailable mitochondrial metrics are exported as NA.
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
source(file.path(dirname(normalizePath(script)), "discovery_qc_sensitivity.R"))
h5 <- normalizePath(arg("h5"), mustWork = TRUE)
if (grepl("^raw[_.-]", basename(h5), ignore.case = TRUE)) stop("--h5 requires a called-barcode matrix")
sample_id <- arg("sample")
species <- trimws(arg("species", "unknown"))
if (!nzchar(species)) stop("Supply a species name, other, or unknown")
assay <- match.arg(arg("assay", "unknown"), c("whole-cell", "nuclei", "unknown"))
input_kind <- match.arg(arg("input-kind", "cellranger"), c("cellranger", "cellbender", "counts"))
platform <- match.arg(arg("platform", if (input_kind == "counts") "unknown" else "droplet"),
                      c("droplet", "plate", "unknown"))
count_unit <- match.arg(arg("count-unit", if (input_kind == "counts") "unknown" else "umi"),
                        c("umi", "reads", "unknown"))
assess_doublets <- platform == "droplet" && count_unit == "umi"
mt_gene_file <- arg("mt-genes")
mt_pattern <- arg("mt-pattern")
skip_mt <- "--skip-mt" %in% args
if (sum(c(!is.null(mt_gene_file), !is.null(mt_pattern), skip_mt)) > 1L)
  stop("Choose one of --mt-genes, --mt-pattern, or --skip-mt")
mt_genes <- NULL
if (!is.null(mt_gene_file)) {
  lines <- trimws(readLines(mt_gene_file, warn = FALSE))
  mt_genes <- sort(unique(lines[nzchar(lines) & !startsWith(lines, "#")]))
  if (!length(mt_genes)) stop("--mt-genes must contain at least one gene symbol or ID")
}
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
raw_path <- arg("raw-h5")
if (!assess_doublets && any(!vapply(list(bam, nf_path, groups, raw_path), is.null, logical(1))))
  stop("Droplet-only QC inputs require --platform droplet and --count-unit umi")
if (!is.null(bam) && !is.null(nf_path)) stop("Choose one source of nuclear fractions")
if (!is.null(groups) && is.null(nf_path) && is.null(bam)) stop("--damage-groups needs nuclear fractions")
if (assay != "whole-cell" && (!is.null(bam) || !is.null(nf_path))) stop("Damage model requires a confirmed whole-cell assay")
cache <- arg("doublet-cache")
cfg <- list(h5 = h5, md5 = unname(tools::md5sum(h5)), sample_id = sample_id, species = species,
            min_features = min_features, max_mt = max_mt, seed = seed)
# Preserve compatibility with existing human/mouse, droplet-UMI checkpoints.
if (platform != "droplet") cfg$platform <- platform
if (count_unit != "umi") cfg$count_unit <- count_unit
if (!is.null(mt_genes)) cfg$mt_genes <- mt_genes
if (!is.null(mt_pattern)) cfg$mt_pattern <- mt_pattern
if (skip_mt) cfg$skip_mt <- TRUE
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
if (is.null(q$mt)) q$mt <- mitochondrial_features(q$counts, species, mt_genes, mt_pattern, skip_mt)
measured_mt <- q$mt$status == "assessed"
if (!measured_mt) message("Mitochondrial fraction ", q$mt$status, " (", q$mt$source,
                          "). Continuing with gene-count QC.")
raw_status <- if (assess_doublets) "Unfiltered droplets were not supplied. The analysis used the input cell calls." else
  "The input matrix defined the starting cells."
if (!is.null(raw_path)) {
  raw <- read_discovery_counts(raw_path)
  same_features <- identical(rownames(raw), rownames(q$counts))
  pos <- match(colnames(q$counts), colnames(raw))
  if (!same_features || anyNA(pos) || ncol(raw) <= ncol(q$counts)) stop("Raw/filtered features or barcodes disagree")
  delta <- raw[, pos, drop = FALSE] - q$counts
  if ((input_kind != "cellbender" && Matrix::nnzero(delta) > 0L) ||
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
fit_ok <- md$pass_features & (is.na(md$pass_mt) | md$pass_mt)
after_doublets <- fit_ok
if (assess_doublets) after_doublets <- fit_ok & md$scDblFinder.class %in% "singlet"
md$retained <- after_doublets & !md$dropletqc_high_confidence_empty
md$qc_disposition <- "retained"
md$qc_disposition[!md$pass_features] <- "low_features"
md$qc_disposition[which(md$pass_features & !md$pass_mt)] <- "high_mitochondrial"
md$qc_disposition[which(md$scDblFinder.class == "doublet")] <- "doublet"
md$qc_disposition[md$dropletqc_high_confidence_empty] <- "empty_droplet"
stopifnot(identical(md$retained, md$qc_disposition == "retained"), any(md$retained))
write_tsv <- function(x, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(md, file.path(out, "qc_cells.tsv.gz"))
flow <- data.frame(
  step = c(if (input_kind == "counts") "input_counts" else paste0("input_", input_kind, "_filtered"),
           "after_min_features", if (measured_mt) "after_mitochondrial_filter" else "mitochondrial_filter_not_assessed",
           if (assess_doublets) "after_scDblFinder_singlets" else "doublets_not_assessed",
           if (assess_doublets) "retained_singlets" else "retained_cells"),
  n = c(nrow(md), sum(md$pass_features), sum(fit_ok), sum(after_doublets), sum(md$retained)))
write_tsv(flow, file.path(out, "qc_flow.tsv"))
write_tsv(qc_threshold_sensitivity(md, min_features, max_mt, measured_mt, assess_doublets),
          file.path(out, "qc_threshold_sensitivity.tsv"))
write_tsv(as.data.frame(table(md$qc_disposition), stringsAsFactors = FALSE), file.path(out, "qc_disposition.tsv"))
sample_methods <- arg("library-notes")
input_label <- switch(input_kind, cellranger = "Cell Ranger-filtered RNA matrix",
                      cellbender = "CellBender-filtered RNA matrix", counts = "RNA count matrix")
mt_details <- if (measured_mt)
  sprintf("The mitochondrial feature set matched %d features using %s. The mitochondrial fraction threshold was strictly below %g%% of total RNA counts.",
          sum(q$mt$mask), q$mt$source, max_mt) else
  sprintf("Mitochondrial assessment was %s (%s). The mitochondrial gate was skipped and percent.mt is unavailable.",
          q$mt$status, q$mt$source)
methods <- c(
  sprintf("%s started with %d cells from the %s. Each retained cell had positive RNA counts and at least %d detected genes.",
          sample_id, nrow(md), input_label, min_features), mt_details, raw_status,
  if (input_kind == "cellbender") "The input contains CellBender-corrected counts." else
    "QC used the supplied counts without ambient-RNA subtraction.",
  if (assess_doublets) sprintf("scDblFinder used random artificial doublets within this capture and removed %d of %d quality-filtered cells.",
                              sum(fit_ok & !after_doublets), sum(fit_ok)) else
    sprintf("Droplet doublet detection was unassessed for all %d quality-filtered cells (platform %s, count unit %s).",
            sum(fit_ok), platform, count_unit))
if (droplets$empty_status == "not_assessed") {
  methods <- c(methods,
    if (!assess_doublets) "The droplet-specific empty and damage models require droplet UMI data."
    else if (assay == "nuclei") "DropletQC whole-cell damage modelling was inapplicable to isolated nuclei."
    else if (assay == "unknown") "The capture type was unknown, so whole-cell empty-droplet and damage models were unassessed."
    else "DropletQC requires a sample-matched tagged GEX BAM or nuclear-fraction table. Both were unavailable, so droplet damage and residual empties were unassessed.")
} else {
  groups_tested <- sum(md$dropletqc_damage %in% c("cell", "damaged_cell"))
  methods <- c(methods, sprintf("DropletQC assessed %d of %d singlets with positive nuclear-fraction evidence. Its density model %s a separate low-fraction peak. The prespecified empty-droplet gate required a resolved density trough, a DropletQC empty call, nuclear fraction at most 0.05 and at most 1,000 UMIs. It removed %d singlets.", sum(!is.na(md$dropletqc_empty_candidate)), sum(after_doublets), if (droplets$density_resolved) "detected" else "did not detect", sum(md$dropletqc_high_confidence_empty)),
    sprintf("Damage models used %s and included %d barcodes in groups of at least 30 with informative UMI and nuclear-fraction variation. DropletQC flagged %d cells as potentially damaged. These calls remain available for review among the retained singlets.", droplets$damage_group_source, groups_tested, sum(md$dropletqc_damage == "damaged_cell")))
}
methods <- c(methods, "The sensitivity table compares sequential QC removals with three scaled median absolute deviations from the capture median. The library-size and gene-count calculations use log1p values and report cutoffs in original count units. Mitochondrial percentages use the upper tail. Only the declared QC gates determine retention.")
if (!is.null(sample_methods)) methods <- c(methods, readLines(sample_methods, warn = FALSE))
writeLines(methods, file.path(out, "methods.txt"))
settings <- c(sample = sample_id, h5 = h5, input_md5 = cfg$md5, input_kind = input_kind,
              species = species, assay = assay, platform = platform, count_unit = count_unit,
              mt_status = q$mt$status, mt_source = q$mt$source, mt_feature_count = sum(q$mt$mask),
              mt_gene_file = if (is.null(mt_gene_file)) "none" else mt_gene_file,
              doublet_status = if (assess_doublets) "assessed" else "not_assessed",
              min_features = min_features, max_mt = max_mt, seed = seed, cores = cores,
              raw_h5 = if (is.null(raw_path)) "none" else raw_path,
              nuclear_fraction_tsv = if (is.null(nf_path)) "none" else nf_path,
              bam = if (is.null(bam)) "none" else bam, empty_status = droplets$empty_status,
              density_resolved = droplets$density_resolved, damage_status = droplets$damage_status,
              damage_groups = droplets$damage_group_source, scDblFinder_version = if (assess_doublets) as.character(packageVersion("scDblFinder")) else NA_character_,
              xgboost_version = if (assess_doublets) as.character(packageVersion("xgboost")) else NA_character_)
write_tsv(data.frame(key = names(settings), value = unname(settings)), file.path(out, "qc_settings.tsv"))
kept <- md[md$retained, , drop = FALSE]
features <- discovery_feature_names(q$counts)
retained_counts <- q$counts[, kept$barcode, drop = FALSE]
rownames(retained_counts) <- features$feature
s <- Seurat::CreateSeuratObject(counts = retained_counts, project = sample_id,
                                min.cells = 0, min.features = 0, meta.data = kept)
rownames(features) <- features$feature
s[["RNA"]] <- SeuratObject::AddMetaData(s[["RNA"]], features[, c("input_feature", "input_symbol", "input_id")])
write_tsv(features, file.path(out, "qc_feature_names.tsv.gz"))
m <- SeuratObject::LayerData(s, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(s), kept$barcode), all(Matrix::colSums(m) == kept$nCount_RNA),
          all(Matrix::colSums(m > 0) == kept$nFeature_RNA), all(s$scDblFinder.class == (if (assess_doublets) "singlet" else "not_assessed")))
tmp <- tempfile(tmpdir = out)
saveRDS(s, tmp)
stopifnot(file.rename(tmp, file.path(out, "singlets.rds")))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
print(flow)
