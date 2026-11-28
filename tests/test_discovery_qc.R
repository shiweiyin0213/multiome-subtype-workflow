#!/usr/bin/env Rscript
# Generated H5 fixture; this test exercises the QC entry point on an unfamiliar taxon.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
src <- file.path(dirname(normalizePath(script)), "..", "scripts", "cluster")
source(file.path(src, "discovery_doublets.R"))
source(file.path(src, "discovery_qc_sensitivity.R"))
root <- tempfile("qc-fixture-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)

mat <- Matrix::Matrix(rbind(c(1, 9, 0, 0), c(5, 3, 5, 0), c(4, 3, 5, 0)), sparse = TRUE)
dimnames(mat) <- list(c("ATP-A", "gene_1", "gene-1"), paste0("well", 1:4))
ids <- c("SPEC001", "SPEC002", "SPEC003")
h5 <- file.path(root, "plate.h5")
write_h5 <- function(path, matrix, ids = rownames(matrix)) {
  file <- hdf5r::H5File$new(path, "w")
  on.exit(file$close_all())
  group <- file$create_group("matrix")
  group[["data"]] <- matrix@x
  group[["indices"]] <- matrix@i
  group[["indptr"]] <- matrix@p
  group[["shape"]] <- dim(matrix)
  group[["barcodes"]] <- colnames(matrix)
  features <- group$create_group("features")
  features[["name"]] <- rownames(matrix)
  features[["id"]] <- ids
  features[["feature_type"]] <- rep("Gene Expression", length(ids))
}
write_h5(h5, mat, ids)

# Explicit annotation accepts a symbol or original stable ID. Report measured zero
# only for a cell with positive RNA and a feature universe containing mitochondria.
args <- list(h5 = h5, sample_id = "library", species = "example organism",
             min_features = 2, max_mt = 20, seed = 42L, platform = "plate", count_unit = "reads")
q <- do.call(fit_discovery_doublets, c(args, list(mt_genes = ids[1])))
stopifnot(q$mt$status == "assessed", identical(q$md$percent.mt, c(10, 60, 0, NA_real_)),
          identical(q$md$pass_mt, c(TRUE, FALSE, TRUE, FALSE)), all(q$md$scDblFinder.class == "not_assessed"),
          all(is.na(q$md$scDblFinder.score)))
z <- do.call(fit_discovery_doublets, c(args, list(mt_pattern = "^SPEC001$")))
stopifnot(identical(q$md, z$md))
z <- do.call(fit_discovery_doublets, args)
stopifnot(z$mt$status == "unavailable", all(is.na(z$md$percent.mt)), all(is.na(z$md$pass_mt)))
for (scenario in list(list(platform = "droplet", count_unit = "reads"),
                      list(platform = "plate", count_unit = "umi"),
                      list(platform = "unknown", count_unit = "umi"))) {
  untested <- do.call(fit_discovery_doublets, modifyList(args, scenario))
  stopifnot(all(untested$md$scDblFinder.class == "not_assessed"), all(is.na(untested$md$scDblFinder.score)))
}
for (species in c("human", "mouse", "unknown", "Danio rerio"))
  stopifnot(mitochondrial_features(mat, species)$status == "unavailable")
conventional <- mat
rownames(conventional) <- c("MT-CO1", "mt-Co1", "beta")
stopifnot(identical(which(mitochondrial_features(conventional, "Homo sapiens")$mask), 1L),
          identical(which(mitochondrial_features(conventional, "mouse")$mask), 2L),
          mitochondrial_features(conventional, "human", skip_mt = TRUE)$status == "skipped")
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(bad(mitochondrial_features(mat, "unknown", mt_genes = "absent")),
          bad(mitochondrial_features(mat, "unknown", mt_pattern = "^absent$")),
          bad(mitochondrial_features(mat, "unknown", mt_genes = "ATP-A", mt_pattern = "^ATP")),
          bad(mitochondrial_features(mat, "unknown", mt_pattern = "^ATP", skip_mt = TRUE)))

# Run the public QC script with the generic-count defaults. No doublet package is needed.
run <- function(out, extra = character(), input = h5) {
  cmd <- c(file.path(src, "discovery_qc.R"), "--sample", "library", "--h5", input, "--species", "example taxon",
           "--input-kind", "counts", "--out", out, "--min-features", "2", extra)
  log <- system2(file.path(R.home("bin"), "Rscript"), shQuote(cmd), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
  list(flow = read.delim(file.path(out, "qc_flow.tsv")),
       qc = read.delim(file.path(out, "qc_cells.tsv.gz"), check.names = FALSE),
       sensitivity = read.delim(file.path(out, "qc_threshold_sensitivity.tsv")),
       settings = read.delim(file.path(out, "qc_settings.tsv")),
       cells = readRDS(file.path(out, "singlets.rds"))[[]],
       features = readRDS(file.path(out, "singlets.rds"))[["RNA"]][[]])
}
first <- run(file.path(root, "unknown"))
stopifnot(first$settings$value[first$settings$key == "assay"] == "unknown",
          identical(first$flow$step, c("input_counts", "after_min_features", "mitochondrial_filter_not_assessed",
                                     "doublets_not_assessed", "retained_cells")),
          identical(first$flow$n, c(4L, 3L, 3L, 3L, 3L)), all(is.na(first$cells$percent.mt)),
          all(first$cells$scDblFinder.class == "not_assessed"), all(is.na(first$cells$scDblFinder.score)),
          identical(first$features$input_id, ids), identical(first$features$input_symbol, rownames(mat)),
          identical(rownames(first$features), c("ATP-A", "gene-1", "gene-1.1")))
sens <- first$sensitivity
stopifnot(nrow(sens) == 9L, sum(sens$removed_by_gate_n, na.rm = TRUE) == 1L,
          sens$status[sens$rule == "three_MAD_upper" & sens$metric == "percent.mt"] == "not_assessed",
          all(sens$removed_by_gate_n[sens$mode == "diagnostic"] == 0L))
file <- file.path(root, "mitochondria.txt")
writeLines(c("# matching feature ID", "", ids[1]), file)
second <- run(file.path(root, "annotated"), c("--platform", "plate", "--count-unit", "reads", "--mt-genes", file))
stopifnot(identical(second$flow$n, c(4L, 3L, 2L, 2L, 2L)), identical(second$cells$barcode, c("well1", "well3")),
          identical(second$cells$percent.mt, c(10, 0)),
          second$settings$value[second$settings$key == "mt_status"] == "assessed",
          second$sensitivity$removed_by_gate_n[second$sensitivity$rule == "at_or_above_max_mt"] == 1L,
          second$sensitivity$reference_n[second$sensitivity$rule == "three_MAD_upper" &
                                          second$sensitivity$metric == "percent.mt"] == 3L)
cat("Species-independent mitochondrial QC and plate/unknown retained-cell outputs passed.\n")

# The diagnostic rows never remove cells, even when a barcode exceeds the MAD cutoff.
md <- data.frame(sample = "capture", nCount_RNA = c(8, 9, 10, 11, 10000), nFeature_RNA = c(1, 3, 3, 4, 5),
                 percent.mt = c(2, 25, 5, 4, 1), pass_features = c(FALSE, TRUE, TRUE, TRUE, TRUE),
                 pass_mt = c(TRUE, FALSE, TRUE, TRUE, TRUE),
                 scDblFinder.class = c(NA, NA, "doublet", "singlet", "singlet"),
                 dropletqc_empty_candidate = c(NA, NA, NA, TRUE, FALSE),
                 dropletqc_high_confidence_empty = c(FALSE, FALSE, FALSE, TRUE, FALSE),
                 qc_disposition = c("low_features", "high_mitochondrial", "doublet", "empty_droplet", "retained"),
                 retained = c(FALSE, FALSE, FALSE, FALSE, TRUE))
s <- qc_threshold_sensitivity(md, 2, 20, TRUE, TRUE)
high_depth <- s[s$metric == "nCount_RNA" & s$rule == "three_MAD_upper", ]
stopifnot(identical(s$removed_by_gate_n[s$mode == "applied"], rep(1L, 4)),
          high_depth$flagged_n == 1L, high_depth$retained_flagged_n == 1L, high_depth$removed_by_gate_n == 0L,
          abs(high_depth$cutoff - expm1(median(log1p(md$nCount_RNA)) + 3 * mad(log1p(md$nCount_RNA)))) < 1e-10)

# Full droplet path when the Bioconductor doublet engine is installed.
if (requireNamespace("scDblFinder", quietly = TRUE)) {
  set.seed(29)
  n <- 450L
  lambda <- matrix(0.2, 600, n)
  for (group in 0:2) {
    rows <- seq_len(100) + 100 * group
    cells <- seq_len(150) + 150 * group
    lambda[rows, cells] <- 2
  }
  synthetic <- matrix(rpois(length(lambda), lambda), nrow = nrow(lambda))
  mixed <- synthetic[, 1:15] + synthetic[, 151:165]
  synthetic <- Matrix::Matrix(cbind(synthetic, mixed), sparse = TRUE)
  dimnames(synthetic) <- list(paste0("FEATURE", seq_len(nrow(synthetic))),
                              paste0("barcode", seq_len(ncol(synthetic))))
  droplet_h5 <- file.path(root, "droplets.h5")
  write_h5(droplet_h5, synthetic)
  d <- run(file.path(root, "droplet-fit"), c("--platform", "droplet", "--count-unit", "umi"), input = droplet_h5)
  stopifnot(all(is.na(d$cells$percent.mt)), all(d$cells$scDblFinder.class == "singlet"),
            all(is.finite(d$qc$scDblFinder.score)), identical(d$qc$retained, d$qc$scDblFinder.class == "singlet"),
            all(c("mitochondrial_filter_not_assessed", "after_scDblFinder_singlets", "retained_singlets") %in% d$flow$step),
            nrow(d$cells) > 0L)
  cat("Generated droplet-UMI library completed scDblFinder with mitochondrial assessment unavailable.\n")
}
