# Infer broad, within-library groups for the damage model when types are unavailable.
qc_damage_groups <- function(counts, seed) {
  rownames(counts) <- discovery_feature_names(counts)$feature
  s <- Seurat::CreateSeuratObject(counts = counts)
  s <- Seurat::NormalizeData(s, verbose = FALSE)
  s <- Seurat::FindVariableFeatures(s, nfeatures = 2000, verbose = FALSE)
  s <- Seurat::ScaleData(s, verbose = FALSE)
  k <- min(20L, ncol(s) - 2L, length(SeuratObject::VariableFeatures(s)) - 2L)
  if (k < 2L) stop("Too few cells or variable features to infer damage-model groups")
  s <- Seurat::RunPCA(s, npcs = k, seed.use = seed, verbose = FALSE)
  s <- Seurat::FindNeighbors(s, dims = seq_len(k), k.param = min(20L, ncol(s) - 1L), verbose = FALSE)
  s <- Seurat::FindClusters(s, resolution = 0.3, random.seed = seed, verbose = FALSE)
  setNames(as.character(SeuratObject::Idents(s)), colnames(s))
}

keyed_input <- function(path, field, sample_id) {
  tab <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("barcode", field) %in% names(tab)) || anyNA(tab$barcode) || anyDuplicated(tab$barcode)) {
    stop("Expect one row per barcode with columns barcode and ", field, ": ", path)
  }
  if ("sample" %in% names(tab) && !all(tab$sample == sample_id)) stop("Mismatched sample in ", path)
  setNames(tab[[field]], tab$barcode)
}

apply_discovery_droplets <- function(md, counts, bam, nf_path, groups_path, assay, seed, cores) {
  md$nuclear_fraction <- NA_real_
  md$dropletqc_empty_candidate <- NA
  md$dropletqc_high_confidence_empty <- FALSE
  md$dropletqc_damage <- "not_assessed"
  md$dropletqc_group <- NA_character_
  result <- list(md = md, empty_status = "not_assessed", damage_status = "not_assessed",
                 density_resolved = NA, damage_group_source = "none")
  if (is.null(bam) && is.null(nf_path)) return(result)
  if (assay != "whole-cell") stop("DropletQC whole-cell modelling requires a whole-cell capture")
  if (!is.null(nf_path)) {
    nf <- keyed_input(nf_path, "nuclear_fraction", unique(md$sample))
  } else {
    f <- DropletQC::nuclear_fraction_tags(bam = bam, bam_index = paste0(bam, ".bai"),
                                         barcodes = md$barcode, cores = cores, tiles = 200)
    nf <- setNames(f$nuclear_fraction, rownames(f))
  }
  if (!is.numeric(nf) || any(nf < 0 | nf > 1, na.rm = TRUE)) stop("Invalid nuclear fractions")
  md$nuclear_fraction <- unname(nf[md$barcode])
  # DropletQC encodes zero tagged reads as zero. Leave these unassessed, because a
  # zero without separate coverage cannot distinguish no intronic reads from no reads.
  eligible <- which(md$scDblFinder.class == "singlet" & is.finite(md$nuclear_fraction) &
                    md$nuclear_fraction > 0)
  if (length(eligible) < 30L || length(unique(md$nuclear_fraction[eligible])) < 3L) {
    stop("Insufficient barcode-matched nuclear fractions for the model. Check BAM or fractions.")
  }
  barcodes <- md$barcode[eligible]
  x <- data.frame(nf = md$nuclear_fraction[eligible], umi = md$nCount_RNA[eligible], row.names = barcodes)
  problems <- character()
  ed <- withCallingHandlers(DropletQC::identify_empty_drops(x),
                            warning = function(w) problems <<- c(problems, conditionMessage(w)))
  stopifnot(identical(rownames(ed), barcodes), all(ed$cell_status %in% c("cell", "empty_droplet")))
  resolved <- !any(grepl("Could not detect more than one peak", problems, fixed = TRUE))
  md$dropletqc_empty_candidate[eligible] <- ed$cell_status == "empty_droplet"
  confident <- resolved & ed$cell_status == "empty_droplet" & x$nf <= 0.05 & x$umi <= 1000
  md$dropletqc_high_confidence_empty[eligible] <- confident
  md$dropletqc_damage[eligible[confident]] <- "empty_droplet"
  testing <- eligible[!confident]
  if (length(testing) > 0L) {
    grp <- if (!is.null(groups_path)) keyed_input(groups_path, "group", unique(md$sample)) else
      qc_damage_groups(counts[, md$barcode[testing], drop = FALSE], seed)
    md$dropletqc_group[testing] <- as.character(grp[md$barcode[testing]])
    # Fit each eligible group on its own to preserve unavailable/small group statuses.
    set.seed(seed)
    for (ids in split(testing, md$dropletqc_group[testing])) {
      if (length(ids) < 30L || length(unique(md$nuclear_fraction[ids])) < 3L ||
          length(unique(md$nCount_RNA[ids])) < 3L) next
      model_input <- data.frame(nf = md$nuclear_fraction[ids], umi = md$nCount_RNA[ids],
                                cell_status = "cell", cell_type = md$dropletqc_group[ids],
                                row.names = md$barcode[ids])
      dc <- DropletQC::identify_damaged_cells(model_input, verbose = FALSE, output_plots = FALSE)$df
      stopifnot(identical(rownames(dc), rownames(model_input)), all(dc$cell_status %in% c("damaged_cell", "cell")))
      md$dropletqc_damage[ids] <- as.character(dc$cell_status)
    }
  }
  result$md <- md
  result$empty_status <- "assessed_on_matched_singlets"
  result$damage_status <- if (any(md$dropletqc_damage %in% c("cell", "damaged_cell"))) "flag_only" else "insufficient_groups"
  result$density_resolved <- resolved
  result$damage_group_source <- if (is.null(groups_path)) "within-library RNA graph clusters, resolution 0.3" else groups_path
  result
}
