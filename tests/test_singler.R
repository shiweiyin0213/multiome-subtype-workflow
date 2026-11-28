#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "scripts", "cluster", "annotate_singler.R"))

test_singler <- function() {
  tmp <- tempfile("singler-test-")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dir.create(file.path(tmp, "analysis"), recursive = TRUE)
  dir.create(file.path(tmp, "qc"))
  dir.create(file.path(tmp, "out"))
  set.seed(23)
  genes <- paste0("GENE", 1:100)
  states <- rep(c("Alpha","Beta"), each = 8)
  cells <- paste0("lib-", 1:17)
  expr <- function(states) {
    result <- matrix(rpois(length(states)*100, 1), nrow = 100, dimnames = list(genes, NULL))
    for (i in seq_along(states)) {
      target <- if (states[i] == "Alpha") 1:20 else 21:40
      result[target,i] <- rpois(20, seq(8, 40, length.out = 20))
    }
    result
  }
  profile <- expr(states)
  colnames(profile) <- paste0("ref-", seq_along(states))
  ref <- SummarizedExperiment::SummarizedExperiment(assays = list(logcounts = log1p(profile)),
        colData = S4Vectors::DataFrame(label.main = states, label.fine = paste0(states, "_fine")))
  S4Vectors::metadata(ref)$species <- "human"
  ref_path <- file.path(tmp,"custom.rds")
  saveRDS(ref, ref_path)
  query <- cbind(expr(states), c(3,4,rep(0,98)))
  query <- rbind(query, unmatched = 7)
  colnames(query) <- cells
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(query, sparse = TRUE))
  saveRDS(obj, file.path(tmp, "qc","singlets.rds"))
  # Different table order and an unmatched-only cell exercise identity and abstention.
  writeLines(c("barcode",rev(cells)), file.path(tmp, "analysis","broad_cells.tsv"))
  opt <- single_args(c("--results",tmp,"--species","human","--reference",ref_path,"--out",file.path(tmp,"out")))
  annotate_singler(opt)
  tsv <- file.path(opt$out, "predictions.tsv")
  p <- read.delim(tsv, na.strings = "", stringsAsFactors = FALSE)
  m <- jsonlite::read_json(file.path(opt$out,"metadata.json"), simplifyVector = TRUE)
  stopifnot(identical(p$barcode,rev(cells)), p$status[1] == "insufficient_detected_genes", p$n_detected_shared_genes[1] == 2L,
            sum(p$raw_label[-1] == rev(states)) == length(states),
            sum(p$fine_raw_label[-1] == paste0(rev(states),"_fine")) == length(states),
            identical(m$shared_genes,100L), all(is.finite(p$score[-1])), !is.na(m$reference_md5))
  tiny <- ref
  rownames(tiny)[-c(1,2)] <- paste0("UNMATCHED",3:100)
  S4Vectors::metadata(tiny)$species <- "custom"
  tiny_path <- file.path(tmp,"tiny.rds")
  saveRDS(tiny, tiny_path)
  opt$reference <- tiny_path
  opt$species <- "custom"
  annotate_singler(opt)
  skipped <- read.delim(tsv)
  stopifnot(all(skipped$status == "insufficient_shared_genes"))
  opt$reference <- ref_path
  opt$species <- "mouse"
  err <- tryCatch({annotate_singler(opt); ""}, error = conditionMessage)
  stopifnot(grepl("reference species differs", err))
  opt$reference <- "auto"
  opt$species <- "zebrafish"
  annotate_singler(opt)
  skipped <- read.delim(tsv)
  stopifnot(all(skipped$status == "unsupported_species"), all(skipped$reason == "unsupported_species"))

  # Sparse feature collapsing uses preserved IDs, not invented Seurat symbol suffixes.
  x <- Matrix::Matrix(matrix(c(1,2,4,3,4,8), nrow = 3, dimnames = list(NULL,c("a","b"))), sparse = TRUE)
  matched <- match_query_genes(list(counts = x, ids = list(input_symbol = c("GENE1","GENE1","GENE2"))), ref,"human")
  stopifnot(identical(as.numeric(matched$test["GENE1",]),c(3,7)), identical(matched$n,2L))
  stopifnot(single_gene_id("ENSG00001.7") == "ENSG00001", single_gene_id("HLA-DQA1") == "HLA-DQA1")
}
test_singler()
cat("SingleR real fit, fine labels, raw counts, abstention, species and barcode tests passed.\n")
