#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Matrix))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "scripts", "cluster", "expression_panel_review.R"))
cells <- paste0("c", 1:100)
group <- rep(c("0", "1"), each = 50)
genes <- c("a1", "a2", "a3", "b1", "b2", "b3", "nonpanel")
counts <- Matrix(0, nrow = length(genes), ncol = 100, sparse = TRUE, dimnames = list(genes, cells))
counts[1:3, 1:40] <- 1
counts[4:6, 51:90] <- 1
counts[7, ] <- 10
panel <- data.frame(lineage = rep(c("A", "B"), each = 3), gene = genes[1:6])
check <- function(x, panel) {
  pct <- sapply(c("0", "1"), function(g) rowMeans(x[, group == g] > 0))
  # Deliberately exclude every panel gene from the top-ranked list.
  ranked <- data.frame(cluster = c("0", "1"), rank = 1L, gene = "nonpanel")
  broad_panel(x, panel, cells, group, list(pct = pct, mean = pct, markers = ranked))
}
positive <- check(counts, panel)
stopifnot(identical(positive$ann$broad_label, c("A", "B")), all(positive$evidence$top50_overlap == 0))
ambig <- counts
ambig[4:6, ] <- counts[1:3, ]
mixed <- check(ambig, panel)
stopifnot(mixed$ann$broad_label[1] == "unresolved", grepl("Competing", mixed$ann$reason[1]))
missing <- check(counts, data.frame(lineage = "missing", gene = "absent"))
stopifnot(all(missing$ann$broad_label == "unresolved"), nrow(missing$evidence) == 0)
cat("Direct panel support, competing programmes and unmatched panels passed.\n")
aliases <- data.frame(feature = c("gene-a", "gene-b", "gene-b.1"), input_symbol = c("A_key", "B_key",
  "B_key"), input_id = c("ID1", "ID2", "ID3"))
coverage <- resolve_panel_features(data.frame(lineage = "A", gene = c("A_key", "B_key", "ID3", "absent")),
  aliases)
stopifnot(identical(coverage$audit$status, c("matched", "ambiguous", "matched", "absent")), identical(coverage$panel$gene,
  c("gene-a", "gene-b.1")))
