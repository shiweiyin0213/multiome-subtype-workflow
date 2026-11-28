#!/usr/bin/env Rscript
# Run with Rscript tests/test_expression_markers.R from any working directory.
suppressPackageStartupMessages(library(Matrix))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "scripts", "cluster", "expression_marker_tables.R"))

# Different group sizes, ties at zero, repeated positive counts, a constant and an undetected gene.
groups <- rep(c("A", "B", "C"), c(36, 42, 27))
pattern <- rep(0:2, length.out = length(groups))
counts <- rbind(high_A = ifelse(groups == "A", 2 + pattern, pattern == 2), high_B = ifelse(groups ==
  "B", 4 - pattern, pattern == 0), high_C = ifelse(groups == "C", 4, pattern == 1), low_variation = rep(1,
  length(groups)), undetected = rep(0, length(groups)))
counts <- rbind(counts, background = 18 - colSums(counts))
colnames(counts) <- paste0("cell", seq_along(groups))
counts <- as(Matrix(counts, sparse = TRUE), "dgCMatrix")
result <- marker_tables(counts, colnames(counts), groups)
m <- result$markers
stopifnot(all(c("high_A", "high_B", "high_C") %in% m$gene), all(m$avg_log2FC > 0))

# Compare to the ordinary dense two-sided Wilcoxon test and explicit BH calculation.
expr <- sweep(as.matrix(counts), 2, 10000/colSums(counts), "*")
ids <- sort(unique(groups))
stats <- lapply(ids, function(id) {
  hit <- groups == id
  list(fc = log2((1 + rowMeans(expr[, hit]))/(1 + rowMeans(expr[, !hit]))), pct_in = rowMeans(expr[,
    hit] > 0), pct_out = rowMeans(expr[, !hit] > 0), p = apply(expr, 1, function(z) {
    if (length(unique(z)) == 1L) return(1)
    stats::wilcox.test(z[hit], z[!hit], alternative = "two.sided", correct = FALSE, exact = FALSE)$p.value
  }))
})
candidate <- Reduce("|", lapply(stats, function(s) s$fc >= 0.25 & s$pct_in >= 0.1))
for (i in seq_along(ids)) {
  s <- stats[[i]]
  adj <- rep(1, nrow(counts))
  names(adj) <- rownames(counts)
  adj[candidate] <- p.adjust(s$p[candidate], method = "BH", n = nrow(counts))
  expected <- names(which(s$fc >= 0.25 & s$pct_in >= 0.1 & adj < 0.05))
  obs <- m[m$cluster == ids[i], ]
  stopifnot(setequal(obs$gene, expected), all.equal(unname(s$fc[obs$gene]), obs$avg_log2FC, tolerance = 1e-12),
    all.equal(unname(s$pct_in[obs$gene]), obs$pct_in, tolerance = 1e-12), all.equal(unname(s$pct_out[obs$gene]),
      obs$pct_out, tolerance = 1e-12), all.equal(unname(log10(adj[obs$gene])), log10(obs$p_adj),
      tolerance = 1e-10))
}
singleton <- marker_tables(counts, colnames(counts), rep("only", ncol(counts)))
stopifnot(nrow(singleton$markers) == 0, ncol(singleton$mean) == 1, all.equal(unname(singleton$pct[, 1]),
  unname(rowMeans(counts > 0))))
cat("Sparse marker statistics match dense Wilcoxon tests in all three groups.\n")
