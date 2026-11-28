# Sparse, all-cell Wilcoxon rank-sum. Ranking just the positive expression values is equivalent to
# ranking the full column after adding the tied zero group. The variance uses the sum of squared
# centered ranks, so repeated positive counts also receive tie correction.
marker_tables <- function(counts, cells, groups) {
  stopifnot(length(cells) == length(groups), !anyNA(groups), !anyDuplicated(cells))
  ids <- unique(as.character(groups))
  order_id <- suppressWarnings(as.integer(ids))
  ids <- if (anyNA(order_id))
    sort(ids) else ids[order(order_id)]
  group <- factor(groups, levels = ids)
  design <- sparseMatrix(i = seq_along(group), j = as.integer(group), x = 1, dims = c(length(group),
    nlevels(group)), dimnames = list(cells, levels(group)))
  nc <- as.numeric(table(group))
  n <- length(group)
  cnt <- as(counts[, cells, drop = FALSE], "dgCMatrix")
  linear <- cnt %*% Diagonal(x = 10000/colSums(cnt))
  colnames(linear) <- cells
  expr_sum <- as.matrix(linear %*% design)
  npos <- as.matrix((cnt > 0) %*% design)
  mean_in <- sweep(expr_sum, 2, nc, "/")
  pct_in <- sweep(npos, 2, nc, "/")
  empty <- data.frame(cluster = character(), rank = integer(), gene = character(), avg_log2FC = numeric(),
    pct_in = numeric(), pct_out = numeric(), p_adj = numeric())
  if (nlevels(group) == 1L)
    return(list(markers = empty, hits = 0L, mean = mean_in, pct = pct_in))
  expr_out <- sweep(-expr_sum, 1, rowSums(expr_sum), "+")
  pos_out <- sweep(-npos, 1, rowSums(npos), "+")
  mean_out <- sweep(expr_out, 2, n - nc, "/")
  pct_out <- sweep(pos_out, 2, n - nc, "/")
  # The pseudocount is one normalized count per cell in both group means.
  fc <- log2((1 + mean_in)/(1 + mean_out))
  candidates <- which(rowSums(fc >= 0.25 & pct_in >= 0.1) > 0)
  if (!length(candidates))
    return(list(markers = empty, hits = integer(length(nc)), mean = mean_in, pct = pct_in))
  ranks <- as(t(linear[candidates, , drop = FALSE]), "dgCMatrix")
  var_rank <- numeric(ncol(ranks))
  for (j in seq_len(ncol(ranks))) {
    ix <- seq.int(ranks@p[j] + 1L, ranks@p[j + 1L])
    nnz <- length(ix)
    zero <- n - nnz
    shifted <- rank(ranks@x[ix], ties.method = "average") + zero - (zero + 1)/2
    ranks@x[ix] <- shifted
    var_rank[j] <- max(0, sum(shifted^2) - sum(shifted)^2/n)
  }
  ranksum <- as.matrix(crossprod(ranks, design))
  centered <- ranksum - outer(rowSums(ranksum)/n, nc)
  se <- sqrt(outer(var_rank/(n * (n - 1)), nc * (n - nc)))
  z <- centered/se
  z[!is.finite(z)] <- 0
  p <- 2 * pnorm(-abs(z))
  hit <- integer(length(nc))
  tables <- lapply(seq_along(nc), function(i) {
    adj <- p.adjust(p[, i], method = "BH", n = nrow(cnt))
    rs <- candidates
    use <- which(fc[rs, i] >= 0.25 & pct_in[rs, i] >= 0.1 & adj < 0.05)
    hit[i] <<- sum(fc[rs[use], i] >= 0.5 & pct_in[rs[use], i] - pct_out[rs[use], i] >= 0.1)
    if (!length(use))
      return(empty)
    use <- use[order(-fc[rs[use], i], -(pct_in[rs[use], i] - pct_out[rs[use], i]), adj[use], rownames(cnt)[rs[use]])]
    use <- head(use, 50)
    rows <- rs[use]
    data.frame(cluster = levels(group)[i], rank = seq_along(rows), gene = rownames(cnt)[rows], avg_log2FC = fc[rows,
      i], pct_in = pct_in[rows, i], pct_out = pct_out[rows, i], p_adj = adj[use], row.names = NULL)
  })
  list(markers = do.call(rbind, tables), hits = hit, mean = mean_in, pct = pct_in)
}
