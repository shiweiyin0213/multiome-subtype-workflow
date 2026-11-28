# Conditional graph reproducibility on the original PCA coordinates.
adjusted_rand <- function(x, y) {
  pairs <- function(n) sum(n * (n - 1)/2)
  overlap <- table(x, y)
  a <- pairs(rowSums(overlap))
  b <- pairs(colSums(overlap))
  expected <- a * b/pairs(sum(overlap))
  denom <- (a + b)/2 - expected
  if (denom == 0)
    return(1)
  (pairs(overlap) - expected)/denom
}
empty_stability <- function(parent, clusters, assessment) {
  runs <- data.frame(parent = character(), repeat_id = integer(), seed = integer(), n_cells = integer(),
    n_sampled = integer(), resolution = numeric(), k = integer(), ari = numeric())
  matches <- data.frame(parent = character(), cluster = character(), repeat_id = integer(), n_sampled_cluster = integer(),
    matched_cluster = character(), jaccard = numeric())
  summary <- data.frame(parent = parent, cluster = clusters, n_repeats = 0L, median_ari = NA_real_,
    median_jaccard = NA_real_, ari_cutoff = 0.7, jaccard_cutoff = 0.6, assessment = assessment)
  list(runs = runs, jaccard = matches, summary = summary)
}
subsample_stability <- function(pcs, reference, parent, resolution, k, repeats, seed) {
  n <- nrow(pcs)
  stopifnot(n == length(reference), !anyNA(reference), !is.null(rownames(pcs)))
  clusters <- sort(unique(as.character(reference)))
  out <- empty_stability(parent, clusters, if (length(clusters) == 1L)
    "single_cluster" else "disabled")
  if (repeats == 0L || length(clusters) == 1L)
    return(out)
  stopifnot(repeats >= 3, n >= 5)
  n_sampled <- floor(0.8 * n)
  k <- min(k, n_sampled - 1L)
  runs <- vector("list", repeats)
  matches <- vector("list", repeats)
  for (i in seq_len(repeats)) {
    draw_seed <- as.integer((as.double(seed) + i)%%.Machine$integer.max)
    set.seed(draw_seed)
    draw <- sort(sample.int(n, n_sampled, replace = FALSE))
    embedding <- pcs[draw, , drop = FALSE]
    graphs <- Seurat::FindNeighbors(embedding, k.param = k, compute.SNN = TRUE, verbose = FALSE)
    fitted <- Seurat::FindClusters(graphs$snn, resolution = resolution, algorithm = 1L, random.seed = draw_seed,
      verbose = FALSE)
    labels <- as.character(fitted[rownames(embedding), 1])
    stopifnot(!anyNA(labels))
    ref <- factor(reference[draw], levels = clusters)
    overlap <- as.matrix(table(ref, labels))
    sizes <- rowSums(overlap)
    union <- outer(sizes, colSums(overlap), "+") - overlap
    jaccard <- overlap/union
    best <- max.col(jaccard, ties.method = "first")
    matches[[i]] <- data.frame(parent = parent, cluster = clusters, repeat_id = i, n_sampled_cluster = unname(sizes),
      matched_cluster = ifelse(sizes == 0, NA_character_, colnames(overlap)[best]), jaccard = unname(jaccard[cbind(seq_along(clusters),
        best)]), row.names = NULL)
    runs[[i]] <- data.frame(parent = parent, repeat_id = i, seed = draw_seed, n_cells = n, n_sampled = n_sampled,
      resolution = resolution, k = k, ari = adjusted_rand(ref, labels))
  }
  out$runs <- do.call(rbind, runs)
  out$jaccard <- do.call(rbind, matches)
  out$summary$n_repeats <- repeats
  out$summary$median_ari <- median(out$runs$ari)
  out$summary$median_jaccard <- vapply(clusters, function(id) median(out$jaccard$jaccard[out$jaccard$cluster ==
    id]), numeric(1))
  out$summary$assessment <- ifelse(out$summary$median_ari >= out$summary$ari_cutoff & out$summary$median_jaccard >=
    out$summary$jaccard_cutoff, "passed", "failed")
  out
}
