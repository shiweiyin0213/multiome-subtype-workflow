resolve_panel_features <- function(panel, features) {
  index <- setNames(seq_len(nrow(features)), features$feature)
  aliases <- intersect(c("input_feature", "input_symbol", "input_id"), names(features))
  mapping <- lapply(aliases, function(col) {
    keys <- as.character(features[[col]])
    good <- !is.na(keys) & nzchar(keys)
    data.frame(key = keys[good], feature = features$feature[good], stringsAsFactors = FALSE)
  })
  lookup <- if (length(mapping)) {
    pairs <- unique(do.call(rbind, mapping))
    split(pairs$feature, pairs$key)
  } else list()
  resolved <- vapply(panel$gene, function(id) {
    matches <- lookup[[id]]
    if (length(matches) == 1L)
      return(matches)
    if (length(matches) > 1L)
      return(NA_character_)
    if (id %in% names(index))
      return(id)
    NA_character_
  }, character(1), USE.NAMES = FALSE)
  status <- vapply(panel$gene, function(id) {
    if (length(lookup[[id]]) > 1L)
      "ambiguous" else if (length(lookup[[id]]) || id %in% names(index))
      "matched" else "absent"
  }, character(1), USE.NAMES = FALSE)
  audit <- data.frame(lineage = panel$lineage, gene = panel$gene, matched_feature = resolved, status = status)
  use <- !is.na(resolved)
  list(audit = audit, panel = unique(data.frame(lineage = panel$lineage[use], gene = resolved[use])))
}

expression_leaders <- function(tab, cluster, limit = 5) {
  x <- tab$mean[, cluster]
  head(names(x)[order(-x, names(x))][seq_len(sum(x > 0))], limit)
}
top_genes <- function(markers, clusters, limit = 10) vapply(clusters, function(i) paste(head(markers$gene[markers$cluster ==
  i], limit), collapse = ", "), "")

broad_panel <- function(counts, panel, cells, groups, tab) {
  panel <- panel[panel$gene %in% rownames(counts), , drop = FALSE]
  n <- length(cells)
  lev <- colnames(tab$pct)
  per_group <- as.numeric(table(factor(groups, levels = lev)))
  if (!nrow(panel) || length(lev) == 1L) {
    genes <- top_genes(tab$markers, lev)
    reason <- "No matching lineage panel. Review this cluster's enriched genes before assigning a broad identity."
    source <- "marker_review_needed"
    if (length(lev) == 1L) {
      genes <- paste(expression_leaders(tab, lev, 10), collapse = ", ")
      reason <- "Only one broad cluster. The listed genes lead by mean expression. Differential enrichment requires a comparison group."
      source <- "single_cluster_expression"
    }
    ann <- data.frame(cluster = lev, broad_label = "unresolved", n_cells = per_group, source = source,
      reason = reason, top_genes = unname(genes))
    evidence <- data.frame(lineage = character(), cluster = character(), n_panel = integer(), enriched_genes = integer(),
      strong_genes = integer(), mean_detection = numeric(), mean_excess = numeric(), co_detected = numeric(),
      top50_overlap = integer())
    return(list(evidence = evidence, ann = ann))
  }
  d <- lapply(split(panel$gene, panel$lineage), function(genes) {
    pct <- tab$pct[genes, , drop = FALSE]
    detected <- rowSums(sweep(pct, 2, per_group, "*"))
    outside <- sweep(matrix(detected, nrow = nrow(pct), ncol = ncol(pct)) - sweep(pct, 2, per_group,
      "*"), 2, n - per_group, "/")
    co <- colSums(counts[genes, cells, drop = FALSE] > 0) >= 2
    data.frame(cluster = lev, n_panel = length(genes), enriched_genes = colSums(pct >= 0.15 & pct -
      outside >= 0.08), strong_genes = colSums(pct >= 0.3 & pct - outside >= 0.15), mean_detection = colMeans(pct),
      mean_excess = colMeans(pct - outside), co_detected = as.numeric(tapply(co, factor(groups,
        levels = lev), mean)), top50_overlap = vapply(lev, function(g) sum(genes %in% tab$markers$gene[tab$markers$cluster ==
        g]), integer(1)))
  })
  evidence <- do.call(rbind, lapply(names(d), function(lab) data.frame(lineage = lab, d[[lab]])))
  ann <- do.call(rbind, lapply(seq_along(lev), function(i) {
    z <- evidence[evidence$cluster == lev[i], ]
    z <- z[order(-z$mean_excess, -z$co_detected, z$lineage), ]
    plausible <- z$enriched_genes >= 2 & z$co_detected >= 0.2 & z$mean_excess >= 0.08
    direct <- z$strong_genes >= pmax(2L, ceiling(z$n_panel/2)) & z$co_detected >= 0.4 & z$mean_excess >=
      0.18
    eligible <- which(plausible & (z$top50_overlap >= 1 | direct))
    label <- "unresolved"
    reason <- "No panel met the detection, enrichment and coexpression criteria"
    if (length(eligible)) {
      best <- eligible[1]
      competitors <- which(plausible & seq_len(nrow(z)) != best & z$mean_excess >= 0.7 * z$mean_excess[best])
      if (length(competitors)) {
        reason <- paste("Competing programmes include", paste(c(z$lineage[best], z$lineage[competitors]),
          collapse = ", "))
      } else {
        label <- z$lineage[best]
        reason <- if (z$top50_overlap[best] > 0) {
          paste("Ranked markers, panel enrichment and coexpression support", label)
        } else {
          paste("Strong direct panel enrichment and same-cell coexpression support", label)
        }
      }
    }
    data.frame(cluster = lev[i], broad_label = label, n_cells = per_group[i], source = "panel_proposal",
      reason = reason, top_genes = top_genes(tab$markers, lev[i]))
  }))
  list(evidence = evidence, ann = ann)
}
