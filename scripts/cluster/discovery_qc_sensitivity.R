# Compare the actual sequential filters with capture-specific, descriptive outlier
# thresholds. The MAD is consistency-scaled (1.4826) and estimated from all finite
# input measurements. Diagnostic thresholds never change the retained set.
qc_threshold_sensitivity <- function(md, min_features, max_mt, mt_measured, doublets_measured) {
  sample_id <- unique(md$sample)
  stopifnot(length(sample_id) == 1L)
  rows <- list()
  add <- function(metric, rule, mode, cutoff, n, flag, removed, status) {
    data.frame(sample = sample_id, metric = metric, rule = rule, mode = mode, cutoff = cutoff,
               reference_n = n, flagged_n = if (is.null(flag)) NA_integer_ else sum(flag, na.rm = TRUE),
               retained_flagged_n = if (is.null(flag)) NA_integer_ else sum(flag & md$retained, na.rm = TRUE),
               removed_by_gate_n = removed, status = status, stringsAsFactors = FALSE)
  }
  gate <- function(metric, rule, threshold, eligible, flag, outcome, assessed = TRUE) {
    add(metric, rule, "applied", threshold, if (assessed) sum(eligible) else 0L,
        if (assessed) eligible & flag else NULL,
        if (assessed) sum(md$qc_disposition == outcome) else NA_integer_,
        if (assessed) "assessed" else "not_assessed")
  }
  features_ok <- md$pass_features
  quality_ok <- features_ok & (is.na(md$pass_mt) | md$pass_mt)
  singlets <- md$scDblFinder.class %in% "singlet"
  rows[[1]] <- gate("nFeature_RNA", "below_min_features_or_zero_counts", min_features,
                    rep(TRUE, nrow(md)), !features_ok, "low_features")
  rows[[2]] <- gate("percent.mt", "at_or_above_max_mt", max_mt, features_ok, !md$pass_mt,
                    "high_mitochondrial", mt_measured)
  rows[[3]] <- gate("scDblFinder.class", "called_doublet", NA_real_, quality_ok,
                    md$scDblFinder.class %in% "doublet", "doublet", doublets_measured)
  assessed_empty <- !is.na(md$dropletqc_empty_candidate)
  rows[[4]] <- gate("dropletqc_high_confidence_empty", "high_confidence_empty", NA_real_,
                    singlets & assessed_empty, md$dropletqc_high_confidence_empty, "empty_droplet",
                    any(assessed_empty))

  for (metric in c("nCount_RNA", "nFeature_RNA", "percent.mt")) {
    value <- md[[metric]]
    observed <- is.finite(value)
    logged <- metric != "percent.mt"
    x <- if (logged) log1p(value[observed]) else value[observed]
    spread <- if (length(x) >= 3L) stats::mad(x) else NA_real_
    sides <- if (logged) c("lower", "upper") else "upper"
    for (side in sides) {
      cutoff <- NA_real_
      flag <- NULL
      status <- if (!length(x)) "not_assessed" else "insufficient_variation"
      if (is.finite(spread) && spread > 0) {
        direction <- if (side == "lower") -1 else 1
        threshold <- stats::median(x) + direction * 3 * spread
        cutoff <- if (logged) max(0, expm1(threshold)) else threshold
        flag <- if (side == "lower") value < cutoff else value > cutoff
        status <- "assessed"
      }
      rows[[length(rows) + 1L]] <- add(metric, paste0("three_MAD_", side), "diagnostic",
                                       cutoff, sum(observed), flag, 0L, status)
    }
  }
  do.call(rbind, rows)
}
