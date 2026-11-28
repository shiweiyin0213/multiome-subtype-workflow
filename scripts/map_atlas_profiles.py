"""Score raw RNA counts against donor-balanced, labelled mean CP10k reference profiles.

Use --profiles TSV[.gz] with donor,label,n_cells and gene symbol columns; values
must be mean per-cell counts-per-10k, or the equivalent unlogged linear scale.
Optional two-column label_map TSV (label, family) merges reference labels within
each donor, weighting by n_cells, before balancing donors. Input is a raw H5AD.
"""
import argparse
from pathlib import Path
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

TECHNICAL = re.compile(r"^(?:MT-|RP[SL](?:[0-9]|P[0-9])|HB[ABDEG][0-9]*$|IG[HKL][VJ]|TR[ABDG][VJ]|MALAT1$|NEAT1$)")


def load_profiles(path):
    frame = pd.read_csv(path, sep="\t")
    meta = frame[["donor", "label", "n_cells"]].copy()
    if meta.isna().any().any():
        raise ValueError("Missing donor, label or n_cells in reference")
    meta[["donor", "label"]] = meta[["donor", "label"]].astype(str)
    sizes = pd.to_numeric(meta.n_cells, errors="raise")
    if not np.isfinite(sizes).all() or not np.equal(sizes, np.floor(sizes)).all():
        raise ValueError("Reference cell counts must be positive integers")
    meta["n_cells"] = sizes.astype(int)
    genes = frame.drop(columns=meta.columns)
    if meta.duplicated(["donor", "label"]).any() or (meta.n_cells < 1).any():
        raise ValueError("Expect exactly one positive-size profile per donor and label")
    values = genes.to_numpy(dtype=float)
    if not np.isfinite(values).all() or values.min() < 0:
        raise ValueError("Reference expression must be finite and nonnegative")
    return meta, genes


def merge_families(meta, genes, lookup):
    if lookup is None:
        return meta.reset_index(drop=True), genes.reset_index(drop=True)
    family = meta.label.map(lookup)
    if family.isna().any():
        raise ValueError(f"Missing label mapping for {meta.label[family.isna()].unique()}")
    keys = [meta.donor, family.rename("label")]
    weights = meta.n_cells.groupby(keys).sum()
    means = genes.mul(meta.n_cells, axis=0).groupby(keys).sum().div(weights, axis=0)
    return weights.rename("n_cells").reset_index(), means.reset_index(drop=True)


def center_unit_rows(values):
    centered = values - np.mean(values, axis=1, keepdims=True)
    return centered / np.maximum(np.linalg.norm(centered, axis=1, keepdims=True), 1e-15)


def map_profiles(query, meta, genes, *, exclude=(), per_label=40, min_cells=5):
    """Refit features and centroids on each call, including for held-out donors."""
    if not query.var_names.is_unique or not query.obs_names.is_unique:
        raise ValueError("Query cell identifiers and gene symbols must be unique")
    excluded = set(exclude)
    common = [g for g in genes.columns if g in query.var_names and g not in excluded and not TECHNICAL.match(g)]
    if per_label < 1 or min_cells < 1:
        raise ValueError("Feature and cell thresholds must be positive")
    keep = meta.n_cells >= min_cells
    if not keep.any() or len(common) < 50:
        raise ValueError(f"No usable profiles or insufficient common genes ({len(common)})")
    labels = meta.loc[keep, "label"]
    means = genes.loc[keep, common].groupby(labels).mean()
    if len(means) < 2:
        raise ValueError("Need at least two distinct reference classes")
    log_means = np.log1p(means)
    chosen = {}
    for label, expr in log_means.iterrows():
        contrast = expr - log_means.drop(label).mean()
        eligible = (means.loc[label] >= 1.0) & (contrast > 0)
        chosen[label] = contrast[eligible].sort_values(ascending=False, kind="stable").head(per_label).index.tolist()
    features = sorted({g for selection in chosen.values() for g in selection})
    if len(features) < 20 or any(len(s) == 0 for s in chosen.values()):
        raise ValueError("Insufficient informative reference genes for one or more labels")
    counts = sparse.csr_matrix(query.X)
    data = counts.data
    if data.size and (not np.isfinite(data).all() or np.any(data < 0) or not np.equal(data, np.floor(data)).all()):
        raise ValueError("Supply untransformed counts in X")
    totals = np.asarray(counts.sum(axis=1)).ravel()
    X = counts[:, query.var_names.get_indexer(features)].astype(float)
    by_cell = X.multiply((1e4 / np.maximum(totals, 1))[:, None]).toarray()
    scores = center_unit_rows(np.log1p(by_cell)) @ center_unit_rows(log_means[features].values).T
    top_two = np.argsort(-scores, axis=1, kind="stable")[:, :2]
    row = np.arange(len(totals))
    first, second = top_two.T
    predicted = means.index.to_numpy()[first]
    table = pd.DataFrame({
        "best": predicted, "runner_up": means.index.to_numpy()[second],
        "score": scores[row, first], "margin": scores[row, first] - scores[row, second],
        "reference_donors": pd.Series(predicted).map(labels.value_counts()).to_numpy(),
    }, index=query.obs_names)
    hits = np.zeros(len(table), dtype=int)
    for label, signature in chosen.items():
        use = predicted == label
        cols = [features.index(g) for g in signature]
        hits[use] = (by_cell[use][:, cols] > 0).sum(axis=1)
    table["ref_marker_hits"] = hits
    table.index.name = "cell"
    markers = pd.DataFrame([(label, rank + 1, g) for label, gs in chosen.items() for rank, g in enumerate(gs)],
                           columns=["label", "rank", "gene"])
    return table, markers


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--query", required=True)
    p.add_argument("--profiles", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--label-map")
    p.add_argument("--exclude-genes")
    p.add_argument("--genes-per-label", type=int, default=40)
    p.add_argument("--min-reference-cells", type=int, default=5)
    a = p.parse_args()
    query = ad.read_h5ad(a.query)
    meta, genes = load_profiles(a.profiles)
    lookup = pd.read_csv(a.label_map, sep="\t").set_index("label").family if a.label_map else None
    meta, genes = merge_families(meta, genes, lookup)
    exclude = Path(a.exclude_genes).read_text().splitlines() if a.exclude_genes else ()
    table, markers = map_profiles(query, meta, genes, exclude=exclude,
                                  per_label=a.genes_per_label, min_cells=a.min_reference_cells)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "nearest_reference.tsv.gz", sep="\t")
    markers.to_csv(out / "reference_markers.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
