"""Module 1->2 hand-off: build the subtype cohort h5ad, or export an h5ad + labels for the R validation step.

Build:  python select_cohort.py build --counts-dir DIR --broad broad_labels.tsv --lineage Neuron --out cohort.h5ad \
            --group-map sample_to_group.tsv [--min-umi 3000] [--max-mt 5] [--tiers deep_direct,shallow_in_holding_cluster]
            [--keep-cells extra_filter.txt]
Export: python select_cohort.py export --h5ad cohort.h5ad --labels labels.tsv --out r_in/

- Only nuclei with direct evidence (default tiers) enter subtype analysis; kNN-inferred nuclei never do.
- Subtype QC is stricter than broad QC on purpose (default 3,000 UMI, mt < 5% as in Liu et al. 2026 for neurons):
  a group of 20 shallow nuclei can look like a subtype. Adjust for your tissue and SAY so in the report.
- --keep-cells: optional list of cell ids passing an extra identity check (e.g. reference mapping to the right origin).
- sample_to_group.tsv: columns sample, group (group = the unit replicated across: age, donor, condition).
"""
import argparse, os, sys
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio

ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
b = sub.add_parser("build")
for k in ["counts-dir", "broad", "lineage", "out", "group-map"]: b.add_argument(f"--{k}", required=True)
b.add_argument("--meta"); b.add_argument("--min-umi", type=float, default=3000); b.add_argument("--max-mt", type=float, default=5)
b.add_argument("--tiers", default="deep_direct,shallow_in_holding_cluster"); b.add_argument("--keep-cells")
e = sub.add_parser("export")
for k in ["h5ad", "labels", "out"]: e.add_argument(f"--{k}", required=True)
a = ap.parse_args()
import anndata as ad

if a.cmd == "build":
    X = sio.mmread(f"{a.counts_dir}/rna_counts.mtx.gz").tocsr().T.tocsr()
    genes = [l.strip() for l in open(f"{a.counts_dir}/rna_genes.txt")]; cells = [l.strip() for l in open(f"{a.counts_dir}/rna_cells.txt")]
    B = pd.read_csv(a.broad, sep="\t").set_index("cell"); G = pd.read_csv(a.group_map, sep="\t", dtype=str).set_index("sample").group
    mt = np.asarray(X[:, [i for i, g in enumerate(genes) if g.lower().startswith("mt-")]].sum(1)).ravel()
    umi = np.asarray(X.sum(1)).ravel(); pmt = 100 * mt / np.maximum(umi, 1)
    df = pd.DataFrame({"umi": umi, "pct_mt": pmt, "n_genes": np.asarray((X > 0).sum(1)).ravel()}, index=cells).join(B[["sample", "lineage", "evidence_tier"]])
    keep = (df.lineage == a.lineage) & df.evidence_tier.isin(a.tiers.split(",")) & (df.umi > a.min_umi) & (df.pct_mt < a.max_mt)
    if a.keep_cells: keep &= df.index.isin([l.strip() for l in open(a.keep_cells)])
    print("lineage", (df.lineage == a.lineage).sum(), "-> after tier", ((df.lineage == a.lineage) & df.evidence_tier.isin(a.tiers.split(","))).sum(),
          "-> after QC", int(keep.sum()))
    print(df[keep].groupby("sample").size().to_string())
    idx = np.flatnonzero(keep.values); obs = df.iloc[idx].copy(); obs["group"] = obs["sample"].map(G).values
    assert obs.group.notna().all(), "samples missing from group map"
    A = ad.AnnData(X=X[idx].astype(np.float32), obs=obs, var=pd.DataFrame(index=genes)); A.var_names_make_unique()
    A.write_h5ad(a.out); print("written", a.out, A.shape)
else:
    os.makedirs(a.out, exist_ok=True); A = ad.read_h5ad(a.h5ad); L = pd.read_csv(a.labels, sep="\t", dtype=str)
    L = L[L.cell.isin(A.obs_names)]; A = A[L.cell.values]
    sio.mmwrite(f"{a.out}/counts.mtx", sp.csr_matrix(A.X).T.astype(np.int32)); os.system(f"gzip -f '{a.out}/counts.mtx'")
    pd.Series(A.var_names).to_csv(f"{a.out}/genes.txt", index=False, header=False); L.to_csv(f"{a.out}/meta.tsv", sep="\t", index=False)
    print("exported", A.shape, "to", a.out)
