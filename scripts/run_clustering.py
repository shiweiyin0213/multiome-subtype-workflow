"""Module 2: per-group stability clustering + DE merge rule.

Clusters each replicate group (age / donor / sample) on its own, chooses the resolution by
re-embedding stability, then merges clusters that fail the DE rule.

python run_clustering.py --h5ad cohort.h5ad --group-col age --out out_dir \
    [--layer counts] [--exclude-genes published_markers.txt] [--exclude-regex '^Hb'] \
    [--n-boot 30] [--res-grid 0.2,0.4,0.6,0.8,1.0,1.2] [--max-cells 3000]

Input h5ad: raw counts in .X (or --layer), cell ids in obs_names, the group column in .obs.
Outputs (out_dir): clusters.tsv, sweep.tsv, sweep_per_cluster.tsv, de_pairs_final.tsv, merges.txt, run_log.txt
"""
import argparse, os, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import subtype_core as core

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True); ap.add_argument("--group-col", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--layer"); ap.add_argument("--exclude-genes"); ap.add_argument("--exclude-regex")
ap.add_argument("--n-boot", type=int); ap.add_argument("--res-grid"); ap.add_argument("--min-size", type=int)
ap.add_argument("--max-cells", type=int, default=0, help="random subsample per group (0 = all); for quick tests only")
ap.add_argument("--groups", help="comma list of group values to run (default all)")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
logf = open(f"{a.out}/run_log.txt", "a")
def log(*m):
    s = f"[{time.strftime('%H:%M:%S')}] " + " ".join(map(str, m)); print(s, flush=True); logf.write(s + "\n"); logf.flush()

import anndata as ad
A = ad.read_h5ad(a.h5ad)
X = A.layers[a.layer] if a.layer else A.X
X = sp.csr_matrix(X); names = list(A.var_names)
if X.data.size and not np.allclose(X.data[:1000], np.round(X.data[:1000])):
    sys.exit("Matrix does not look like raw counts; pass --layer with the raw-count layer.")
extra = [l.strip() for l in open(a.exclude_genes)] if a.exclude_genes else None
exclude = core.technical_mask(names, extra, a.exclude_regex)
cfg = core.cfg_with(dict(n_boot=a.n_boot, min_size=a.min_size,
                         res_grid=[float(x) for x in a.res_grid.split(",")] if a.res_grid else None))
log("cells", A.n_obs, "genes", len(names), "excluded genes", int(exclude.sum()), "cfg", {k: cfg[k] for k in ["n_boot", "min_ari", "min_jaccard", "min_size", "de_min_each", "de_min_total"]})

groups = a.groups.split(",") if a.groups else sorted(A.obs[a.group_col].astype(str).unique())
rng = np.random.default_rng(0)
clus, sweeps, pers, des, merges = [], [], [], [], []
for g in groups:
    idx = np.flatnonzero(A.obs[a.group_col].astype(str).values == g)
    if a.max_cells and len(idx) > a.max_cells:
        idx = np.sort(rng.choice(idx, a.max_cells, replace=False))
    if len(idx) < 2 * cfg["min_size"]:
        log(g, "skipped: only", len(idx), "cells"); continue
    Xg = X[idx]
    S, P, best, lab, Z, hv = core.sweep(Xg, names, exclude, cfg, name=g, log=log)
    lab_m, D, steps = core.merge_until_distinct(Xg, names, lab, exclude, cfg, log=log)
    sweeps.append(S); pers.append(P)
    if len(D): des.append(D.assign(group=g))
    merges += [f"{g}: {s}" for s in steps] or [f"{g}: no merges"]
    clus.append(pd.DataFrame({"cell": A.obs_names[idx], "group": g, "res": best, "chosen_by": S.chosen_by.iloc[0],
                              "cluster_raw": lab, "cluster": lab_m}))
    log(g, "chosen res", best, "by", S.chosen_by.iloc[0], "raw k", len(set(lab)), "after merge", len(set(lab_m)))

pd.concat(clus).to_csv(f"{a.out}/clusters.tsv", sep="\t", index=False)
pd.concat(sweeps).to_csv(f"{a.out}/sweep.tsv", sep="\t", index=False)
pd.concat(pers).to_csv(f"{a.out}/sweep_per_cluster.tsv", sep="\t", index=False)
(pd.concat(des) if des else pd.DataFrame()).to_csv(f"{a.out}/de_pairs_final.tsv", sep="\t", index=False)
open(f"{a.out}/merges.txt", "w").write("\n".join(merges) + "\n")
log("DONE")
