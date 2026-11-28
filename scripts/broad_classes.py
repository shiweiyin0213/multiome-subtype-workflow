"""Module 1: depth audit and broad cell classes on the integrated PCs (from integrate_broad.R).

python broad_classes.py --pca pca.tsv.gz --meta meta_umap.tsv.gz --counts-dir DIR --panels lineage_panels.tsv --out OUT
       [--deep 1000] [--shallow 500] [--k 20] [--res 0.1,0.2,0.3,0.5,0.8,1.0] [--use-res 0.3]

Why: in snRNA-seq, shallow nuclei share ambient RNA and sit together on the neighbour graph, so a cluster can be
"defined" by depth rather than biology. This module (a) tests whether that happens, (b) compares clusters built on all
nuclei ("sweep") with clusters built only on deep nuclei on the SAME PCs ("floor"), (c) calls a lineage per cluster
from marker panels measured in deep nuclei only, and (d) transfers labels to shallow nuclei by kNN with a confidence tier.

counts-dir: rna_counts.mtx.gz (genes x cells), rna_genes.txt, rna_cells.txt (written by integrate_broad.R)
lineage_panels.tsv: columns lineage, gene. Alternatively, supply --reference-plan from select_references.py.
Outputs: depth_pc_correlation.tsv, depth_neighbours.tsv, sweep_vs_floor.tsv, cluster_lineage_calls.tsv,
         broad_labels.tsv (cell, cluster, lineage, evidence_tier, knn_confidence), run_log.txt
"""
import argparse, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import subtype_core as core

ap = argparse.ArgumentParser()
for k in ["pca", "meta", "counts-dir", "out"]: ap.add_argument(f"--{k}", required=True)
ap.add_argument("--panels", type=Path, help="Explicit tissue- and species-matched TSV, overrides the plan's panel")
ap.add_argument("--reference-plan", type=Path, help="Choose the example panel from a saved species/reference plan")
ap.add_argument("--deep", type=int, default=1000); ap.add_argument("--shallow", type=int, default=500)
ap.add_argument("--k", type=int, default=20); ap.add_argument("--res", default="0.1,0.2,0.3,0.5,0.8,1.0")
ap.add_argument("--score", choices=["detect", "expr"], default="detect",
                help="detect: fraction of nuclei detecting >= half the panel (sparse data); expr: mean z-scored expression (deep data)")
ap.add_argument("--use-res", type=float, default=None, help="resolution for lineage calls (default: largest with no depth_defined cluster)")
a = ap.parse_args()
if a.panels is None:
    if not a.reference_plan:
        ap.error("Provide --panels or --reference-plan")
    with a.reference_plan.open() as handle:
        plan = json.load(handle)
    if not plan.get("example_panel") or plan.get("species") not in {"human", "mouse"}:
        ap.error("No panel is registered for this species and tissue. Supply --panels.")
    a.panels = Path(__file__).resolve().parents[1] / plan["example_panel"]
if not a.panels.is_file():
    ap.error(f"Missing lineage panel: {a.panels}")
os.makedirs(a.out, exist_ok=True)
logf = open(f"{a.out}/run_log.txt", "a")
def log(*m): s = " ".join(map(str, m)); print(s, flush=True); logf.write(s + "\n")
log("lineage panel", str(a.panels))

P = pd.read_csv(a.pca, sep="\t", index_col=0); M = pd.read_csv(a.meta, sep="\t", index_col=0).loc[P.index]
Z = P.values; nf = M.nFeature_RNA.values; deep = nf >= a.deep; shallow = nf < a.shallow
log("nuclei", len(P), "deep", int(deep.sum()), "shallow", int(shallow.sum()))

# (a) PC-depth correlation per sample (SCTransform removes depth globally, so expect weak values; weak != no effect)
rows = []
for s, idx in M.groupby("sample").indices.items():
    for j in range(min(20, Z.shape[1])):
        rows.append(dict(sample=s, pc=j + 1, spearman_log_genes=round(spearmanr(Z[idx, j], np.log10(nf[idx] + 1)).statistic, 3)))
pd.DataFrame(rows).to_csv(f"{a.out}/depth_pc_correlation.tsv", sep="\t", index=False)

# (b) do shallow nuclei neighbour each other beyond their share?
from sklearn.neighbors import NearestNeighbors
_, I = NearestNeighbors(n_neighbors=a.k + 1).fit(Z).kneighbors(Z); I = I[:, 1:]
nb_sh = shallow[I].mean(1); rows = []
for s, idx in M.groupby("sample").indices.items():
    sh = shallow[idx]
    rows.append(dict(sample=s, nuclei=len(idx), shallow_share=round(sh.mean(), 3),
                     shallow_neighbours_of_shallow=round(nb_sh[idx][sh].mean(), 3) if sh.any() else np.nan,
                     shallow_neighbours_of_deep=round(nb_sh[idx][~sh].mean(), 3)))
D = pd.DataFrame(rows); D["clumping_ratio"] = (D.shallow_neighbours_of_shallow / D.shallow_share).round(2)
D.to_csv(f"{a.out}/depth_neighbours.tsv", sep="\t", index=False); log(D.to_string())
log("DECISION: if clumping_ratio >> 1 in any sample, the floor comparison below is required, not optional.")

# (c) sweep (all nuclei) vs floor (deep only, same PCs)
res_grid = [float(x) for x in a.res.split(",")]
di = np.flatnonzero(deep); rows, labs = [], {}
for r in res_grid:
    sw = core.knn_leiden(Z, a.k, r); fl = core.knn_leiden(Z[di], a.k, r); labs[r] = sw
    for c in sorted(set(sw), key=int):
        m = sw == c; dm = m[di]
        frac_sh = float((~deep[m]).mean())
        if dm.sum():
            best = pd.Series(fl[dm]).value_counts(); coh = best.iloc[0] / dm.sum(); bfc = best.index[0]
            jac = dm.sum() and (dm & (fl == bfc)).sum() / ((dm | (fl == bfc)).sum())
        else:
            coh, jac = 0.0, 0.0
        verdict = ("holds" if frac_sh <= 0.5 and coh >= 0.5 else "depth_defined" if frac_sh > 0.5 and coh < 0.5
                   else "shallow_but_cohesive" if frac_sh > 0.5 else "deep_but_split")
        rows.append(dict(res=r, cluster=c, nuclei=int(m.sum()), frac_shallow=round(frac_sh, 3), cohesion=round(coh, 3),
                         jaccard_deep_vs_floor=round(float(jac), 3), verdict=verdict))
SV = pd.DataFrame(rows); SV.to_csv(f"{a.out}/sweep_vs_floor.tsv", sep="\t", index=False)
log(SV.groupby("res").verdict.value_counts().unstack(fill_value=0).to_string())
log("verdicts: holds = keep; depth_defined = not a cell type, project its nuclei by kNN; shallow_but_cohesive = may be a "
    "low-RNA cell type (erythroid etc.), review markers; deep_but_split = resolution boundary, check stability")
if a.use_res is None:
    ok = SV.groupby("res").verdict.apply(lambda v: (v == "depth_defined").sum() == 0); a.use_res = max([r for r in res_grid if ok.get(r, False)] or [res_grid[0]])
cl = labs[a.use_res]; log("lineage calls at res", a.use_res)

# (d) lineage per cluster from panels in DEEP nuclei; ambient floor = typical hit rate of a panel outside its lineage
X = sio.mmread(f"{a.counts_dir}/rna_counts.mtx.gz").tocsr().T.tocsr()
genes = pd.Index([l.strip() for l in open(f"{a.counts_dir}/rna_genes.txt")]); cells = [l.strip() for l in open(f"{a.counts_dir}/rna_cells.txt")]
pos = pd.Series(np.arange(len(cells)), index=cells).reindex(P.index); assert pos.notna().all(), "counts and PCA cells differ"
X = X[pos.values.astype(int)]; DET = (X > 0)
PN = pd.read_csv(a.panels, sep="\t")
covered = PN.gene.isin(genes)
coverage = PN.assign(present=covered).groupby("lineage").present.agg(["sum", "size"])
coverage.rename(columns={"sum": "genes_present", "size": "genes_requested"}).to_csv(f"{a.out}/panel_coverage.tsv", sep="\t")
if not covered.any():
    raise ValueError("No panel genes matched RNA features. Check species and gene identifiers.")
PN = PN[covered]
hit = {}
if a.score == "detect":
    for lin, g in PN.groupby("lineage"):
        gi = genes.get_indexer(g.gene.unique()); hit[lin] = np.asarray(DET[:, gi].sum(1)).ravel() >= max(1, int(np.ceil(len(gi) / 2)))
    T_TOP, T_MARGIN = 0.30, 0.15
else:
    LG = core.lognorm(X); mu = np.asarray(LG[deep].mean(0)).ravel(); sd = np.sqrt(np.maximum(np.asarray(LG[deep].multiply(LG[deep]).mean(0)).ravel() - mu ** 2, 1e-12))
    for lin, g in PN.groupby("lineage"):
        gi = genes.get_indexer(g.gene.unique()); hit[lin] = ((LG[:, gi].toarray() - mu[gi]) / sd[gi]).mean(1)
    T_TOP, T_MARGIN = 0.50, 0.30
H = pd.DataFrame(hit, index=P.index)
rows = []
tab = H[deep].groupby(cl[deep]).mean()
floor = tab.median(0)
if a.score == "detect" and (floor > 0.8).any():
    log("WARNING: panels saturated (detected in most nuclei of every cluster):", list(floor[floor > 0.8].index),
        "- use more specific genes or rerun with --score expr")
for c, r in tab.iterrows():
    s = (r - floor).sort_values(ascending=False)
    call = s.index[0] if (s.iloc[0] >= T_TOP and (len(s) < 2 or s.iloc[0] - s.iloc[1] >= T_MARGIN)) else "unresolved"
    rows.append(dict(cluster=c, deep_nuclei=int((cl[deep] == c).sum()), call=call, top=s.index[0], top_rate=round(r[s.index[0]], 2),
                     second=s.index[1] if len(s) > 1 else "", second_rate=round(r[s.index[1]], 2) if len(s) > 1 else np.nan,
                     **{f"rate_{k}": round(v, 2) for k, v in r.items()}))
CL = pd.DataFrame(rows).merge(SV[SV.res == a.use_res][["cluster", "frac_shallow", "cohesion", "verdict"]], on="cluster")
CL.loc[CL.verdict == "depth_defined", "call"] = "depth_defined"
CL.to_csv(f"{a.out}/cluster_lineage_calls.tsv", sep="\t", index=False); log(CL[["cluster", "deep_nuclei", "call", "top_rate", "second_rate", "verdict"]].to_string())

# kNN transfer to nuclei whose cluster has no reliable call or who are shallow (15 deep, called neighbours; confident >= 0.7)
call_of = dict(zip(CL.cluster, CL.call)); lab = np.array([call_of.get(c, "unresolved") for c in cl])
ref = np.flatnonzero(deep & ~np.isin(lab, ["unresolved", "depth_defined"]))
if len(ref) < 15:
    pd.DataFrame({"cell": P.index, "sample": M["sample"].values, "nFeature_RNA": nf, "cluster": cl, "lineage": "unresolved",
                  "evidence_tier": "unassigned", "knn_confidence": np.nan}).to_csv(f"{a.out}/broad_labels.tsv", sep="\t", index=False)
    log("STOP: no cluster received a reliable lineage call; revise the panels (or --score) and rerun"); sys.exit(2)
_, J = NearestNeighbors(n_neighbors=15).fit(Z[ref]).kneighbors(Z)
votes = pd.DataFrame(lab[ref][J]); top = votes.mode(axis=1)[0].values
conf = (votes.values == top[:, None]).mean(1)
tier = np.where(deep & (lab == top), "deep_direct",
        np.where(~deep & np.isin(lab, CL.call[CL.verdict == "holds"].tolist()) & (lab == top), "shallow_in_holding_cluster",
        np.where(conf >= 0.7, "knn_inferred", "unassigned")))
final = np.where(tier == "unassigned", "unassigned", np.where(np.isin(tier, ["deep_direct", "shallow_in_holding_cluster"]), lab, top))
pd.DataFrame({"cell": P.index, "sample": M["sample"].values, "nFeature_RNA": nf, "cluster": cl, "lineage": final,
              "evidence_tier": tier, "knn_confidence": conf.round(2)}).to_csv(f"{a.out}/broad_labels.tsv", sep="\t", index=False)
log(pd.crosstab(final, tier).to_string()); log("BROAD_DONE")
