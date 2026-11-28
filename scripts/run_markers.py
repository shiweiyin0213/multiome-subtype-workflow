"""Modules 3-4: two-level markers, panels, cross-group matching, programme scores and shape tests.

python run_markers.py --h5ad cohort.h5ad --labels labels.tsv --out out_dir [--layer counts]
       [--exclude-genes file] [--pairs "A|B,C|D"]

labels.tsv: columns cell, group, label.
  - group = replicate unit (age / donor / sample).
  - label = cluster name. Use per-group ids first (e.g. from clusters.tsv: label = group + ':' + cluster);
    read cross_group_match.tsv, give matching clusters the SAME label in every group, then rerun.
Outputs: markers.tsv, panels.tsv (per group + conserved + leave-one-group-out), cross_group_match.tsv,
         rna_programme_scores.tsv, shape_tests.tsv, auto_names.tsv
"""
import argparse, os, sys, itertools
import numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import subtype_core as core

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True); ap.add_argument("--labels", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--layer"); ap.add_argument("--exclude-genes"); ap.add_argument("--exclude-regex")
ap.add_argument("--pairs", help="label pairs for shape tests, e.g. 'A|B,C|D' (default: all pairs within each group)")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
cfg = core.cfg_with()
import anndata as ad, scanpy as sc
from scipy.stats import spearmanr
A = ad.read_h5ad(a.h5ad)
lab = pd.read_csv(a.labels, sep="\t", dtype=str); lab = lab[lab.cell.isin(A.obs_names)]
A = A[lab.cell.values]; X = sp.csr_matrix(A.layers[a.layer] if a.layer else A.X); names = pd.Index(A.var_names)
extra = [l.strip() for l in open(a.exclude_genes)] if a.exclude_genes else None
excl = core.technical_mask(names, extra, a.exclude_regex)
LG = core.lognorm(X); DET = (X > 0).astype(np.float32).tocsr()
CP = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ sp.csr_matrix(X, dtype=np.float32)
G = lab.group.values; L = lab.label.values

def stats(ma, mb):
    ia, ib = np.flatnonzero(ma), np.flatnonzero(mb)
    pa, pb = np.asarray(DET[ia].mean(0)).ravel(), np.asarray(DET[ib].mean(0)).ravel()
    lfc = np.log2(np.asarray(CP[ia].mean(0)).ravel() + 1) - np.log2(np.asarray(CP[ib].mean(0)).ravel() + 1)
    cand = np.flatnonzero(~excl & (pa >= cfg["mk_pct"]) & (pa - pb >= cfg["mk_diff"]) & (lfc >= cfg["mk_lfc"]))
    if len(cand) == 0: return pd.DataFrame(columns=["lfc", "pct_in", "pct_out", "padj"])
    sub = ad.AnnData(X=LG[np.r_[ia, ib]][:, cand], var=pd.DataFrame(index=names[cand])); sub.var_names_make_unique()
    sub.obs["g"] = pd.Categorical(["a"] * len(ia) + ["b"] * len(ib))
    sc.tl.rank_genes_groups(sub, "g", groups=["a"], reference="b", method="wilcoxon", tie_correct=True)
    d = sc.get.rank_genes_groups_df(sub, group="a").set_index("names")
    p = d.pvals.reindex(names[cand]).values; n_all = int((~excl).sum())          # BH over all tested genes, not candidates
    o = np.argsort(p); q = np.empty_like(p); q[o] = np.minimum.accumulate((p[o] * n_all / (np.arange(len(p)) + 1))[::-1])[::-1]
    return pd.DataFrame({"lfc": lfc[cand], "pct_in": pa[cand], "pct_out": pb[cand], "padj": np.minimum(q, 1)}, index=names[cand])

def effect(ma, mb):
    """log2 fold change and detection for every non-excluded gene (no test) - used to fill panels."""
    ia, ib = np.flatnonzero(ma), np.flatnonzero(mb)
    pa, pb = np.asarray(DET[ia].mean(0)).ravel(), np.asarray(DET[ib].mean(0)).ravel()
    lfc = np.log2(np.asarray(CP[ia].mean(0)).ravel() + 1) - np.log2(np.asarray(CP[ib].mean(0)).ravel() + 1)
    return pd.DataFrame({"lfc": lfc, "pct_in": pa, "pct_out": pb}, index=names)[~excl]

# ---- two-level markers per group: vs rest of the group, vs the closest cluster (centroid correlation) ----
mk, eff_all, panels, closest = [], [], [], {}
for g in sorted(set(G)):
    mg = G == g; labs = sorted(set(L[mg]))
    if len(labs) < 2: continue
    Z, hv = core.embed(X[mg], names, excl, cfg); hi = [names.get_loc(x) for x in hv]
    cent = pd.DataFrame({l: np.asarray(LG[mg & (L == l)][:, hi].mean(0)).ravel() for l in labs}); cent = cent.sub(cent.mean(1), axis=0)
    R = cent.corr()
    for l in labs:
        near = R[l].drop(l).idxmax(); closest[(g, l)] = near; ma = mg & (L == l)
        s1, s2 = stats(ma, mg & (L != l)), stats(ma, mg & (L == near))
        both = s1.join(s2, lsuffix="_vsRest", rsuffix="_vsClosest", how="inner")
        both["score"] = both[["lfc_vsRest", "lfc_vsClosest"]].min(1)
        e1, e2 = effect(ma, mg & (L != l)), effect(ma, mg & (L == near))
        eff = e1.join(e2, lsuffix="_vsRest", rsuffix="_vsClosest"); eff = eff[(eff.pct_in_vsRest >= 0.2)]
        eff["score"] = eff[["lfc_vsRest", "lfc_vsClosest"]].min(1); eff = eff[eff.score > 0].sort_values("score", ascending=False)
        sig = both[(both.padj_vsRest < cfg["mk_padj_relaxed"]) & (both.padj_vsClosest < cfg["mk_padj_relaxed"])].copy()
        sig["tier"] = np.where((sig.padj_vsRest < cfg["mk_padj"]) & (sig.padj_vsClosest < cfg["mk_padj"]), "strict", "relaxed")
        sig = sig.sort_values("score", ascending=False)
        mk.append(sig.assign(group=g, label=l, closest=near).reset_index().rename(columns={"index": "gene"}))
        eff_all.append(eff.assign(group=g, label=l).reset_index().rename(columns={"index": "gene"}))
        top = list(sig.index[: cfg["panel_size"]]); filler = [x for x in eff.index if x not in top][: cfg["panel_size"] - len(top)]
        for r, x in enumerate(top + filler):
            panels.append(dict(panel=f"{g}-discovered {l}", group=g, label=l, rank=r + 1, gene=x, evidence="significant" if x in top else "effect_size_only"))
MK = pd.concat(mk) if mk else pd.DataFrame(); EF = pd.concat(eff_all) if eff_all else pd.DataFrame()
MK.to_csv(f"{a.out}/markers.tsv", sep="\t", index=False)
auto = MK.groupby(["group", "label"]).gene.apply(lambda s: "/".join(s.head(2))).rename("auto_name").reset_index() if len(MK) else pd.DataFrame()
auto.to_csv(f"{a.out}/auto_names.tsv", sep="\t", index=False)

# ---- cross-group matching: fraction of a cluster's panel detected in each cluster of another group ----
P = pd.DataFrame(panels); rows = []
for (g1, l1), pg in P.groupby(["group", "label"]):
    gi = [names.get_loc(x) for x in pg.gene]
    for g2 in sorted(set(G) - {g1}):
        for l2 in sorted(set(L[G == g2])):
            m = (G == g2) & (L == l2)
            rows.append(dict(panel_group=g1, panel_label=l1, scored_group=g2, scored_label=l2,
                             mean_frac_panel_detected=round(float(np.asarray(DET[m][:, gi].mean(1)).mean()), 3)))
M = pd.DataFrame(rows)
if len(M):
    M["best_in_scored_group"] = M.groupby(["panel_group", "panel_label", "scored_group"]).mean_frac_panel_detected.transform("max") == M.mean_frac_panel_detected
M.to_csv(f"{a.out}/cross_group_match.tsv", sep="\t", index=False)

# ---- conserved and leave-one-group-out panels (only for labels present in >=2 groups) ----
for l in sorted(set(L)):
    gs = sorted(set(G[L == l]))
    if len(gs) < 2: continue
    sets = {g: set(MK[(MK.group == g) & (MK.label == l)].gene) for g in gs}
    def build(use):
        common = set.intersection(*[sets[g] for g in use]) if use else set()
        sc_ = MK[(MK.label == l) & MK.group.isin(use) & MK.gene.isin(common)].groupby("gene").score.mean().sort_values(ascending=False)
        top = list(sc_.index[: cfg["panel_size"]])
        fill = EF[(EF.label == l) & EF.group.isin(use)].groupby("gene").score.mean().sort_values(ascending=False)
        return top, [x for x in fill.index if x not in top][: cfg["panel_size"] - len(top)]
    top, fill = build(gs)
    for r, x in enumerate(top + fill):
        panels.append(dict(panel=f"conserved {l}", group="all", label=l, rank=r + 1, gene=x, evidence="significant_all_groups" if x in top else "effect_size_only"))
    for g in gs:   # panel for scoring group g, built only from the OTHER groups
        top, fill = build([h for h in gs if h != g])
        for r, x in enumerate(top + fill):
            panels.append(dict(panel=f"for-{g} {l}", group=g, label=l, rank=r + 1, gene=x, evidence="from_other_groups"))
P = pd.DataFrame(panels); P.to_csv(f"{a.out}/panels.tsv", sep="\t", index=False)

# ---- RNA programme scores: each group scored with panels built WITHOUT it (no circularity) ----
sc_rows = []
for g in sorted(set(G)):
    mg = np.flatnonzero(G == g); Zg = LG[mg].toarray(); sd = Zg.std(0); sd[sd == 0] = 1; Zg = (Zg - Zg.mean(0)) / sd
    d = lab.iloc[mg][["cell", "group", "label"]].copy(); d["umi"] = np.asarray(X[mg].sum(1)).ravel()
    for l in sorted(set(L)):
        pg = P[(P.panel == f"for-{g} {l}")]; src = "other_groups"
        if pg.empty: pg = P[P.panel == f"{g}-discovered {l}"]; src = "same_group_CIRCULAR"
        if pg.empty: continue
        d[f"rna_{l}"] = Zg[:, [names.get_loc(x) for x in pg.gene]].mean(1); d[f"src_{l}"] = src
    sc_rows.append(d)
S = pd.concat(sc_rows); S.to_csv(f"{a.out}/rna_programme_scores.tsv", sep="\t", index=False)

# ---- shape tests: is the contrast score between two labels bimodal (discrete) or unimodal (graded)? ----
from sklearn.mixture import GaussianMixture
pairs = [tuple(p.split("|")) for p in a.pairs.split(",")] if a.pairs else None
out = []
for g in sorted(set(G)):
    d = S[S.group == g]; labs = sorted(set(d.label))
    for l1, l2 in (pairs or itertools.combinations(labs, 2)):
        if f"rna_{l1}" not in d or f"rna_{l2}" not in d: continue
        m = d.label.isin([l1, l2]); x = (d[f"rna_{l1}"] - d[f"rna_{l2}"])[m].values
        if m.sum() < 20 or (d.label[m] == l1).sum() < 5 or (d.label[m] == l2).sum() < 5: continue
        dip, p = core.dip_test(x)
        bic = [GaussianMixture(k, n_init=5, random_state=0).fit(x[:, None]).bic(x[:, None]) for k in (1, 2)]
        out.append(dict(group=g, label_a=l1, label_b=l2, n=int(m.sum()), dip=round(dip, 4), dip_p=round(p, 4),
                        bic1_minus_bic2=round(bic[0] - bic[1], 1),
                        score_source=d[f"src_{l1}"].iloc[0], shape="bimodal (discrete)" if p < 0.05 else "unimodal (graded or unresolved)"))
pd.DataFrame(out).to_csv(f"{a.out}/shape_tests.tsv", sep="\t", index=False)
print(pd.DataFrame(out).to_string() if out else "no shape tests"); print("DONE")
