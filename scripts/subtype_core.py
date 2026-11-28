"""Core functions for stability-based subtype discovery in single-cell / single-nucleus RNA data.

Tissue-agnostic: nothing here knows about a particular organ. Gene exclusions, thresholds and
grouping columns are passed in. Used by run_clustering.py and run_markers.py.

Conventions
- X is a cells x genes scipy.sparse matrix of raw counts; names is the gene list.
- "group" = the unit you replicate across (age, donor, sample, batch). Clustering is done per group.
"""
import re
import numpy as np, pandas as pd, scipy.sparse as sp

DEFAULTS = dict(
    res_grid=[0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0],
    n_boot=30, frac=0.8, k=10, n_pcs=20, n_pcs_use=15, n_hvg=2000,
    min_ari=0.75, min_jaccard=0.60, min_size=10,            # a resolution is acceptable only if all three hold
    de_padj=0.05, de_lfc=1.0, de_pct=0.30, de_diff=0.20,    # one DE gene in the merge test
    de_min_each=3, de_min_total=10,                          # two clusters stay separate only with >=3 each way and >=10 total
    mk_padj=0.01, mk_padj_relaxed=0.05, mk_lfc=1.0, mk_pct=0.40, mk_diff=0.25, panel_size=10,
)
# Mouse/human technical genes. Extend with --exclude-regex / --exclude-genes for your tissue
# (e.g. ambient markers of an abundant neighbouring cell type, published label genes you will compare against).
TECH_REGEX = r"^(?:mt-|MT-|Rp[ls]\d|RP[LS]\d|Hb[ab]-|HB[AB]\d|Gm\d)|Rik$"
TECH_GENES = ["Xist", "Tsix", "Ddx3y", "Eif2s3y", "Uty", "Kdm5d", "Malat1", "Meg3",
              "XIST", "TSIX", "DDX3Y", "EIF1AY", "UTY", "KDM5D", "MALAT1", "MEG3"]


def cfg_with(overrides=None):
    c = dict(DEFAULTS)
    if overrides:
        c.update({k: v for k, v in overrides.items() if v is not None})
    return c


def technical_mask(names, extra_genes=None, extra_regex=None):
    names = pd.Index(names)
    bad = names.str.contains(TECH_REGEX, regex=True) | names.isin(TECH_GENES)
    if extra_regex:
        bad |= names.str.contains(extra_regex, regex=True)
    if extra_genes:
        bad |= names.isin(list(extra_genes))
    return np.asarray(bad)


def lognorm(X):
    X = sp.csr_matrix(X, dtype=np.float32)
    s = np.asarray(X.sum(1)).ravel(); s[s == 0] = 1
    Y = sp.diags(1e4 / s) @ X; Y.data = np.log1p(Y.data)
    return sp.csr_matrix(Y)


def embed(X, names, exclude, cfg, seed=0):
    """Counts -> PCA coordinates. HVGs, scaling and PCA are recomputed on exactly these cells, so a
    subsample is re-embedded from scratch (this is what makes the stability test honest)."""
    import anndata as ad, scanpy as sc
    from sklearn.decomposition import PCA
    X = sp.csr_matrix(X); keep = np.asarray((X > 0).sum(0)).ravel() >= 5
    a = ad.AnnData(X=X[:, keep].astype(np.float32), var=pd.DataFrame(index=np.asarray(names)[keep]))
    a.var_names_make_unique()
    sc.pp.highly_variable_genes(a, n_top_genes=min(cfg["n_hvg"] + 600, a.n_vars - 1), flavor="seurat_v3")
    v = a.var.copy(); v["bad"] = exclude[np.flatnonzero(keep)]
    v = v[v.highly_variable & ~v.bad].sort_values("highly_variable_rank")
    hv = v.index[: cfg["n_hvg"]]
    L = lognorm(a[:, hv].X).toarray(); sd = L.std(0); sd[sd == 0] = 1
    Zs = np.clip((L - L.mean(0)) / sd, -10, 10)
    Z = PCA(n_components=min(cfg["n_pcs"], Zs.shape[0] - 1), random_state=seed).fit_transform(Zs)
    return Z, list(hv)


def knn_leiden(Z, k=10, res=0.5, seed=0):
    import igraph as ig, leidenalg as la
    from sklearn.neighbors import NearestNeighbors
    _, I = NearestNeighbors(n_neighbors=k + 1).fit(Z).kneighbors(Z)
    r = np.repeat(np.arange(len(Z)), k); c = I[:, 1:].ravel()
    A = sp.coo_matrix((np.ones(len(r)), (r, c)), shape=(len(Z),) * 2).tocsr()
    A = ((A + A.T) > 0).tocoo(); m = A.row < A.col
    G = ig.Graph(n=len(Z), edges=list(zip(A.row[m], A.col[m])))
    p = la.find_partition(G, la.RBConfigurationVertexPartition, resolution_parameter=res, seed=seed)
    lab = pd.Series(p.membership); order = lab.value_counts().index      # cluster "0" = largest
    return np.array(lab.map({o: i for i, o in enumerate(order)})).astype(str)


def stability(X, names, labels, res, exclude, cfg, seed=0):
    """Mean ARI and per-cluster mean best-match Jaccard over n_boot re-embedded subsamples."""
    from sklearn.metrics import adjusted_rand_score as ari
    rng = np.random.default_rng(seed); n = X.shape[0]
    aris, jac = [], {c: [] for c in np.unique(labels)}
    for b in range(cfg["n_boot"]):
        idx = np.sort(rng.choice(n, int(cfg["frac"] * n), replace=False))
        Zb, _ = embed(X[idx], names, exclude, cfg, seed=b)
        lb = knn_leiden(Zb[:, : cfg["n_pcs_use"]], cfg["k"], res, seed=b); lf = labels[idx]
        aris.append(ari(lf, lb))
        for c in jac:
            S = set(np.where(lf == c)[0])
            if S:
                jac[c].append(max(len(S & set(np.where(lb == d)[0])) / len(S | set(np.where(lb == d)[0])) for d in np.unique(lb)))
    return float(np.mean(aris)), {c: float(np.mean(v)) if v else 0.0 for c, v in jac.items()}


def sweep(X, names, exclude, cfg, name="", log=print):
    """Resolution sweep. Chosen = most clusters among acceptable resolutions (ties: higher min Jaccard).
    If none is acceptable, the highest-ARI resolution is returned and flagged 'fallback' - treat such a
    group as having NO stable substructure, not as a result."""
    Z, hv = embed(X, names, exclude, cfg, seed=0)
    rows, per = [], []
    for res in cfg["res_grid"]:
        lab = knn_leiden(Z[:, : cfg["n_pcs_use"]], cfg["k"], res, seed=0)
        A, J = stability(X, names, lab, res, exclude, cfg)
        sizes = pd.Series(lab).value_counts()
        ok = (A >= cfg["min_ari"]) and (min(J.values()) >= cfg["min_jaccard"]) and (sizes.min() >= cfg["min_size"])
        rows.append(dict(group=name, res=res, n_clusters=len(sizes), ARI=round(A, 3), min_jaccard=round(min(J.values()), 3),
                         smallest=int(sizes.min()), acceptable=bool(ok)))
        per += [dict(group=name, res=res, cluster=c, n=int(sizes[c]), jaccard=round(J[c], 3)) for c in sorted(J, key=int)]
        log(f"{name} res={res} k={len(sizes)} ARI={A:.3f} minJ={min(J.values()):.3f} smallest={sizes.min()} ok={ok}")
    S = pd.DataFrame(rows); acc = S[S.acceptable]
    if len(acc):
        best = acc.sort_values(["n_clusters", "min_jaccard"], ascending=[False, False]).iloc[0].res; how = "rule"
    else:
        best = S.sort_values("ARI", ascending=False).iloc[0].res; how = "fallback_highest_ARI"
    S["chosen"] = S.res == best; S["chosen_by"] = how
    lab = knn_leiden(Z[:, : cfg["n_pcs_use"]], cfg["k"], best, seed=0)
    return S, pd.DataFrame(per), best, lab, Z, hv


def de_counts(X, names, lab, exclude, cfg):
    """Pairwise DE gene counts (each direction) between clusters, Wilcoxon + effect-size filters."""
    import anndata as ad, scanpy as sc
    names = np.asarray(names); keep = ~exclude
    a = ad.AnnData(X=lognorm(X[:, keep]), var=pd.DataFrame(index=names[keep])); a.var_names_make_unique()
    a.obs["cl"] = pd.Categorical(np.asarray(lab))
    cl = sorted(a.obs.cl.cat.categories, key=lambda s: (len(s), s)); rows = []
    for i in range(len(cl)):
        for j in range(i + 1, len(cl)):
            sub = a[a.obs.cl.isin([cl[i], cl[j]])].copy()
            sc.tl.rank_genes_groups(sub, "cl", groups=[cl[i]], reference=cl[j], method="wilcoxon", tie_correct=True)
            d = sc.get.rank_genes_groups_df(sub, group=cl[i]).set_index("names", drop=False)
            gi = (sub.obs.cl == cl[i]).values; gj = (sub.obs.cl == cl[j]).values
            Xb = sub[:, d.index].X > 0
            pi = pd.Series(np.asarray(Xb[gi].mean(0)).ravel(), index=d.index); pj = pd.Series(np.asarray(Xb[gj].mean(0)).ravel(), index=d.index)
            ok = d.pvals_adj < cfg["de_padj"]
            up_i = d[ok & (d.logfoldchanges >= cfg["de_lfc"]) & (pi >= cfg["de_pct"]) & (pi - pj >= cfg["de_diff"])].names.tolist()
            up_j = d[ok & (d.logfoldchanges <= -cfg["de_lfc"]) & (pj >= cfg["de_pct"]) & (pj - pi >= cfg["de_diff"])].names.tolist()
            rows.append(dict(a=cl[i], b=cl[j], up_a=len(up_i), up_b=len(up_j), total=len(up_i) + len(up_j),
                             top_a=",".join(up_i[:8]), top_b=",".join(up_j[:8])))
    return pd.DataFrame(rows)


def merge_until_distinct(X, names, lab, exclude, cfg, log=print):
    """Repeatedly merge the least distinct pair until every pair passes the DE rule."""
    lab = np.asarray(lab).copy(); steps = []
    while len(np.unique(lab)) > 1:
        D = de_counts(X, names, lab, exclude, cfg)
        D["distinct"] = (D.up_a >= cfg["de_min_each"]) & (D.up_b >= cfg["de_min_each"]) & (D.total >= cfg["de_min_total"])
        if D.distinct.all():
            return lab, D, steps
        w = D[~D.distinct].sort_values("total").iloc[0]
        steps.append(f"merge {w.b} into {w.a} (DE up {w.up_a}/{w.up_b}, total {w.total})"); log(steps[-1])
        lab[lab == w.b] = w.a
        order = pd.Series(lab).value_counts().index
        lab = np.array(pd.Series(lab).map({o: str(i) for i, o in enumerate(order)}))
    return lab, pd.DataFrame(), steps


def dip_test(x):
    """Hartigan dip test (diptest package). Returns (dip, p). Unimodal score = graded, bimodal = discrete."""
    import diptest
    d, p = diptest.diptest(np.asarray(x, float))
    return float(d), float(p)
