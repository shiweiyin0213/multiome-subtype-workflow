"""Module 5: compare our groups with published types AFTER discovery, and grade each link.

(a) Marker-list enrichment, corrected for list length:
    python compare_reference.py enrich --markers markers.tsv --reference ref_markers.tsv --universe genes.txt --out enrich.tsv
    markers.tsv  : our markers (columns group, label, gene) from run_markers.py
    ref_markers  : published lists (columns type, gene), e.g. a paper's Dataset S1
    fold = observed overlap / (n_ours * n_ref / universe); hypergeometric P, BH across the table.
    A long reference list overlaps everything; raw overlap counts are misleading, fold is not.

(b) Grade links from AUROC tables (MetaNeighbor of our labels vs reference clusters):
    python compare_reference.py grade --label-free lf.tsv [--label-based lb.tsv] --out grades.tsv
    lf.tsv / lb.tsv: columns group, label, ref_type, auroc  (one row per pair; group = age/sample)
      label-free  = reference side is UNSUPERVISED clusters of the reference cells (no published labels used)
      label-based = reference side uses published labels, with the label-defining genes removed
    strong      : label-free AUROC >= 0.80 in every group, >= 0.15 above the next type, and label-based >= 0.65
    exploratory : label-free >= 0.60 and the highest type in every group
    unresolved  : otherwise
    These cut-offs were set for this workflow, not taken from a paper; state them in Methods as such.
"""
import argparse
import numpy as np, pandas as pd
from scipy.stats import hypergeom

ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
e = sub.add_parser("enrich"); [e.add_argument(f"--{k}", required=True) for k in ["markers", "reference", "universe", "out"]]
g = sub.add_parser("grade"); g.add_argument("--label-free", required=True); g.add_argument("--label-based"); g.add_argument("--out", required=True)
a = ap.parse_args()

def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)

if a.cmd == "enrich":
    U = set(l.strip() for l in open(a.universe)); N = len(U)
    M = pd.read_csv(a.markers, sep="\t"); R = pd.read_csv(a.reference, sep="\t")
    rows = []
    for (grp, lab), m in M.groupby(["group", "label"]):
        ours = set(m.gene) & U
        for t, r in R.groupby("type"):
            ref = set(r.gene) & U; k = len(ours & ref); exp = len(ours) * len(ref) / N
            rows.append(dict(group=grp, label=lab, ref_type=t, n_ours=len(ours), n_ref=len(ref), overlap=k, expected=round(exp, 2),
                             fold=round(k / exp, 2) if exp else np.nan, p=hypergeom.sf(k - 1, N, len(ref), len(ours)) if k else 1.0))
    T = pd.DataFrame(rows); T["padj"] = bh(T.p); T.to_csv(a.out, sep="\t", index=False)
    print(T.pivot_table(index=["group", "label"], columns="ref_type", values="fold").round(1).to_string())
else:
    LF = pd.read_csv(a.label_free, sep="\t"); LB = pd.read_csv(a.label_based, sep="\t") if a.label_based else None
    rows = []
    for lab, d in LF.groupby("label"):
        for t in sorted(d.ref_type.unique()):
            per = []
            for grp, dg in d.groupby("group"):
                s = dg.set_index("ref_type").auroc.sort_values(ascending=False)
                nxt = s.drop(t).max() if len(s) > 1 else np.nan
                lb = LB[(LB.label == lab) & (LB.group == grp) & (LB.ref_type == t)].auroc if LB is not None else pd.Series(dtype=float)
                per.append(dict(auroc=s[t], margin=s[t] - nxt, top=s.index[0] == t, lb=lb.iloc[0] if len(lb) else np.nan))
            P = pd.DataFrame(per)
            strong = (P.auroc >= 0.80).all() and (P.margin >= 0.15).all() and (LB is None or (P.lb >= 0.65).all())
            expl = (P.auroc >= 0.60).all() and P.top.all()
            grade = "strong" if strong else "exploratory" if expl else "unresolved"
            if strong and LB is None: grade = "strong (label-based check not run)"
            rows.append(dict(label=lab, ref_type=t, grade=grade, min_label_free=round(P.auroc.min(), 2), min_margin=round(P.margin.min(), 2),
                             top_in_all_groups=bool(P.top.all()), min_label_based=round(P.lb.min(), 2) if P.lb.notna().any() else np.nan))
    best = pd.DataFrame(rows).sort_values("min_label_free", ascending=False).groupby("label").head(1)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print("best link per label:\n", best.to_string(index=False))
