"""Module 6b: programme-level ATAC tests in the same nuclei (run locally on the counts from atac_gene_activity.py).

python atac_programme_tests.py --counts DIR --rna-scores rna_programme_scores.tsv --panels panels.tsv \
       --contrasts contrasts.tsv --out OUT [--nperm 10000] [--nrand 2000]

contrasts.tsv (one row per test; write it BEFORE looking at the ATAC counts):
  test        e.g. T1_first_split
  role        positive_control | test      (at least one positive_control per group)
  cells_a     comma list of labels forming side A (the side whose panel_a should be higher)
  cells_b     comma list of labels forming side B
  panel_a     label whose panel is scored on the A side (must exist in panels.tsv / rna_programme_scores.tsv)
  panel_b     label whose panel is scored on the B side
Panels: for group g the panel 'for-g <label>' (built without g) is used if present, else '<g>-discovered <label>'.

For each group x contrast x window (genebody primary, promoter secondary):
  score = mean over panel_a genes of z(log CP10k of gene-activity) minus the same for panel_b, per nucleus
  AUROC (2,000 bootstrap CI), P by label permutation within depth tertiles, P against random panels matched for gene
  length and mean accessibility (5 x 5 quintile bins), and continuity: Spearman ATAC vs RNA contrast, partial on log
  depth, AIC of step (label) vs slope (RNA score) models, within-side slopes.
Interpretation rule (printed): if the positive control fails in a group, NO negative result for that group is reported
as evidence; the data are uninformative at that depth.
Outputs: group_tests.tsv, continuity_tests.tsv, nucleus_scores.tsv.gz, interpretation.txt
"""
import argparse, os
import numpy as np, pandas as pd, scipy.io as sio
from scipy import stats

ap = argparse.ArgumentParser()
for k in ["counts", "rna-scores", "panels", "contrasts", "out"]: ap.add_argument(f"--{k}", required=True)
ap.add_argument("--nperm", type=int, default=10000); ap.add_argument("--nrand", type=int, default=2000)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); rng = np.random.default_rng(0)
import statsmodels.api as sm

genes = pd.read_csv(f"{a.counts}/genes.tsv.gz", sep="\t"); cells = pd.read_csv(f"{a.counts}/cells.tsv.gz", sep="\t")
W = {w: sio.mmread(f"{a.counts}/{w}_counts.mtx.gz").tocsr() for w in ["genebody", "promoter"]}
R = pd.read_csv(a.rna_scores, sep="\t").set_index("cell"); P = pd.read_csv(a.panels, sep="\t"); C = pd.read_csv(a.contrasts, sep="\t")
gi = pd.Series(np.arange(len(genes)), index=genes.gene)
keep = cells.cell.isin(R.index).values; cells = cells[keep].reset_index(drop=True); W = {w: M[:, np.flatnonzero(keep)] for w, M in W.items()}
cells = cells.drop(columns=[c for c in ["group", "label"] if c in cells.columns]).join(R[["group", "label"] + [c for c in R if c.startswith("rna_")]], on="cell")
print("nuclei with ATAC + RNA:", cells.groupby(["group", "label"]).size().to_dict())

def panel(g, lab):
    for name in (f"for-{g} {lab}", f"{g}-discovered {lab}", f"conserved {lab}"):
        p = P[P.panel == name]
        if len(p): return [x for x in p.gene if x in gi.index], name
    raise SystemExit(f"no panel for {lab} in group {g}")

def zmat(M, idx):
    X = M[:, idx].toarray().astype(float); t = X.sum(0); t[t == 0] = 1; L = np.log1p(X / t * 1e4)
    sd = L.std(1, keepdims=True); sd[sd == 0] = 1; return (L - L.mean(1, keepdims=True)) / sd, X
auroc = lambda x, y: stats.mannwhitneyu(x[y], x[~y]).statistic / (y.sum() * (~y).sum())
def perm_p(x, y, st):
    obs = x[y].mean() - x[~y].mean(); null = np.empty(a.nperm)
    for b in range(a.nperm):
        yy = y.copy()
        for s in np.unique(st): m = st == s; yy[m] = rng.permutation(y[m])
        null[b] = x[yy].mean() - x[~yy].mean()
    return (1 + (np.abs(null) >= abs(obs)).sum()) / (a.nperm + 1)
def matched_p(Z, X, pa, pb, y, obs):
    ln = np.log10(genes.length.values); acc = pd.Series(np.log1p(X.mean(1))).rank(method="first").values
    lb = pd.qcut(ln, 5, labels=False, duplicates="drop"); ab = pd.qcut(acc, 5, labels=False)
    ex = set(gi[pa]) | set(gi[pb]); ok = np.array([i not in ex for i in range(len(genes))])
    def pool(i):
        p = np.flatnonzero(ok & (lb == lb[i]) & (ab == ab[i])); return p if len(p) >= 5 else np.flatnonzero(ok & (ab == ab[i]))
    pools = {g: pool(gi[g]) for g in set(pa) | set(pb)}; null = np.empty(a.nrand)
    for b in range(a.nrand):
        s = Z[[rng.choice(pools[g]) for g in pa]].mean(0) - Z[[rng.choice(pools[g]) for g in pb]].mean(0); null[b] = s[y].mean() - s[~y].mean()
    return (1 + (np.abs(null) >= abs(obs)).sum()) / (a.nrand + 1)

rows, cont, scores = [], [], []
for w, M in W.items():
    for g in sorted(cells.group.unique()):
        for _, c in C.iterrows():
            A_, B_ = c.cells_a.split(","), c.cells_b.split(",")
            m = (cells.group == g).values & cells.label.isin(A_ + B_).values
            if m.sum() < 10: continue
            idx = np.flatnonzero(m); d = cells.iloc[idx].reset_index(drop=True); y = d.label.isin(A_).values
            if y.sum() < 5 or (~y).sum() < 5: continue
            pa, na = panel(g, c.panel_a); pb, nb = panel(g, c.panel_b); Z, X = zmat(M, idx)
            s = Z[gi[pa]].mean(0) - Z[gi[pb]].mean(0); obs = s[y].mean() - s[~y].mean()
            bs = [auroc(s[i], y[i]) for i in (np.r_[rng.choice(np.flatnonzero(y), y.sum()), rng.choice(np.flatnonzero(~y), (~y).sum())] for _ in range(2000))]
            st = pd.qcut(np.log10(d.n_frag_subset + 1), 3, labels=False, duplicates="drop").values
            rows.append(dict(window=w, group=g, test=c.test, role=c.role, n_a=int(y.sum()), n_b=int((~y).sum()), panel_a=na, panel_b=nb,
                             genes_a=len(pa), genes_b=len(pb), auroc=round(auroc(s, y), 3), ci_lo=round(np.percentile(bs, 2.5), 3),
                             ci_hi=round(np.percentile(bs, 97.5), 3), p_perm=perm_p(s, y, st), p_matched=matched_p(Z, X, pa, pb, y, obs)))
            rc = f"rna_{c.panel_a}", f"rna_{c.panel_b}"
            if all(k in d for k in rc):
                r = (d[rc[0]] - d[rc[1]]).values; ld = np.log10(d.n_frag_subset.values + 1)
                rk = lambda v: stats.rankdata(v); res = lambda v: v - np.polyval(np.polyfit(rk(ld), v, 1), rk(ld))
                Xd = lambda *z: sm.add_constant(np.column_stack(z + (ld,)))
                fs, fl, fb = sm.OLS(s, Xd(y.astype(float))).fit(), sm.OLS(s, Xd(r)).fit(), sm.OLS(s, Xd(y.astype(float), r)).fit()
                wa = stats.spearmanr(s[y], r[y]) if y.sum() >= 8 else None; wb = stats.spearmanr(s[~y], r[~y]) if (~y).sum() >= 8 else None
                sp_ = stats.spearmanr(s, r)
                cont.append(dict(window=w, group=g, test=c.test, n=len(s), rho=round(sp_.statistic, 3), p=sp_.pvalue,
                                 partial_rho_depth=round(stats.pearsonr(res(rk(s)), res(rk(r))).statistic, 3),
                                 dAIC_step_minus_slope=round(fs.aic - fl.aic, 2), p_label_given_rna=fb.pvalues[1], p_rna_given_label=fb.pvalues[2],
                                 within_a_rho=round(wa.statistic, 3) if wa else np.nan, within_a_p=wa.pvalue if wa else np.nan,
                                 within_b_rho=round(wb.statistic, 3) if wb else np.nan, within_b_p=wb.pvalue if wb else np.nan))
                scores.append(d[["cell", "group", "label", "n_frag_subset"]].assign(window=w, test=c.test, atac_score=s, rna_contrast=r))
T = pd.DataFrame(rows); K = pd.DataFrame(cont)
T.to_csv(f"{a.out}/group_tests.tsv", sep="\t", index=False); K.to_csv(f"{a.out}/continuity_tests.tsv", sep="\t", index=False)
if scores: pd.concat(scores).to_csv(f"{a.out}/nucleus_scores.tsv.gz", sep="\t", index=False)
lines = []
for g, d in T[T.window == "genebody"].groupby("group"):
    pc = d[d.role == "positive_control"]; ok = len(pc) and (pc.p_perm < 0.05).all() and (pc.p_matched < 0.05).all()
    lines.append(f"{g}: positive control {'PASSED' if ok else 'FAILED'}" + ("" if ok else " -> treat every negative test in this group as uninformative"))
    for _, r in d[d.role == "test"].iterrows():
        k = K[(K.group == g) & (K.test == r.test) & (K.window == "genebody")]
        shape = ""
        if len(k):
            k = k.iloc[0]; shape = (" | slope beats step (graded)" if k.dAIC_step_minus_slope > 2 and k.p_label_given_rna > 0.05
                                    else " | step beats slope (discrete)" if k.dAIC_step_minus_slope < -2 else " | shape unresolved")
        lines.append(f"   {r.test}: AUROC {r.auroc} [{r.ci_lo}-{r.ci_hi}], P perm {r.p_perm:.4f}, P matched {r.p_matched:.4f}{shape}")
lines.append("Report every panel version you ran, not only the best. Gene-body signal = transcription-linked accessibility, not regulatory elements.")
open(f"{a.out}/interpretation.txt", "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
