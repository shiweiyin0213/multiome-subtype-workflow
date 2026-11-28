"""Module 6a (run on the cluster): per-nucleus ATAC gene activity from 10x fragment files.

Counts Tn5 cut sites (both fragment ends) per gene in two windows, for every gene of the chosen types:
  genebody : gene body + UPSTREAM bp upstream of the TSS (Signac GeneActivity convention)
  promoter : TSS +/- TSS_WIN bp
Only the cells you list are kept (awk pre-filter), so whole-library fragment files are read once.

python atac_gene_activity.py --cells cells.tsv --libraries libraries.tsv --gtf genes.gtf.gz --out OUT \
       [--upstream 2000] [--tss-win 1000] [--gene-types protein_coding,lncRNA,lincRNA]

cells.tsv     : columns cell, library, barcode   (barcode exactly as in the fragment file, e.g. AAAC...-1)
                plus any label columns you want carried into cells.tsv.gz (e.g. group, label)
libraries.tsv : columns library, fragments [, metrics]   (metrics = cellranger-arc per_barcode_metrics.csv)
Outputs (OUT): genebody_counts.mtx.gz, promoter_counts.mtx.gz (genes x cells), genes.tsv.gz, cells.tsv.gz,
               frag_subset/<library>.tsv.gz (filtered fragments, reusable for coverage tracks)
Write OUT under a work/scratch directory, not your home directory.
"""
import sys, os, re, gzip, shlex, subprocess, time, argparse
import numpy as np, pandas as pd
import scipy.sparse as sp, scipy.io as sio

ap = argparse.ArgumentParser()
ap.add_argument("--cells", required=True); ap.add_argument("--libraries", required=True)
ap.add_argument("--gtf", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--upstream", type=int, default=2000); ap.add_argument("--tss-win", type=int, default=1000)
ap.add_argument("--gene-types", default="protein_coding,lncRNA,lincRNA")
a = ap.parse_args(); out, gtf = a.out, a.gtf
os.makedirs(f"{out}/frag_subset", exist_ok=True)
t0 = time.time()
log = lambda *m: print(f"[{time.time()-t0:7.0f}s]", *m, flush=True)

fc = pd.read_csv(a.cells, sep="\t", dtype=str)
assert {"cell", "library", "barcode"} <= set(fc.columns), "cells.tsv needs cell, library, barcode"
assert fc.cell.is_unique, "cell ids must be unique"
libs = pd.read_csv(a.libraries, sep="\t", dtype=str).set_index("library")
missing = sorted(set(fc.library) - set(libs.index)); assert not missing, f"libraries without fragment path: {missing}"
for lib, r in libs.loc[sorted(set(fc.library))].iterrows():
    assert os.path.exists(r.fragments), f"fragment file not found for {lib}: {r.fragments}"
if not fc.library.map(lambda v: isinstance(v, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", v) is not None).all():
    raise ValueError("library IDs must start with a letter or digit and use only letters, digits, underscores, hyphens, or periods")
log("cells", len(fc), fc.library.value_counts().to_dict())

procs = {}
for lib, d in fc.groupby("library"):
    frag = libs.loc[lib, "fragments"]; bc = f"{out}/frag_subset/{lib}_barcodes.txt"
    d.barcode.to_csv(bc, index=False, header=False); sub = f"{out}/frag_subset/{lib}.tsv.gz"
    if os.path.exists(sub) and os.path.getsize(sub) > 0: log("reuse", sub); continue
    frag_arg, bc_arg, part_arg, sub_arg = [shlex.quote(os.path.abspath(p)) for p in (frag, bc, sub + ".part", sub)]
    awk_program = shlex.quote("NR==FNR{b[$1];next} !/^#/ && ($4 in b)")
    cmd = (f"set -o pipefail; gzip -dc {frag_arg} | awk -F '\t' {awk_program} {bc_arg} - "
           f"| gzip -1 > {part_arg} && mv {part_arg} {sub_arg}")
    procs[lib] = subprocess.Popen(cmd, shell=True, executable="/bin/bash"); log("started subset", lib, frag)
for lib, p in procs.items():
    if p.wait() != 0:
        raise RuntimeError(f"fragment subset failed for {lib}")
    log("subset done", lib)

met = []
for lib, d in fc.groupby("library"):
    mp = libs.loc[lib].get("metrics") if "metrics" in libs.columns else None
    if not isinstance(mp, str) or not os.path.exists(mp): continue
    m = pd.read_csv(mp); m = m[m.barcode.isin(d.barcode)].merge(d[["barcode", "cell"]], on="barcode"); met.append(m)
met = pd.concat(met).set_index("cell") if met else pd.DataFrame(index=pd.Index([], name="cell"))
# ---------- genes from GTF ----------
TYPES = set(a.gene_types.split(','))
rows = []
op = gzip.open if gtf.endswith('.gz') else open
with op(gtf, 'rt') as fh:
    for line in fh:
        if line.startswith('#'): continue
        v = line.rstrip('\n').split('\t')
        if len(v) < 9 or v[2] != 'gene': continue
        name = re.search(r'gene_name "([^"]+)"', v[8]); gtype = re.search(r'gene_(?:bio)?type "([^"]+)"', v[8])
        gtype = gtype.group(1) if gtype else ''
        if name is None or gtype not in TYPES: continue
        rows.append((name.group(1), gtype, v[0], int(v[3]) - 1, int(v[4]), v[6]))
g = pd.DataFrame(rows, columns=['gene', 'type', 'chrom', 'start', 'end', 'strand'])
g['length'] = g.end - g.start
g = g.sort_values('length', ascending=False).drop_duplicates('gene').sort_values(['chrom', 'start']).reset_index(drop=True)
g['tss'] = np.where(g.strand == '+', g.start, g.end - 1)
g['gb_s'] = np.where(g.strand == '+', g.start - a.upstream, g.start).clip(0)
g['gb_e'] = np.where(g.strand == '+', g.end, g.end + a.upstream)
g['pr_s'] = (g.tss - a.tss_win).clip(0); g['pr_e'] = g.tss + a.tss_win + 1
log('genes', len(g), g.type.value_counts().to_dict())

# ---------- read subsets, build sorted cut-site arrays per chromosome ----------
cells = fc.cell.tolist(); cidx = {c: i for i, c in enumerate(cells)}
parts = []
for lib, dl in fc.groupby('library'):
    bmap = dict(zip(dl.barcode, dl.cell))
    f = pd.read_csv(f'{out}/frag_subset/{lib}.tsv.gz', sep='\t', header=None, usecols=[0, 1, 2, 3],
                    names=['chrom', 's', 'e', 'bc'], dtype={'chrom': str, 's': np.int64, 'e': np.int64, 'bc': str})
    f['ci'] = f.bc.map(bmap).map(cidx).astype(np.int32)
    parts.append(f[['chrom', 's', 'e', 'ci']]); log('read', lib, len(f), 'fragments')
f = pd.concat(parts, ignore_index=True); del parts
nfrag = np.bincount(f.ci.values, minlength=len(cells))
cut = {}
for chrom, d in f.groupby('chrom'):
    pos = np.concatenate([d.s.values, d.e.values - 1]); ci = np.concatenate([d.ci.values, d.ci.values])
    o = np.argsort(pos, kind='stable'); cut[chrom] = (pos[o], ci[o])
del f

def count(s_col, e_col):
    R, C, V = [], [], []
    for chrom, d in g.groupby('chrom'):
        if chrom not in cut: continue
        pos, ci = cut[chrom]
        lo = np.searchsorted(pos, d[s_col].values, 'left'); hi = np.searchsorted(pos, d[e_col].values, 'left')
        for gi, a, b in zip(d.index.values, lo, hi):
            if b > a:
                u, c = np.unique(ci[a:b], return_counts=True)
                R.append(np.full(len(u), gi, np.int32)); C.append(u); V.append(c)
    return sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                         shape=(len(g), len(cells))).tocsr()

GB = count('gb_s', 'gb_e'); log('genebody matrix', GB.shape, GB.nnz)
PR = count('pr_s', 'pr_e'); log('promoter matrix', PR.shape, PR.nnz)

# ---------- write ----------
for name, M in [('genebody', GB), ('promoter', PR)]:
    sio.mmwrite(f'{out}/{name}_counts.mtx', M.astype(np.int32), field='integer')
    subprocess.run(['gzip', '-f', f'{out}/{name}_counts.mtx'], check=True)
g.to_csv(f'{out}/genes.tsv.gz', sep='\t', index=False)
cm = fc.copy()
cm['n_frag_subset'] = nfrag; cm['cuts_genebody'] = np.asarray(GB.sum(0)).ravel(); cm['cuts_promoter'] = np.asarray(PR.sum(0)).ravel()
keep = [c for c in ['atac_fragments', 'atac_TSS_fragments', 'atac_peak_region_fragments', 'gex_umis_count', 'is_cell'] if c in met.columns]
cm = cm.join(met[keep], on='cell')
cm.to_csv(f'{out}/cells.tsv.gz', sep='\t', index=False)

# ---------- sanity: TSS enrichment of pooled cuts (coordinates/strand check) ----------
prof = np.zeros(81)
for chrom, gg in g[g.type == 'protein_coding'].groupby('chrom'):
    if chrom not in cut: continue
    pos = cut[chrom][0]
    for t, st in zip(gg.tss.values, gg.strand.values):
        lo, hi = np.searchsorted(pos, [t - 2025, t + 2025]); rel = pos[lo:hi] - t
        prof += np.histogram(-rel if st == '-' else rel, np.arange(-2025, 2026, 50))[0]
fl = np.r_[prof[:5], prof[-5:]].mean()
log('TSS enrichment (centre / flank 2 kb):', round(prof[40] / fl, 1) if fl else 'n/a', '- expect >5; ~1 means wrong genome build or chromosome naming')
log('ALL_DONE')
