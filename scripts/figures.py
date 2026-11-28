"""Module 7: publication-style multi-panel figures (Cell / Nature conventions).

Import from a python cell:  sys.path.insert(0, SCRIPTS); import figures as F
    F.set_style("cell")                         # or "nature"; Arial, 7 pt, thin axes, editable PDF text
    fig, ax = F.layout("AB;CD", width="double", height_mm=120)   # subplot_mosaic with mm sizing + panel letters
    F.sweep_panel(ax["A"], sweep_df) ; F.embedding_panel(ax["B"], xy, labels, F.palette(labels)) ...
    F.save(fig, "fig2_groups")                  # writes .png (300 dpi) and .pdf

Rules these helpers enforce (they matter more than the colours):
- one colour per group, kept identical in every figure of the paper (pass the same palette dict everywhere);
- numbers that a reader needs (n per group, thresholds, P values) are printed on the panel, not only in the legend;
- shared axes when panels are compared; reference lines for every decision threshold used;
- no rainbow colormaps for ordered data: diverging RdBu_r for centred values, sequential for 0-1 values.
"""
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt

NPG = ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"]
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"]
CELL_MUTED = ["#D55E00", "#0072B2", "#56B4E9", "#882255", "#44AA99", "#999933", "#AA4499", "#332288", "#117733", "#888888"]
WIDTH_MM = {"cell": {"single": 85, "onehalf": 114, "double": 174}, "nature": {"single": 89, "onehalf": 120, "double": 183}}
STYLE = {"journal": "cell"}


def set_style(journal="cell"):
    STYLE["journal"] = journal
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7,
        "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
        "savefig.dpi": 300, "figure.dpi": 150, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.bbox": "tight"})


def palette(labels, scheme="cell", order=None):
    """Stable label -> colour dict. Pass the same dict to every figure."""
    base = {"cell": CELL_MUTED, "nature": NPG, "okabe_ito": OKABE_ITO}[scheme]
    labs = list(order) if order is not None else list(pd.unique(pd.Series(labels).astype(str)))
    return {l: base[i % len(base)] for i, l in enumerate(labs)}


def layout(mosaic, width="double", height_mm=100, letters=True, **kw):
    w = WIDTH_MM[STYLE["journal"]][width] / 25.4
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(w, height_mm / 25.4), constrained_layout=True, **kw)
    if letters:
        for k, a in ax.items():
            if len(k) == 1 and k.isalpha():
                a.text(-0.02, 1.02, k, transform=a.transAxes, ha="right", va="bottom", fontsize=9, fontweight="bold")
    return fig, ax


def save(fig, stem):
    fig.savefig(f"{stem}.png"); fig.savefig(f"{stem}.pdf"); plt.close(fig); return f"{stem}.png"


def sweep_panel(ax, sweep, metric="ARI", threshold=0.75, groups=None):
    """Stability vs resolution per group; chosen resolution circled; threshold dashed."""
    marks = ["o", "s", "^", "D", "v"]
    for i, (g, d) in enumerate(sweep.groupby("group")):
        if groups and g not in groups: continue
        ax.plot(d.res, d[metric], marker=marks[i % 5], ms=3, lw=1, color=["#222222", "#777777", "#B0B0B0", "#555555"][i % 4], label=g)
        ch = d[d.chosen]
        if len(ch): ax.scatter(ch.res, ch[metric], s=40, facecolors="none", edgecolors="#D55E00", lw=1, zorder=5)
    ax.axhline(threshold, ls=":", lw=0.8, color="#D55E00")
    ax.text(0.98, threshold, f"rule ≥ {threshold}", transform=ax.get_yaxis_transform(), color="#D55E00", va="bottom", ha="right", fontsize=6)
    ax.set_xscale("log"); ax.set_xticks([0.2, 0.5, 1, 2]); ax.set_xticklabels(["0.2", "0.5", "1", "2"])
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter()); ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xlabel("Leiden resolution"); ax.set_ylabel(f"{'Mean ARI' if metric == 'ARI' else 'Lowest cluster Jaccard'} (subsamples)"); ax.set_ylim(0, 1.05); ax.legend(loc="lower left")


def embedding_panel(ax, xy, labels, colors, s=6, title=None, basis="UMAP"):
    labels = pd.Series(labels).astype(str).values
    for l in colors:
        m = labels == l
        if m.any(): ax.scatter(xy[m, 0], xy[m, 1], s=s, c=colors[l], lw=0, label=f"{l} ({m.sum()})", rasterized=True)
    ax.set_xticks([]); ax.set_yticks([]); [ax.spines[k].set_visible(False) for k in ["left", "bottom"]]
    x0, y0 = xy.min(0); dx, dy = np.ptp(xy, 0) * 0.12
    ax.annotate("", (x0 + dx, y0), (x0, y0), arrowprops=dict(arrowstyle="->", lw=0.6)); ax.annotate("", (x0, y0 + dy), (x0, y0), arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.text(x0, y0 - dy * 0.25, f"{basis}1", fontsize=6, va="top"); ax.text(x0 - dx * 0.25, y0, f"{basis}2", fontsize=6, rotation=90, ha="right")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), markerscale=1.5, handletextpad=0.2)
    if title: ax.set_title(title)


def dotplot_panel(ax, frac, mean_z, row_colors=None, vmax=2, size_max=40, min_frac=0.05):
    """frac, mean_z: DataFrames rows = groups, cols = genes. Dot size = detected fraction, colour = z-scored mean."""
    R, Cc = frac.shape
    for i, r in enumerate(frac.index):
        for j, c in enumerate(frac.columns):
            f = frac.loc[r, c]
            if f < min_frac: continue
            ax.scatter(j, i, s=size_max * f, c=[[mean_z.loc[r, c]]], cmap="RdBu_r", vmin=-vmax, vmax=vmax, lw=0.3, edgecolors="#444444")
    ax.set_xticks(range(Cc)); ax.set_xticklabels(frac.columns, rotation=90, style="italic"); ax.set_yticks(range(R)); ax.set_yticklabels(frac.index)
    if row_colors: [t.set_color(row_colors.get(t.get_text(), "black")) for t in ax.get_yticklabels()]
    ax.set_xlim(-0.6, Cc - 0.4); ax.set_ylim(R - 0.4, -0.6)
    sm = mpl.cm.ScalarMappable(cmap="RdBu_r", norm=mpl.colors.Normalize(-vmax, vmax))
    cb = plt.colorbar(sm, ax=ax, fraction=0.025, pad=0.01); cb.set_label("Mean expression (z)", fontsize=6); cb.outline.set_linewidth(0.4)
    for f in (0.25, 0.5, 1.0): ax.scatter([], [], s=size_max * f, c="white", edgecolors="#444444", lw=0.4, label=f"{int(f * 100)}%")
    ax.legend(title="Detected", loc="upper left", bbox_to_anchor=(1.08, 0.45), labelspacing=0.8)


def dotplot_data(X, var_names, genes, labels, order=None):
    """Counts (cells x genes, sparse or dense) -> (frac, mean_z) tables for dotplot_panel.
    frac = fraction of cells with >= 1 count; mean_z = mean log CP10k, z-scored across rows (groups)."""
    import scipy.sparse as sp
    X = sp.csr_matrix(X); vn = list(var_names); idx = [vn.index(g) for g in genes]
    s = np.asarray(X.sum(1)).ravel(); s[s == 0] = 1
    sub = X[:, idx].toarray(); L = np.log1p(sub / s[:, None] * 1e4)
    lab = pd.Series(np.asarray(labels).astype(str))
    frac = pd.DataFrame(sub > 0, columns=genes).groupby(lab.values).mean(); mean = pd.DataFrame(L, columns=genes).groupby(lab.values).mean()
    if order is not None: frac, mean = frac.loc[list(order)], mean.loc[list(order)]
    z = (mean - mean.mean()) / mean.std(ddof=0).replace(0, 1)
    return frac, z


def heatmap_panel(ax, M, vmin=0, vmax=1, cmap="RdBu_r", fmt="{:.2f}", bold_above=None, cbar_label="AUROC (0.5 = chance)"):
    im = ax.imshow(M.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            if np.isnan(v): continue
            ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=6, color="white" if abs(v - (vmin + vmax) / 2) > 0.3 * (vmax - vmin) else "black",
                    fontweight="bold" if bold_above is not None and v >= bold_above else "normal")
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=45, ha="right"); ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index)
    [ax.spines[k].set_visible(False) for k in ax.spines]
    cb = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label(cbar_label, fontsize=6); cb.outline.set_linewidth(0.4)


def continuity_panel(ax, d, colors, group_test=None, cont=None, xlabel="RNA programme score", ylabel="ATAC programme score"):
    """d: rows of nucleus_scores.tsv for one group x test. Per-label points + within-label fits; stats printed on panel."""
    for l, dd in d.groupby("label"):
        ax.scatter(dd.rna_contrast, dd.atac_score, s=8, c=colors.get(l, "#888888"), lw=0, alpha=0.85, label=f"{l} ({len(dd)})")
        if len(dd) >= 8:
            b = np.polyfit(dd.rna_contrast, dd.atac_score, 1); xx = np.linspace(dd.rna_contrast.min(), dd.rna_contrast.max(), 10)
            ax.plot(xx, np.polyval(b, xx), color=colors.get(l, "#888888"), lw=1)
    txt = []
    if group_test is not None: txt.append(f"AUROC {group_test.auroc:.2f} (P = {group_test.p_perm:.2g})")
    if cont is not None: txt += [f"ρ ATAC–RNA {cont.rho:.2f} (P = {cont.p:.1g})", f"ΔAIC step − slope {cont.dAIC_step_minus_slope:+.1f}"]
    if txt: ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, va="top", fontsize=6, bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.legend(loc="lower right", handletextpad=0.1)


def depth_audit_panel(ax, neighbours):
    """Bar pair per sample: shallow share vs shallow fraction among shallow nuclei's neighbours."""
    x = np.arange(len(neighbours))
    ax.bar(x - 0.2, neighbours.shallow_share, 0.4, color="#BBBBBB", label="shallow share of sample")
    ax.bar(x + 0.2, neighbours.shallow_neighbours_of_shallow, 0.4, color="#D55E00", label="shallow among neighbours of shallow nuclei")
    ax.set_xticks(x); ax.set_xticklabels(neighbours["sample"], rotation=45, ha="right"); ax.set_ylabel("Fraction"); ax.set_ylim(0, 1); ax.legend(loc="upper left")


def workflow_panel(ax, steps, colors=None, tools=None):
    """Simple top-to-bottom workflow: steps = list of (title, body). tools = {step_index: 'scanpy'} badges."""
    ax.axis("off"); n = len(steps); h = 1 / n
    for i, (t, body) in enumerate(steps):
        y = 1 - (i + 0.5) * h; c = (colors or {}).get(i, "#DCE8F4")
        ax.add_patch(mpl.patches.FancyBboxPatch((0.02, y - h * 0.38), 0.96, h * 0.76, boxstyle="round,pad=0.01,rounding_size=0.02", fc=c, ec="#2E6DA4", lw=0.7, transform=ax.transAxes))
        ax.text(0.05, y + h * 0.18, f"{i + 1}  {t}", transform=ax.transAxes, fontweight="bold", va="center", fontsize=7)
        ax.text(0.05, y - h * 0.1, body, transform=ax.transAxes, va="center", fontsize=6)
        if tools and i in tools:
            ax.text(0.95, y + h * 0.18, tools[i], transform=ax.transAxes, ha="right", va="center", fontsize=5.5, color="white", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.25", fc="#555555", ec="none"))
        if i < n - 1: ax.annotate("", xy=(0.5, y - h * 0.62), xytext=(0.5, y - h * 0.38), xycoords="axes fraction", textcoords="axes fraction",
                                  arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555555"))
