"""Build the manuscript overview from a discovery run's measured RNA and UMAP."""
import argparse
import re
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, to_hex
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from figures import set_style
from discovery_figures import PALETTE

GROUP = "broad_label"


def read_table(path):
    return pd.read_csv(path, sep="\t", dtype={"cluster": str}, keep_default_na=False)


def summarize(cells, rna, capture):
    """Combine graph-cluster results using cell denominators on the linear scale."""
    identifiers = cells[[GROUP, capture, "barcode", "cluster"]]
    if identifiers.isna().any().any() or identifiers.eq("").any().any():
        raise ValueError("Each plotted cell requires an identity, capture, barcode and cluster.")
    if cells.duplicated([capture, "barcode"]).any():
        raise ValueError("Duplicate capture and barcode in the cell table.")
    if cells.groupby("cluster")[GROUP].nunique().gt(1).any():
        raise ValueError("Per-cluster RNA requires one broad label per graph cluster.")
    sizes = cells.groupby(["cluster", GROUP]).size().rename("cluster_n").reset_index()
    comp = pd.crosstab(cells[capture], cells[GROUP]).rename_axis(index="capture", columns=GROUP)
    comp = comp.stack().rename("n").reset_index()
    comp["capture_total"] = comp.groupby("capture")["n"].transform("sum")
    comp["percent"] = 100 * comp["n"] / comp["capture_total"]

    fields = ["gene", "cluster", "pct", "avg_expr"]
    rna = rna[fields]
    if rna.empty:
        empty = pd.DataFrame(columns=[GROUP, "gene", "n", "pct", "mean_cp10k", "avg_expr",
                                      "log_mean_excess", "detection_excess", "z"])
        return comp, empty
    if rna.duplicated(["cluster", "gene"]).any() or set(rna.cluster) != set(sizes.cluster):
        raise ValueError("Expression and cell tables must describe the same unique graph clusters.")
    if rna.groupby("gene").size().ne(len(sizes)).any():
        raise ValueError("RNA table is incomplete. Provide explicit zeros for unexpressed cluster–gene pairs.")
    if not np.isfinite(rna[["pct", "avg_expr"]]).all().all() or not rna.pct.between(0, 100).all() or rna.avg_expr.lt(0).any():
        raise ValueError("RNA means and detection percentages must be finite and nonnegative.")
    merged = rna.merge(sizes, on="cluster", validate="many_to_one")
    merged["n_detected"] = merged.pct * merged.cluster_n / 100
    merged["cp10k_sum"] = np.expm1(merged.avg_expr) * merged.cluster_n
    out = merged.groupby([GROUP, "gene"], as_index=False)[["cluster_n", "n_detected", "cp10k_sum"]].sum()
    out = out.rename(columns={"cluster_n": "n"})
    out["pct"] = 100 * out.n_detected / out.n
    out["mean_cp10k"] = out.cp10k_sum / out.n
    out["avg_expr"] = np.log1p(out.mean_cp10k)
    other_n = out.groupby("gene").n.transform("sum") - out.n
    other_sum = out.groupby("gene").cp10k_sum.transform("sum") - out.cp10k_sum
    other_detected = out.groupby("gene").n_detected.transform("sum") - out.n_detected
    out["log_mean_excess"] = out.avg_expr - np.log1p(other_sum.clip(lower=0).div(other_n.where(other_n > 0)))
    out["detection_excess"] = out.pct - 100 * other_detected.div(other_n.where(other_n > 0))
    averages = out.groupby("gene").avg_expr
    deviation = averages.transform("std", ddof=0)
    out["z"] = ((out.avg_expr - averages.transform("mean")) / deviation.where(deviation > 1e-9)).fillna(0)
    return comp, out.drop(columns=["cp10k_sum", "n_detected"])


def label_key(value):
    return re.sub(r"[\W_]+", "", str(value).casefold())


def representatives(cells, data, de, panel, count):
    """Select measured group-enriched genes, allocating each display gene once."""
    if count <= 0:
        raise ValueError("markers_per_label must be positive.")
    groups = cells.groupby(GROUP).size().sort_values(ascending=False, kind="stable").index.tolist()
    single_group = len(groups) == 1
    panel_sets = {}
    for lineage, part in panel.groupby("lineage", sort=False):
        panel_sets[label_key(lineage)] = {str(g).casefold(): i for i, g in enumerate(part.gene)}
    de = de.merge(cells[["cluster", GROUP]].drop_duplicates(), on="cluster", validate="many_to_one")
    for column in ["p_adj", "avg_log2FC", "rank"]:
        de[column] = pd.to_numeric(de[column], errors="coerce")
    de = de.loc[(de.p_adj < 0.05) & (de.avg_log2FC > 0)]
    de = de.groupby([GROUP, "gene"]).agg(de_rank=("rank", "min")).reset_index()
    candidates = data.merge(de, on=[GROUP, "gene"], how="left")
    ranked = {}
    for label in groups:
        rows = candidates[candidates[GROUP].eq(label)].copy()
        rows["panel_rank"] = rows.gene.str.casefold().map(panel_sets.get(label_key(label), {}))
        rows = rows[rows.pct.gt(0)]
        if not single_group:
            rows = rows[rows.log_mean_excess.gt(0) & rows.detection_excess.gt(0)]
        rows = rows[rows.panel_rank.notna() | (rows.de_rank.notna() & ~rows.gene.str.match(r"^(MT-|RPS[0-9]|RPL[0-9])", case=False))]
        rows["source"] = np.where(rows.panel_rank.notna(), "marker panel", "graph-cluster DE")
        ranked[label] = rows.sort_values(
            ["panel_rank", "detection_excess", "log_mean_excess", "de_rank", "gene"],
            ascending=[True, False, False, True, True], kind="stable").to_dict("records")
    # Round robin gives small groups a chance to keep a representative.
    used = set()
    chosen = []
    for block_rank in range(1, count + 1):
        for label in groups:
            option = next((r for r in ranked[label] if r["gene"] not in used), None)
            if option is not None:
                used.add(option["gene"])
                chosen.append(dict(**option, display_rank=block_rank))
    cols = [GROUP, "gene", "source", "display_rank", "de_rank", "pct", "detection_excess", "log_mean_excess"]
    markers = pd.DataFrame(chosen, columns=cols)
    # The source table follows the left-to-right order in panel C.
    group_order = {label: i for i, label in enumerate(groups)}
    markers = (markers.assign(_row=markers[GROUP].map(group_order))
               .sort_values(["_row", "display_rank"]).drop(columns="_row")
               .reset_index(drop=True))
    markers["figure_column"] = np.arange(1, len(markers) + 1)
    return groups, markers


def _name(label, width=24):
    return "\n".join(textwrap.wrap(str(label).replace("_", " "), width=width, break_long_words=False))


def _heading(ax, panel, title):
    ax.set_title(f"{panel}    {title}", size=10.5, fontweight="bold", loc="left", pad=9, color="#202326")


def draw(cells, comp, dots, markers, labels, palette, unit, stem, scope="broad"):
    n = len(labels)
    genes = [g for label in labels for g in markers.loc[markers[GROUP].eq(label), "gene"]]
    captures = comp.capture.unique()
    multi = len(captures) > 1
    width = max(10, 4.3 + len(genes) * 0.19)
    top_h = max(3.65, n * (0.21 if multi else 0.31) + 0.55)
    bottom_h = max(1.85, 0.29 * n + 0.35)
    fig = plt.figure(figsize=(width, top_h + bottom_h + 1.9), layout="constrained")
    outer = fig.add_gridspec(3, 1, height_ratios=[top_h, bottom_h, 0.48], hspace=0.10)
    upper = outer[0].subgridspec(1, 2, width_ratios=[1.14, 1.0], wspace=0.08)
    ax = fig.add_subplot(upper[0])
    ab = fig.add_subplot(upper[1])
    ac = fig.add_subplot(outer[1])
    key = fig.add_subplot(outer[2])
    _heading(ax, "A", "Within-lineage RNA UMAP" if scope == "local" else "RNA cell identities")
    order = np.random.default_rng(13).permutation(len(cells))
    coords = cells.iloc[order]
    ax.scatter(coords.umap_1, coords.umap_2, c=coords[GROUP].map(palette),
               s=np.clip(155 / np.sqrt(len(cells)), 0.35, 7), linewidths=0, rasterized=True)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_axis_off()
    for end in [(0.17, 0.07), (0.055, 0.21)]:
        ax.annotate("", xy=end, xytext=(0.055, 0.07), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-|>", color="#39434b", lw=0.8, mutation_scale=6))
    ax.text(0.125, 0.028, "UMAP 1", transform=ax.transAxes, ha="center", fontsize=6)
    ax.text(0.03, 0.145, "UMAP 2", transform=ax.transAxes, rotation=90, va="center", fontsize=6)
    _heading(ab, "B", "Composition by capture" if multi else f"Composition of {captures[0]}")
    counts = comp.groupby(GROUP).n.sum().reindex(labels)
    if multi:
        fractions = comp.pivot(index="capture", columns=GROUP, values="percent").reindex(captures)
        left = np.zeros(len(captures))
        for label in labels:
            ab.barh(range(len(captures)), fractions[label], left=left, color=palette[label], height=0.55)
            left += fractions[label].to_numpy()
        totals = comp.groupby("capture").capture_total.first()
        ab.set_yticks(range(len(captures)), [f"{c} (n={totals[c]:,})" for c in captures])
        ab.set_xlim(0, 100)
        ab.set_xlabel(f"Retained {unit} (%)")
    else:
        y = np.arange(n)
        ab.barh(y, 100 * counts / len(cells), color=[palette[k] for k in labels], height=0.53)
        for i, value in enumerate(counts):
            percent = value * 100 / len(cells)
            ab.annotate(f"{value:,}  ({percent:.1f}%)", (percent, i), (4, 0),
                        textcoords="offset points", va="center", fontsize=7, clip_on=False)
        ab.set_yticks(y, [_name(label, 31) for label in labels], fontsize=7.2)
        ab.set_xlim(0, 100 * counts.max() / len(cells) * 1.35 + 1)
        ab.set_xlabel(f"Retained {unit} (%)  ·  total {len(cells):,}")
    ab.invert_yaxis()
    ab.set_axisbelow(True)
    ab.grid(axis="x", color="#e7eaec", linewidth=0.5)
    ab.spines[["left", "right", "top"]].set_visible(False)
    ab.tick_params(axis="y", length=0)
    _heading(ac, "C", "Within-lineage marker expression" if scope == "local" else "RNA expression across cell identities")
    if genes:
        gi = {gene: i for i, gene in enumerate(genes)}
        ri = {label: i for i, label in enumerate(labels)}
        d = dots[dots.gene.isin(genes)]
        if n == 1:
            norm = Normalize(0, max(d.avg_expr.max(), 1e-8), clip=True)
            cmap = plt.get_cmap("viridis")
            values, color_ticks, color_label = d.avg_expr, None, "Mean RNA, log(1 + CP10k)"
        else:
            norm = Normalize(-2, 2, clip=True)
            cmap = plt.get_cmap("RdBu_r")
            values, color_ticks, color_label = d.z, [-2, 0, 2], "Mean RNA per gene (z score)"
        ac.scatter(d.gene.map(gi), d[GROUP].map(ri), s=91 * (d.pct / 100),
                   c=values, cmap=cmap, norm=norm, linewidths=0, zorder=3)
        for label in labels:
            block = markers.loc[markers[GROUP].eq(label), "gene"]
            if len(block):
                ac.add_patch(Rectangle((gi[block.iloc[0]] - 0.47, ri[label] - 0.46),
                                       len(block) - 0.06, 0.92, facecolor="none",
                                       edgecolor=palette[label], linewidth=0.85, zorder=2))
        ac.set_xticks(range(len(genes)), genes, rotation=65, ha="right", fontstyle="italic", fontsize=7.5)
        ac.set_xlim(-0.6, len(genes) - 0.45)
    else:
        message = ("One identity. Between-group marker contrasts unavailable." if n == 1
                   else "No group-enriched markers with measured RNA available.")
        ac.text(0.5, 0.5, message, transform=ac.transAxes, ha="center", va="center", size=8)
        ac.set_xticks([])
        ac.set_xlim(0, 1)
    ac.set_yticks(range(n), [_name(label, 31) for label in labels], fontsize=7.3)
    ac.tick_params(axis="y", length=0, pad=10)
    for y, label in enumerate(labels):
        ac.add_patch(Rectangle((-0.005, y - 0.40), 0.004, 0.80, transform=ac.get_yaxis_transform(),
                               color=palette[label], clip_on=False, linewidth=0))
    ac.set_ylim(n - 0.48, -0.53)
    ac.tick_params(axis="x", length=0, pad=2)
    ac.grid(axis="y", color="#eef0f1", linewidth=0.5, zorder=0)
    for spine in ac.spines.values():
        spine.set_visible(False)
    key.set_axis_off()
    if genes:
        cb = key.inset_axes([0.04, 0.62, 0.21, 0.17])
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cb, orientation="horizontal", ticks=color_ticks)
        cb.set_xlabel(color_label, fontsize=7)
        cb.tick_params(labelsize=6, pad=1)
        sizes = [0.25, 0.50, 0.75, 1.0]
        handles = [key.scatter([], [], s=91 * p, color="#55636a", linewidths=0, label=f"{int(100*p)}%") for p in sizes]
        if n == 1:
            key.text(0.99, 0.40, "One identity; marker specificity\ncannot be estimated.", transform=key.transAxes,
                     ha="right", va="center", fontsize=7)
        key.legend(handles=handles, loc="center left", bbox_to_anchor=(0.35, 0.37), ncol=4,
                   title=f"Fraction of {unit} expressing RNA", title_fontsize=7, fontsize=7, handletextpad=0.35)
    fig.savefig(str(stem) + ".png", dpi=300, facecolor="white")
    fig.savefig(str(stem) + ".pdf", facecolor="white")
    plt.close(fig)


def render_plate(cells, rna, de, stem, *, sample="Library", unit="cells", capture_col=None, markers_per_label=3, panel=None, scope="broad"):
    """Render a broad or within-lineage joint embedding and same-cell expression.

    Cells need barcode, cluster, broad_label (the identity being displayed), and
    umap_1/umap_2. RNA needs gene, cluster, pct (0–100), avg_expr
    (log1p(mean CP10k)). DE needs gene, cluster, rank, p_adj, avg_log2FC.
    A panel DataFrame optionally supplies lineage and gene in preferred order.
    """
    if scope not in ("broad", "local"):
        raise ValueError("scope must be broad or local.")
    stem = Path(stem)
    cells = cells.copy()
    cells["cluster"] = cells.cluster.astype(str)
    rna = rna.assign(cluster=rna.cluster.astype(str))
    de = de.assign(cluster=de.cluster.astype(str))
    p = pd.DataFrame(columns=["lineage", "gene"]) if panel is None else panel
    capture = capture_col or next((k for k in ("capture", "sample", "library") if k in cells), "_capture")
    if capture not in cells:
        if capture_col:
            raise KeyError(f"Missing capture column {capture_col}")
        cells[capture] = sample
    if not np.isfinite(cells[["umap_1", "umap_2"]]).all().all() or not len(cells):
        raise ValueError("Overview requires finite UMAP coordinates and at least one retained cell.")
    comp, data = summarize(cells, rna, capture)
    labels, markers = representatives(cells, data, de, p, markers_per_label)
    palette = {label: PALETTE[i] if i < len(PALETTE) else to_hex(plt.get_cmap("turbo")((0.17 + i * 0.618) % 1)) for i, label in enumerate(labels)}
    dots = data[data.gene.isin(markers.gene)].copy()
    comp["color"] = comp[GROUP].map(palette)
    cells["color"] = cells[GROUP].map(palette)
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = {k: Path(str(stem) + ext) for k, ext in {"png": ".png", "pdf": ".pdf", "dots": "_dot.tsv", "composition": "_composition.tsv", "markers": "_markers.tsv", "cells": "_cells.tsv"}.items()}
    positions = cells[["barcode", capture, "cluster", GROUP, "umap_1", "umap_2", "color"]].rename(columns={capture: "capture"})
    for name, table in [("dots", dots), ("composition", comp), ("markers", markers), ("cells", positions)]:
        table.to_csv(paths[name], sep="\t", index=False)
    with matplotlib.rc_context():
        set_style()
        draw(cells, comp, dots, markers, labels, palette, unit, stem, scope=scope)
    return paths


def render_overview(analysis, stem, *, sample="Library", unit="cells", capture_col=None, markers_per_label=3, panel=None):
    analysis = Path(analysis)
    cells = read_table(analysis / "broad_cells.tsv")
    rna = analysis / "broad_rna_means.tsv.gz"
    if not rna.exists():
        rna = analysis / "broad_dot.tsv"
    de = read_table(analysis / "broad_markers.tsv")
    panel_path = Path(panel) if panel is not None else analysis / "panel_coverage.tsv"
    p = None
    if panel_path.exists():
        p = read_table(panel_path)
        if "matched_feature" in p:
            p = p[p.status.eq("matched")].copy()
            p["gene"] = p.matched_feature
    elif panel is not None:
        raise FileNotFoundError(panel_path)
    return render_plate(cells, read_table(rna), de, stem, sample=sample, unit=unit, capture_col=capture_col,
                        markers_per_label=markers_per_label, panel=p)



if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--analysis", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path, help="Output filename stem")
    cli.add_argument("--sample", default="Library")
    cli.add_argument("--unit", default="cells", choices=("cells", "nuclei"))
    cli.add_argument("--capture-col")
    cli.add_argument("--markers-per-label", type=int, default=3)
    cli.add_argument("--panel", type=Path, help="Optional lineage and gene TSV in intended display order")
    args = cli.parse_args()
    render_overview(args.analysis, args.out, sample=args.sample, unit=args.unit, capture_col=args.capture_col,
                    markers_per_label=args.markers_per_label, panel=args.panel)
