"""Heatmaps of measured RNA for de novo graph-cluster markers."""
from pathlib import Path
import textwrap

import matplotlib.pyplot as plt
from matplotlib import colors
import numpy as np
import pandas as pd

from discovery_figures import INK, MUTED, sort_key
from figures import save


def marker_candidates(markers, groups):
    """Keep positive, more prevalent markers, in the original differential-test rank order."""
    de = markers.copy()
    de["cluster"] = de.cluster.astype(str)
    for col in ["rank", "avg_log2FC", "p_adj", "pct_in", "pct_out"]:
        de[col] = pd.to_numeric(de[col], errors="raise")
    de = de.loc[de.cluster.isin(groups) & (de["rank"] >= 1) & (de.avg_log2FC > 0)
                & (de.p_adj < 0.05) & (de.pct_in > de.pct_out)]
    return de.sort_values(["rank", "gene"]).drop_duplicates(["cluster", "gene"])


def expression_for_genes(rna, genes, groups):
    columns = ["cluster", "gene", "pct", "avg_expr"]
    if isinstance(rna, pd.DataFrame):
        chunks = [rna[columns]]
    else:
        chunks = pd.read_csv(rna, sep="\t", usecols=columns, dtype={"cluster": str, "gene": str},
                             chunksize=100_000)
    rows = []
    for values in chunks:
        keep = values.gene.isin(genes) & values.cluster.astype(str).isin(groups)
        if keep.any():
            rows.append(values.loc[keep, columns])
    if not rows:
        return pd.DataFrame(columns=columns)
    data = pd.concat(rows, ignore_index=True)
    data["cluster"] = data.cluster.astype(str)
    if data.duplicated(["cluster", "gene"]).any():
        raise ValueError("A gene has more than one expression record within a cluster; check the parent subset.")
    return data


def select_markers(de, measured, groups, count):
    """Assign at most one new representative per cluster per round, preserving supplied DE ranks."""
    candidates = de.merge(measured.dropna(subset=["avg_expr"])[["cluster", "gene"]],
                          validate="one_to_one", on=["cluster", "gene"])
    choices = {group: iter(candidates.loc[candidates.cluster == group].itertuples(index=False))
               for group in groups}
    used, records = set(), []
    for priority in range(1, count + 1):
        for group in groups:
            choice = next((row for row in choices[group] if row.gene not in used), None)
            if choice is not None:
                used.add(choice.gene)
                records.append(dict(**choice._asdict(), display_rank=priority))
    return pd.DataFrame(records)


def display_identity(label, cluster):
    if " | " in label:
        label = label.split(" | ", 1)[1].removesuffix(" (" + cluster + ")")
    return textwrap.shorten(label, width=40, placeholder="…")


def draw_page(values, selection, groups, info, stem, scope, unit, page, total):
    genes = selection.gene.tolist()
    matrix = values.pivot(index="cluster", columns="gene", values="z_across_clusters").loc[groups, genes]
    width = max(7.6, 4.65 + 0.26 * len(genes))
    height = max(3.5, 2.45 + 0.255 * len(groups))
    fig = plt.figure(figsize=(width, height))
    grid = fig.add_gridspec(3, 1, height_ratios=[0.23, max(0.64, 0.245 * len(groups)), 0.13],
                            left=min(0.46, 2.9 / width), right=0.975, bottom=0.48 / height,
                            top=1 - 0.67 / height, hspace=0.12)
    blocks, ax, blank = [fig.add_subplot(grid[i]) for i in range(3)]
    blank.axis("off")
    # Bar underneath the gene labels, separate from the measured expression raster.
    cmap = colors.LinearSegmentedColormap.from_list("RNA z", ["#355e85", "#8ab8cb", "#faf9f3",
                                                               "#e4a16b", "#983f39"])
    cmap.set_bad("#a7a9aa")
    image = ax.imshow(np.ma.masked_invalid(matrix.to_numpy(dtype=float)), vmin=-2, vmax=2, cmap=cmap,
                      aspect="auto", interpolation="nearest")
    ax.set_yticks(np.arange(len(groups)))
    group_labels = [f"C{g}   {display_identity(str(info.at[g, 'identity']), g)}   ({info.at[g, 'n']:,})"
                    for g in groups]
    ax.set_yticklabels(group_labels, fontsize=8.5)
    ax.set_xticks(np.arange(len(genes)))
    ax.set_xticklabels(genes, rotation=62, ha="right", rotation_mode="anchor", fontsize=8.5, style="italic")
    ax.tick_params(axis="both", length=0, pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    blocks.set(xlim=(-0.5, len(genes) - 0.5), ylim=(0, 1))
    blocks.axis("off")
    for owner, block in selection.reset_index(drop=True).groupby("owner_cluster", sort=False):
        left, right = block.index[0] - 0.5, block.index[-1] + 0.5
        blocks.plot([left + 0.08, right - 0.08], [0.08, 0.08], color=MUTED, linewidth=0.8)
        blocks.text((left + right) / 2, 0.23, f"C{owner}", fontsize=8, ha="center", color=MUTED)
        if block.index[0] > 0:
            ax.axvline(left, color="white", linewidth=1.0)
    fig.text(0.018, 1 - 0.22 / height, scope, fontsize=13, fontweight="bold", va="center", color=INK)
    fig.text(0.018, 1 - 0.46 / height, f"Cluster markers · {len(info)} clusters · {info.n.sum():,} {unit}"
             + (f"  |  page {page} of {total}" if total > 1 else ""),
             fontsize=9, color=MUTED, va="center")
    # The renderer supplies the true rotated-label extent on this backend, including long gene symbols.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    label_depth = max(text.get_window_extent(renderer).height for text in ax.get_xticklabels()) / fig.dpi
    footer_y = ax.get_position().y0 - (label_depth + 0.29) / height
    bar = fig.add_axes([ax.get_position().x0, footer_y, 0.105, 0.095 / height])
    cb = fig.colorbar(image, cax=bar, orientation="horizontal", ticks=[-2, 0, 2])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7, length=2, width=0.5, pad=2)
    legend = "Relative RNA expression (gene-wise z)"
    if matrix.isna().any().any():
        legend += "  ·  gray = missing or constant"
    fig.text(bar.get_position().x1 + 0.014, footer_y + 0.045 / height, legend, fontsize=8,
             color=MUTED, va="center")
    save(fig, str(stem))


def render_marker_heatmap(cells, markers, rna, stem, *, cluster_col="cluster", label_col="broad_label",
                          scope="Broad graph clusters", unit="cells", genes_per_group=5):
    """Export ranked markers, measured RNA, unclipped z-scores and paginated PNG/PDF figures."""
    stem = Path(stem)
    result = dict(pages=[], status="skipped", reason="", markers_path=None, matrix_path=None)
    if genes_per_group < 1:
        raise ValueError("genes_per_group must be positive")
    if cells.empty or cells[cluster_col].dropna().nunique() < 2 or markers.empty:
        result["reason"] = "At least two graph clusters and a positive-marker table are required."
        return result
    if cells[cluster_col].isna().any() or cells.duplicated("barcode").any():
        raise ValueError("Expected exactly one graph cluster per barcode in this library and analysis.")
    members = cells[[cluster_col, label_col]].copy()
    members[cluster_col] = members[cluster_col].astype(str)
    members[label_col] = members[label_col].fillna("Unresolved")
    grouped = members.groupby(cluster_col)
    if (grouped[label_col].nunique() != 1).any():
        raise ValueError("Graph cluster has multiple working labels.")
    info = grouped.agg(identity=(label_col, "first"), n=(label_col, "size"))
    groups = sorted(info.index, key=sort_key)
    candidates = marker_candidates(markers, groups)
    measured = expression_for_genes(rna, set(candidates.gene), groups)
    chosen = select_markers(candidates, measured, groups, genes_per_group)
    if chosen.empty:
        result["reason"] = "No measured positive marker passed adjusted P < 0.05 and higher within-cluster detection."
        return result
    chosen = chosen.rename(columns={"cluster": "owner_cluster", "rank": "de_rank"})
    chosen["owner_identity"] = chosen.owner_cluster.map(info.identity)
    chosen["owner_n"] = chosen.owner_cluster.map(info.n)
    chosen["group_order"] = chosen.owner_cluster.map({g: i for i, g in enumerate(groups)})
    chosen = chosen.sort_values(["group_order", "display_rank"]).reset_index(drop=True)
    full = pd.MultiIndex.from_product([groups, chosen.gene], names=["cluster", "gene"])
    values = measured.set_index(["cluster", "gene"]).reindex(full).reset_index()
    means = values.groupby("gene")["avg_expr"]
    sd = means.transform("std", ddof=0)
    values["z_across_clusters"] = (values.avg_expr - means.transform("mean")) / sd.where(sd > 0)
    values["identity"] = values.cluster.map(info.identity)
    values["n_cells"] = values.cluster.map(info.n)
    stem.parent.mkdir(parents=True, exist_ok=True)
    result.update(status="ok", markers_path=stem.with_name(stem.name + "_markers.tsv"),
                  matrix_path=stem.with_name(stem.name + "_matrix.tsv.gz"))
    chosen.drop(columns="group_order").to_csv(result["markers_path"], sep="\t", index=False)
    values.to_csv(result["matrix_path"], sep="\t", index=False, na_rep="NA")
    gene_pages = [chosen.iloc[i:i+25] for i in range(0, len(chosen), 25)]
    row_pages = [groups[i:i+24] for i in range(0, len(groups), 24)]
    total = len(gene_pages) * len(row_pages)
    for row_groups in row_pages:
        for genes in gene_pages:
            number = len(result["pages"]) + 1
            page = stem.with_name(f"{stem.name}_p{number:02d}")
            draw_page(values, genes, row_groups, info, page, scope, unit, number, total)
            result["pages"].append(page)
    return result
