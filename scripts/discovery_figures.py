"""Static figures for RNA-only discovery reports. Each output has a PDF and PNG."""
import math
import re
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, ticker
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from figures import set_style, save

INK = "#202e34"
MUTED = "#53676c"
TEAL = "#087e78"
GREY = "#829099"
GOLD = "#ad5323"
PALETTE = [
    "#2573a3",
    "#c65e28",
    "#299183",
    "#875780",
    "#74863e",
    "#ac4c6b",
    "#447e8e",
    "#a18a36",
    "#796eb0",
    "#775b49",
    "#6095bc",
    "#55715b",
    "#c68057",
    "#74798c",
    "#42648d",
    "#50734d",
    "#bd7940",
    "#795a6e",
    "#64a599",
    "#9a7053",
]
CMAP = colors.LinearSegmentedColormap.from_list(
    "RNA", ["#f1f5e7", "#bed8bc", "#6bada2", "#287e7d", "#134e60", "#172e4b"]
)


def style():
    set_style()
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 12.5,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "font.sans-serif": ["DejaVu Sans"],
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.edgecolor": "#829095",
            "axes.titleweight": "bold",
            "savefig.pad_inches": 0.17,
            "figure.facecolor": "white",
        }
    )


def sort_key(value):
    return [int(token) if token.isdigit() else token.lower() for token in re.split(r"(\d+)", str(value))]


def plot_qc(qc, flow, cut_features, cut_mt, stem, unit="cells", count_unit="UMIs"):
    names = {
        "input_cellranger_filtered": "Cell Ranger calls",
        "input_cellbender_filtered": "CellBender calls",
        "after_min_features": "Gene filter",
        "after_mitochondrial_filter": "Mitochondrial filter",
        "after_scDblFinder_singlets": "Called singlets",
        "retained_singlets": "Final retained",
        "retained_cells": "Final retained",
        "input_counts": "Input profiles",
    }
    flow = flow[~flow.step.isin(["mitochondrial_filter_not_assessed", "doublets_not_assessed"])]
    has_mt = "percent.mt" in qc and qc["percent.mt"].notna().any()
    if has_mt:
        fig, axs = plt.subplots(2, 2, figsize=(9.5, 6.35), constrained_layout=True)
        ax = axs[0, 0]
        metric_axes = list(axs.ravel()[1:])
    else:
        fig = plt.figure(figsize=(9.5, 5.5), constrained_layout=True)
        grid = fig.add_gridspec(2, 2)
        ax = fig.add_subplot(grid[:, 0])
        metric_axes = [fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1])]
    stages = [names.get(x, str(x).replace("_", " ")) for x in flow.step]
    y = np.arange(len(flow))
    ax.barh(y, flow.n, height=0.56, color=[GREY] * (len(y) - 1) + [TEAL])
    for i, n in enumerate(flow.n):
        ax.text(n + max(flow.n) * 0.02, i, f"{n:,}", ha="left", va="center", fontsize=9)
    ax.set_yticks(y)
    ax.set_yticklabels(stages)
    ax.set_xlim(0, max(flow.n) * 1.28)
    ax.set_ylim(len(y) - 0.4, -0.75)
    ax.set_xlabel("Profiles remaining")
    ax.set_title("A   Sequential cell filtering", loc="left", pad=11)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=4, integer=True))
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    for ax, col, title, xlabel, threshold in zip(
        metric_axes,
        ["nCount_RNA", "nFeature_RNA", "percent.mt"],
        ["B   Library size", "C   Gene complexity", "D   Mitochondrial signal"],
        [
            ("RNA molecules (UMIs)" if count_unit == "UMIs" else "RNA " + count_unit),
            "Detected genes",
            "Mitochondrial " + count_unit + " (%)",
        ],
        [None, cut_features, cut_mt],
    ):
        for label, mask, color, ls in [
            ("All input", np.ones(len(qc), dtype=bool), GREY, "-"),
            ("Retained", qc.retained_flag, TEAL, "--"),
        ]:
            v = np.sort(qc.loc[mask, col].dropna().values)
            if not len(v):
                continue
            ax.step(
                v,
                100 * np.arange(1, len(v) + 1) / len(v),
                where="post",
                lw=1.9,
                color=color,
                ls=ls,
                label=label,
            )
        if col != "percent.mt" and qc[col].min() > 0:
            ax.set_xscale("log")
        if threshold is not None:
            ax.axvline(threshold, color=GOLD, linestyle=":", lw=1.5)
            ax.text(
                threshold,
                101,
                f"{threshold:g}" + ("%" if col == "percent.mt" else ""),
                fontsize=9,
                va="bottom",
                ha="center",
                color=GOLD,
            )
        ax.set_ylim(-1, 109)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_ylabel("Cumulative " + unit + " (%)")
        ax.set_xlabel(xlabel)
        ax.set_title(title, loc="left", pad=11)
        ax.grid(axis="y", color="#e5ebea", lw=0.65)
        if col == "nCount_RNA":
            ax.legend(loc="lower right", handlelength=2)
    save(fig, str(stem))


def plot_qc_joint(qc, cut_features, cut_mt, stem, unit="cells", count_unit="UMIs"):
    """Plot every input profile with both measured coordinates; preserve zero-depth profiles."""
    panels = [("nFeature_RNA", "Detected genes", cut_features)]
    if "percent.mt" in qc and qc["percent.mt"].notna().any():
        panels.append(("percent.mt", "Mitochondrial " + count_unit + " (%)", cut_mt))
    depth = pd.to_numeric(qc.nCount_RNA, errors="raise")
    fig, axs = plt.subplots(1, len(panels), figsize=(5.05 * len(panels), 4.0),
                            constrained_layout=True, squeeze=False)
    for i, (col, ylabel, cutoff) in enumerate(panels):
        ax = axs[0, i]
        y = pd.to_numeric(qc[col], errors="raise")
        measured = depth.notna() & y.notna()
        if (depth[measured] < 0).any() or (y[measured] < 0).any():
            raise ValueError("Depth and QC metrics must be nonnegative.")
        for status, name, color in [(True, "Retained", TEAL), (False, "Excluded", GOLD)]:
            subset = measured & (qc.retained_flag == status)
            ax.scatter(depth[subset], y[subset], s=6, alpha=0.4, color=color, linewidths=0,
                       rasterized=True, label=f"{name} ({subset.sum():,})")
        if measured.any():
            # symlog includes any measured zeros in its linear interval around zero.
            if depth[measured].min() > 0:
                ax.set_xscale("log")
            else:
                ax.set_xscale("symlog", linthresh=1)
            if col == "nFeature_RNA":
                if y[measured].min() > 0:
                    ax.set_yscale("log")
                else:
                    ax.set_yscale("symlog", linthresh=1)
        if cutoff is not None and np.isfinite(cutoff):
            ax.axhline(cutoff, ls="--", color=INK, lw=0.85, label=f"QC threshold ({cutoff:g})")
        ax.set_xlabel("Library size (" + count_unit + ")")
        ax.set_ylabel(ylabel)
        ax.set_title(("A   RNA complexity" if i == 0 else "B   Mitochondrial fraction"), loc="left")
        ax.grid(color="#dfe6e5", lw=0.5)
        ax.set_axisbelow(True)
        if not measured.all():
            ax.text(0.99, 0.02, f"{(~measured).sum():,} {unit} missing a coordinate",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=MUTED)
        ax.legend(loc="upper left", markerscale=2, frameon=True, framealpha=0.9,
                  facecolor="white", edgecolor="none", fontsize=8)
    save(fig, str(stem))


def plot_screen(qc, stem, unit="cells", count_unit="UMIs"):
    score, screened = pd.DataFrame(), pd.DataFrame()
    if {"scDblFinder.class", "scDblFinder.score"}.issubset(qc):
        score = qc.loc[qc["scDblFinder.class"].isin(["singlet", "doublet"])].dropna(subset=["scDblFinder.score"])
    if {"dropletqc_empty_candidate", "nuclear_fraction", "dropletqc_damage"}.issubset(qc):
        screened = qc.loc[qc.dropletqc_empty_candidate.notna() & qc.nuclear_fraction.notna()].copy()
    if score.empty and screened.empty:
        return False
    ncols = int(not score.empty) + int(not screened.empty)
    fig, axes = plt.subplots(
        1, ncols, figsize=(9.5 if ncols == 2 else 6.5, 3.9), constrained_layout=True, squeeze=False
    )
    if not score.empty:
        ax = axes[0, 0]
        edges = np.linspace(0, 1, 31)
        for group, color, ls in [("singlet", TEAL, "-"), ("doublet", GOLD, "--")]:
            values = score.loc[score["scDblFinder.class"] == group, "scDblFinder.score"].values
            if len(values):
                perc, _ = np.histogram(values, bins=edges)
                ax.step(edges, np.r_[perc, 0] * 100 / len(values), where="post", color=color,
                        linestyle=ls, lw=1.8, label=f"{group.capitalize()} ({len(values):,})")
        ax.set(xlim=(0, 1), xlabel="scDblFinder score", ylabel=unit.capitalize() + " in bin (% within call)")
        ax.set_title(("A   " if ncols == 2 else "") + "Doublet classification", loc="left")
        ax.legend(loc="best")
        ax.grid(axis="y", lw=0.55, color="#e3ebea")
    if not screened.empty:
        ax = axes[0, -1]
        names = {
            "cell": "Cell",
            "damaged_cell": "Damage flag",
            "empty_droplet": "Excluded empty",
            "not_assessed": "Damage unassessed",
        }
        palette = {
            "cell": "#a4b9bb",
            "damaged_cell": "#b66c26",
            "empty_droplet": "#953a60",
            "not_assessed": "#4e668b",
        }
        for flag in ["cell", "not_assessed", "damaged_cell", "empty_droplet"]:
            ss = screened[screened.dropletqc_damage == flag]
            if len(ss):
                ax.scatter(
                    ss.nCount_RNA,
                    ss.nuclear_fraction,
                    s=5 if flag == "cell" else 8,
                    marker={"cell": "o", "damaged_cell": "^", "empty_droplet": "x", "not_assessed": "s"}[
                        flag
                    ],
                    alpha=0.65,
                    color=palette[flag],
                    linewidths=0.55 if flag == "empty_droplet" else 0,
                    rasterized=True,
                    label=f"{names[flag]} ({len(ss):,})",
                )
        candidate = screened.dropletqc_empty_candidate.astype(str).str.lower().isin(["true", "1"])
        retained_candidates = screened[candidate & screened.retained_flag]
        if len(retained_candidates):
            ax.scatter(
                retained_candidates.nCount_RNA,
                retained_candidates.nuclear_fraction,
                s=13,
                facecolors="none",
                edgecolors="#304d74",
                linewidths=0.48,
                marker="D",
                rasterized=True,
                label=f"Retained empty candidate ({len(retained_candidates):,})",
            )
        ax.set_xscale("log")
        ax.set_ylim(-0.02, 1.02)
        ax.set(
            xlabel=("RNA molecules (UMIs)" if count_unit == "UMIs" else "RNA " + count_unit),
            ylabel="Nuclear fraction",
        )
        ax.set_title(("B   " if ncols == 2 else "") + "DropletQC calls", loc="left")
        ax.legend(
            loc="best",
            fontsize=8,
            markerscale=2,
            labelspacing=0.3,
            frameon=True,
            framealpha=0.88,
            edgecolor="none",
        )
    save(fig, str(stem))
    return not screened.empty


def scatter_embedding(ax, cell, group_col, order, ids):
    xy = cell[["umap_1", "umap_2"]].to_numpy()
    col = dict(zip(order, [PALETTE[i % len(PALETTE)] for i in range(len(order))]))
    disp = cell.sample(frac=1, random_state=19)
    ax.scatter(
        disp.umap_1,
        disp.umap_2,
        c=disp[group_col].map(col),
        s=5 if len(cell) < 8000 else 2.8,
        linewidths=0,
        alpha=0.87,
        rasterized=True,
    )
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    for coord in [ax.xaxis, ax.yaxis]:
        coord.set_major_locator(ticker.MaxNLocator(nbins=4))
    # Use observed points near group medians and displace only colliding labels.
    xspan, yspan = np.maximum(np.ptp(xy, axis=0), 0.001)
    occupied = []
    for group in order:
        d = cell.loc[cell[group_col] == group, ["umap_1", "umap_2"]].to_numpy()
        center = np.median(d, axis=0)
        anchor = d[np.argmin(np.sum(((d - center) / [xspan, yspan]) ** 2, axis=1))]
        pos = anchor.copy()
        for rad in [0.045, 0.07, 0.1, 0.14, 0.2]:
            if all(np.linalg.norm((pos - p) / [xspan, yspan]) > 0.056 for p in occupied):
                break
            options = [
                anchor + rad * np.array([xspan * np.cos(a), yspan * np.sin(a)])
                for a in np.arange(0, 2 * np.pi, np.pi / 4)
            ]
            pos = max(options, key=lambda x: min(np.linalg.norm((x - p) / [xspan, yspan]) for p in occupied))
        occupied.append(pos)
        ax.annotate(
            str(ids[group]),
            xy=anchor,
            xytext=pos,
            ha="center",
            va="center",
            weight="bold",
            fontsize=8,
            color=INK,
            bbox=dict(boxstyle="round,pad=.17", fc="white", ec=col[group], lw=0.9, alpha=0.96),
            arrowprops=dict(arrowstyle="-", lw=0.7, color=INK, shrinkA=0, shrinkB=0),
        )
    return col


def key_grid(ax, rows, ncols, fontsize=9.5):
    ax.axis("off")
    nrows = int(math.ceil(len(rows) / ncols))
    for i, (short, desc, color) in enumerate(rows):
        col, row = divmod(i, nrows)
        x, y = col / ncols + 0.014, 1 - (row + 0.5) / nrows
        ax.text(
            x,
            y,
            short,
            transform=ax.transAxes,
            ha="left",
            va="center",
            color=color,
            fontsize=fontsize,
            weight="bold",
        )
        ax.text(
            x + (0.055 if ncols < 3 else 0.038),
            y,
            desc,
            transform=ax.transAxes,
            ha="left",
            va="center",
            color=INK,
            fontsize=fontsize,
        )


def plot_broad(cell, stem):
    labels = list(cell.broad_label.value_counts().index)
    clusters = sorted(cell.cluster.unique(), key=sort_key)
    ids = {g: chr(65 + i) if i < 26 else f"L{i+1}" for i, g in enumerate(labels)}
    legend = [
        (ids[g], f"{g}  ·  {sum(cell.broad_label==g):,}", PALETTE[i % len(PALETTE)])
        for i, g in enumerate(labels)
    ]
    cols = 2 if max(map(len, labels)) < 54 else 1
    kh = max(0.46, math.ceil(len(labels) / cols) * 0.29)
    fig = plt.figure(figsize=(10, 4.8 + kh), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[4.3, kh])
    a, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    scatter_embedding(a, cell, "broad_label", labels, ids)
    scatter_embedding(b, cell, "cluster", clusters, dict(zip(clusters, clusters)))
    # Both charts use the same coordinates and view window.
    a.set_title("A   Broad identities", loc="left")
    b.set_title("B   Expression clusters", loc="left")
    for axis, getter, setter in [("x", "get_xlim", "set_xlim"), ("y", "get_ylim", "set_ylim")]:
        lo = min(getattr(a, getter)()[0], getattr(b, getter)()[0])
        hi = max(getattr(a, getter)()[1], getattr(b, getter)()[1])
        for p in (a, b):
            getattr(p, setter)(lo, hi)
    key_grid(fig.add_subplot(gs[1, :]), legend, cols)
    save(fig, str(stem))


def short_label(label, parent):
    return re.sub(r"^" + re.escape(str(parent)) + r"\s*[|·:]\s*", "", str(label), flags=re.I)


def plot_local(cell, parent, stem, unit="cells"):
    ids = sorted(cell.subcluster.unique(), key=sort_key)
    labels = cell.drop_duplicates("subcluster").set_index("subcluster").subgroup_label
    counts = cell.subcluster.value_counts()
    fig = plt.figure(figsize=(9.4, max(4.55, 0.39 * len(ids) + 1)), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1])
    a, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    col = scatter_embedding(a, cell, "subcluster", ids, dict(zip(ids, ids)))
    a.set_title("Within-lineage embedding", loc="left")
    b.axis("off")
    b.set_title("Subcluster and " + ("nucleus" if unit == "nuclei" else "cell") + " count", loc="left")
    for i, g in enumerate(ids):
        y = 0.90 - i * min(0.16, 0.85 / max(1, len(ids) - 1))
        b.text(0.0, y, str(g), va="center", weight="bold", color=col[g], transform=b.transAxes)
        name = textwrap.fill(short_label(labels[g], parent), width=34)
        b.text(0.11, y, f"{name}  ·  {counts[g]:,}", va="center", fontsize=9.8, transform=b.transAxes)
    save(fig, str(stem))


def select_genes(markers, dot, order):
    """Select leading within-analysis positives available in the measured dot table."""
    selected = []
    available = set(dot.gene)
    quota = 3 if len(order) <= 8 else 2
    for group in order:
        m = markers.loc[markers.cluster == group].sort_values("rank", kind="stable")
        candidates = [g for g in m.gene if g in available and g not in selected]
        selected.extend(list(dict.fromkeys(candidates))[:quota])
    return selected


def plot_dot(dot, markers, order, labels, stem, unit="cells"):
    genes = select_genes(markers, dot, order)
    if markers.empty and not dot.empty:
        means = (
            dot[dot.pct > 0]
            .groupby("gene", sort=True)
            .avg_expr.mean()
            .sort_values(ascending=False, kind="stable")
        )
        genes = means.head(8).index.tolist()
    if not genes:
        return []
    # Keep every cluster in each block. Break the gene axis to keep labels at reading size.
    blocks = [list(block) for block in np.array_split(genes, math.ceil(len(genes) / 18))]
    nr = len(order)
    row_inches = max(1.05, 0.30 * nr)
    fig = plt.figure(figsize=(10.1, len(blocks) * (row_inches + 1.20) + 0.85), constrained_layout=True)
    gs = fig.add_gridspec(len(blocks) + 1, 1, height_ratios=[row_inches + 0.25] * len(blocks) + [0.49])
    all_shown = dot[dot.gene.isin(genes) & dot.cluster.isin(order)]
    vmax = max(0.5, math.ceil(all_shown.avg_expr.max() * 2) / 2)
    norm = colors.Normalize(0, vmax)
    for k, geneslice in enumerate(blocks):
        a = fig.add_subplot(gs[k])
        panel = all_shown[all_shown.gene.isin(geneslice)]
        if len(panel) != nr * len(geneslice) or panel.duplicated(["cluster", "gene"]).any():
            raise ValueError("Incomplete or duplicated cluster-by-gene dot matrix")
        x = panel.gene.map({g: i for i, g in enumerate(geneslice)})
        y = panel.cluster.map({g: i for i, g in enumerate(order)})
        a.set_axisbelow(True)
        a.grid(color="#e3ebea", lw=0.55)
        a.scatter(x, y, s=131 * panel.pct / 100, c=panel.avg_expr, cmap=CMAP, norm=norm, linewidths=0)
        a.set_xticks(range(len(geneslice)))
        a.set_xticklabels(geneslice, rotation=48, ha="right", rotation_mode="anchor", fontstyle="italic")
        a.set_yticks(range(nr))
        a.set_yticklabels(
            [textwrap.fill(f"{g}   {labels[g]}", width=33, subsequent_indent="    ") for g in order],
            fontsize=8.6,
        )
        a.tick_params(length=0, pad=4)
        a.set_xlim(-0.5, len(geneslice) - 0.5)
        a.set_ylim(nr - 0.5, -0.5)
        for spine in a.spines.values():
            spine.set_visible(False)
        if len(blocks) > 1:
            first = 1 + sum(len(previous) for previous in blocks[:k])
            a.set_title(f"Marker genes {first}–{first+len(geneslice)-1}", loc="left", fontsize=10, pad=4)
    leg = fig.add_subplot(gs[-1])
    leg.axis("off")
    cbax = leg.inset_axes([0.03, 0.38, 0.34, 0.28])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=CMAP), cax=cbax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, pad=1, labelsize=8)
    cb.ax.set_title("Mean RNA expression, log1p", fontsize=9, weight="normal", pad=4, loc="left")
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            color="#377e79",
            markersize=math.sqrt(131 * p / 100),
            label=f"{p}%",
        )
        for p in [10, 50, 100]
    ]
    leg.legend(
        handles=handles,
        loc="center",
        bbox_to_anchor=(0.76, 0.44),
        ncol=3,
        title=unit.capitalize() + " with detected RNA",
        title_fontsize=9,
        columnspacing=1,
        handletextpad=0.25,
        handlelength=1.3,
        frameon=False,
    )
    save(fig, str(stem))
    return genes


def plot_programs(evidence, order, labels, stem):
    """Show unscaled percentages of cells co-detecting at least two panel genes."""
    grid = evidence.pivot(index="cluster", columns="program", values="fraction_two_genes").reindex(order)
    if grid.isna().any().any() or not np.isfinite(grid.to_numpy()).all():
        raise ValueError("Incomplete lineage-program co-detection matrix")
    if ((grid < 0) | (grid > 1)).any().any():
        raise ValueError("Invalid co-detection fraction")
    visible = grid.columns[grid.max() >= 0.10].tolist()
    if not visible:
        return []

    def strongest(program):
        column = grid[program].to_numpy()
        return (int(np.argmax(column)), -float(column.max()), program)

    visible.sort(key=strongest)
    grid = 100 * grid[visible]
    slices = [list(block) for block in np.array_split(visible, math.ceil(len(visible) / 20))]
    h = max(1.35, 0.31 * len(order))
    fig = plt.figure(figsize=(10.1, (h + 1.15) * len(slices) + 0.65), constrained_layout=True)
    gs = fig.add_gridspec(len(slices) + 1, 1, height_ratios=[h] * len(slices) + [0.45])
    for k, programs in enumerate(slices):
        ax = fig.add_subplot(gs[k])
        values = grid[programs].to_numpy()
        im = ax.imshow(values, aspect="auto", interpolation="none", cmap=CMAP, vmin=0, vmax=100)
        for i in range(len(order)):
            for j in range(len(programs)):
                v = values[i, j]
                if v >= 10:
                    ax.text(
                        j,
                        i,
                        f"{v:.0f}",
                        ha="center",
                        va="center",
                        fontsize=8,
                        color="white" if v > 55 else INK,
                    )
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(
            [textwrap.fill(f"{g}   {labels[g]}", width=33, subsequent_indent="    ") for g in order],
            fontsize=8.6,
        )
        ax.set_xticks(range(len(programs)))
        ax.set_xticklabels(
            [p.replace("_", " ") for p in programs], rotation=45, ha="right", rotation_mode="anchor"
        )
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    cax = fig.add_subplot(gs[-1])
    cax.axis("off")
    bar = fig.colorbar(
        im, cax=cax.inset_axes([0.15, 0.2, 0.70, 0.32]), orientation="horizontal", ticks=[0, 25, 50, 75, 100]
    )
    bar.ax.set_title(
        "Cells expressing at least two genes in the panel (%)", fontsize=9, loc="left", weight="normal", pad=4
    )
    bar.outline.set_visible(False)
    save(fig, str(stem))
    return visible
