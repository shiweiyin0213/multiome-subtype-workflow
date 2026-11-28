#!/usr/bin/env python3
"""Compare observed RNA depth distributions across retained cells in two or more captures."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd


def compare(libraries, stem):
    if len(libraries) < 2:
        raise ValueError("Supply at least two different capture names.")
    stem.parent.mkdir(parents=True, exist_ok=True)
    metrics = {
        "nCount_RNA": "RNA UMIs per cell",
        "nFeature_RNA": "Detected genes per cell",
    }
    palette = ["#ad5639", "#28709c", "#357b64", "#82477d"]
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.35), constrained_layout=True)
    rows = []
    for i, (label, qc_file) in enumerate(libraries.items()):
        qc = pd.read_csv(qc_file, sep="\t", usecols=["retained", *metrics])
        keep = (
            qc.retained.astype(str)
            .str.casefold()
            .map({"true": True, "false": False, "1": True, "0": False})
        )
        if keep.isna().any() or not keep.any():
            raise ValueError(f"Missing or invalid retention flags for {label}")
        values = qc.loc[keep, list(metrics)]
        if (
            values.isna().any().any()
            or not np.isfinite(values).all().all()
            or (values <= 0).any().any()
        ):
            raise ValueError(
                f"Positive measured depths required for every retained cell in {label}"
            )
        rows.append(
            {
                "capture": label,
                "input_cells": len(qc),
                "retained_cells": len(values),
                "median_UMI": values.nCount_RNA.median(),
                "median_genes": values.nFeature_RNA.median(),
                "cells_below_1000_UMI": (values.nCount_RNA < 1000).sum(),
                "percent_below_1000_UMI": 100 * (values.nCount_RNA < 1000).mean(),
            }
        )
        for ax, key in zip(axes, metrics):
            x = np.sort(values[key])
            y = np.arange(1, len(x) + 1) / len(x)
            color = palette[i % len(palette)]
            ax.step(
                x,
                y,
                where="post",
                color=color,
                lw=1.8,
                label=f"{label}  (n = {len(x):,})",
            )
            ax.scatter(
                np.median(x),
                0.5,
                color=color,
                s=31,
                edgecolors="white",
                lw=0.7,
                zorder=4,
            )
    for letter, axis, (key, title) in zip("AB", axes, metrics.items()):
        axis.set_xscale("log")
        axis.set_ylim(0, 1.02)
        axis.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        axis.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        axis.set_xlabel(title, fontsize=10)
        axis.set_title(f"{letter}    {title}", loc="left", weight="bold", fontsize=11)
        axis.axhline(0.5, color="#9aa5a7", ls=":", lw=0.7, zorder=0)
        axis.spines[["right", "top"]].set_visible(False)
        axis.tick_params(labelsize=8.5)
    axes[0].set_ylabel("Fraction of retained cells")
    axes[0].legend(loc="lower right", fontsize=8, frameon=False)
    for ext in ["png", "pdf"]:
        fig.savefig(
            stem.with_suffix("." + ext), dpi=300, facecolor="white", bbox_inches="tight"
        )
    plt.close(fig)
    pd.DataFrame(rows).to_csv(stem.with_suffix(".tsv"), sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--capture", action="append", nargs=2, metavar=("NAME", "QC_TSV"), required=True
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    libraries = dict(args.capture)
    if len(libraries) != len(args.capture):
        parser.error("Capture names must be unique")
    compare(libraries, args.out)
