#!/usr/bin/env python3
"""Render a self-contained, one-library RNA discovery report from the QC and clustering outputs."""
import argparse
import base64
import gzip
import hashlib
import html
from pathlib import Path
import re

import numpy as np
import pandas as pd

from discovery_figures import (
    plot_dot,
    plot_local,
    plot_programs,
    plot_qc,
    plot_qc_joint,
    plot_screen,
    short_label,
    sort_key,
    style,
)

from paper_heatmap import render_marker_heatmap
from reference_report import add_reference_section
from paper_overview import render_overview, render_plate

CSS = """
:root{--ink:#182d32;--sub:#4d636a;--accent:#006c64;--line:#cedcda;--light:#edf4f1}
*{box-sizing:border-box}html{scroll-behavior:smooth}body{margin:0;background:#fbfcfa;color:var(--ink);font-family:Arial,Helvetica,sans-serif;line-height:1.55}
main{max-width:1050px;margin:auto;padding:44px 54px 75px;background:white}
header{border-top:5px solid var(--accent);padding:20px 0 14px}h1,h2,h3,h4,p,ul,figure{margin:0}
header small{font-weight:bold;color:var(--accent);font-size:12px;letter-spacing:.12em;text-transform:uppercase}
h1,h2{font-family:Georgia,'Times New Roman',serif;font-weight:normal;letter-spacing:-.023em}h1{font-size:clamp(32px,5vw,55px);line-height:1.07;max-width:850px;margin:12px 0 13px}
header p{color:var(--sub);font-size:17px}.abstract{background:var(--light);border-left:3px solid var(--accent);padding:16px 21px;margin:16px 0 18px}
.abstract strong{color:var(--accent)}p{margin:8px 0 12px;max-width:88ch}h2{font-size:32px;line-height:1.22;margin:40px 0 14px;border-top:1px solid var(--line);padding-top:20px}
h3{font-size:21px;line-height:1.3;margin:25px 0 10px}h4{font-size:16px;margin:19px 0 5px}.nav{display:flex;flex-wrap:wrap;gap:7px 17px;font-size:13px}
a{color:var(--accent);text-underline-offset:.18em}figure{margin:24px 0 22px;break-inside:avoid}figure img{width:100%;height:auto;display:block;border:1px solid #dde6e4}
figcaption{font-size:14px;line-height:1.5;margin:8px 0;color:#384f55}figcaption strong{color:var(--ink)}figcaption a{white-space:nowrap}
table{border-collapse:collapse;width:100%;margin:10px 0 17px;font-size:13px;line-height:1.38}thead{background:#edf3f0}
th,td{text-align:left;vertical-align:top;padding:8px 9px;border-bottom:1px solid #dce4e1}th{color:#294a4b}tr:nth-child(even){background:#fafcfa}
.tablewrap{overflow-x:auto}details{margin:13px 0 19px;border-left:2px solid var(--line);padding:4px 0 4px 13px}summary{cursor:pointer;font-size:14px;color:var(--accent);font-weight:bold}
.downloads{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));column-gap:22px;margin-top:14px}.downloads a{padding:9px 0;border-top:1px solid var(--line);font-size:14px}
.small,footer{font-size:13px;color:var(--sub)}footer{margin-top:25px;border-top:1px solid var(--line);padding-top:13px}.refs li{font-size:13px;margin-bottom:5px}
@media(max-width:660px){main{padding:18px 15px 38px}h2{font-size:27px}.downloads{grid-template-columns:1fr}}
.print-note{display:none}
@page{size:letter;margin:14mm}
@media print{main{padding:0;max-width:none}.nav,figcaption a,.downloads,.web-download-info{display:none}.print-note{display:block}
html{print-color-adjust:exact;-webkit-print-color-adjust:exact}body{background:white;font-size:10.5pt}figure{break-inside:avoid}
figure img{width:auto;max-width:100%;max-height:185mm;margin:0 auto}figcaption{font-size:9pt}h2,h3{break-after:avoid}h2{font-size:21pt;margin-top:8mm}
h3{font-size:15pt}table{font-size:9pt}p{orphans:3;widows:3}}
"""


def esc(value):
    return html.escape(str(value), quote=True)


def read_table(path):
    # Preserve cluster IDs including zero-padding and barcodes verbatim.
    return pd.read_csv(
        path,
        sep="\t",
        dtype={
            k: str
            for k in ["barcode", "cell", "cluster", "subcluster", "parent", "broad_label", "subgroup_label"]
        },
    )


def subgroup_plot_values(analysis, markers, fallback):
    """Keep all local clusters for each eligible gene without loading the whole expression archive."""
    source = analysis / "subgroup_rna_means.tsv.gz"
    if markers.empty or not source.exists():
        return fallback
    genes = markers[["parent", "gene"]].drop_duplicates()
    chunks = pd.read_csv(
        source, sep="\t", usecols=["parent", "cluster", "gene", "pct", "avg_expr"],
        dtype={"parent": str, "cluster": str, "gene": str}, chunksize=100_000,
    )
    matched = []
    for chunk in chunks:
        selected = chunk.merge(genes, on=["parent", "gene"], how="inner", validate="many_to_one")
        if not selected.empty:
            matched.append(selected)
    if not matched:
        return fallback
    contrasts = pd.concat(matched, ignore_index=True)
    return pd.concat([contrasts, fallback.loc[~fallback.parent.isin(contrasts.parent)]], ignore_index=True)


def data_uri(path, mime):
    return "data:" + mime + ";base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def table(frame, headers):
    show = frame[list(headers)].rename(columns=headers).fillna("—")
    return '<div class="tablewrap">' + show.to_html(index=False, border=0, escape=True) + "</div>"


def details(title, body):
    return "<details><summary>" + esc(title) + "</summary>" + body + "</details>"


def text_lines(path):
    return [line.strip() for line in path.read_text(encoding="utf-8").strip().splitlines() if line.strip()]


def paragraphs(path):
    return "".join("<p>" + esc(line) + "</p>" for line in text_lines(path))


def slug(name):
    return re.sub(r"[^a-z0-9]+", "-", str(name).lower()).strip("-") or "group"


def truth(series):
    values = series.astype(str).str.upper()
    if not values.isin(["TRUE", "FALSE", "1", "0"]).all():
        raise ValueError("Unexpected Boolean value")
    return values.isin(["TRUE", "1"])


def fmt_fraction(count, total):
    return f"{count:,} of {total:,} ({100*count/total:.1f}%)" if total else "0 of 0"


def english_list(items):
    return ", ".join(items[:-1]) + ", and " + items[-1] if len(items) > 2 else " and ".join(items)


def annotation_evidence(ann, markers, parent=None, proposals=None):
    frame = ann.copy()
    ranked = markers.sort_values("rank", kind="stable")
    top = ranked.groupby("cluster", sort=False).gene.agg(lambda v: ", ".join(v.head(4)))
    frame["observed_markers"] = frame.cluster.map(top).fillna("No eligible local comparison")
    frame["label"] = frame["broad_label" if parent is None else "subgroup_label"]
    if parent is not None:
        frame["label"] = [short_label(x, parent) for x in frame.label]
    frame["review"] = frame.source.str.replace("_", " ", regex=False)
    frame["cluster"] = frame.cluster.astype(str)
    heading = {"cluster": "Cluster"}
    if proposals is not None:
        key = "broad_label" if parent is None else "subgroup_label"
        suggested = proposals.set_index("cluster")[key]
        frame["proposal"] = frame.cluster.map(suggested)
        if parent is not None:
            frame["proposal"] = [short_label(x, parent) for x in frame.proposal]
        heading["proposal"] = "Initial proposal"
    heading.update(
        {
            "label": "Reported label",
            "n_cells": "Cells",
            "observed_markers": "Highest-ranked positive genes",
            "review": "Annotation source",
            "reason": "Evidence and qualifications",
        }
    )
    return table(frame, heading)


def annotated_markers(markers, ann, keys, label):
    fields = keys + [label, "source", "reason", "n_cells"]
    result = markers.merge(ann[fields], on=keys, how="left", validate="many_to_one")
    if result[label].isna().any() or (result["rank"] > 50).any():
        raise ValueError("Marker rows do not match cluster annotations or exceed rank 50")
    return result[
        keys
        + [label, "n_cells", "rank", "gene", "avg_log2FC", "pct_in", "pct_out", "p_adj", "source", "reason"]
    ]


def qc_depth(cell, qc):
    metrics = ["nCount_RNA", "nFeature_RNA"]
    if "percent.mt" in qc and qc["percent.mt"].notna().any():
        metrics.append("percent.mt")
    joined = cell.merge(qc[["barcode"] + metrics], on="barcode", how="left", validate="one_to_one")
    if joined[["nCount_RNA", "nFeature_RNA"]].isna().any().any():
        raise ValueError("Some retained barcodes lack QC measures")
    grouped = joined.groupby("broad_label", sort=False)
    out = grouped[metrics].median().round(2)
    out.insert(0, "n_cells", grouped.size())
    if "dropletqc_damage" in qc:
        damage = cell[["barcode", "broad_label"]].merge(
            qc[["barcode", "dropletqc_damage"]], on="barcode", validate="one_to_one"
        )
        assessed = damage.dropletqc_damage.isin(["cell", "damaged_cell"])
        g = damage.loc[assessed].groupby("broad_label").dropletqc_damage
        out["damage_assessed"] = g.size().reindex(out.index, fill_value=0)
        out["damage_flagged"] = g.apply(lambda s: int((s == "damaged_cell").sum())).reindex(
            out.index, fill_value=0
        )
    return out.sort_values("n_cells", ascending=False).reset_index()


def broad_examples(cell, markers, counts):
    statements = []
    for label in counts.index[:3]:
        ids = cell[cell.broad_label == label].cluster.value_counts().index
        m = markers[markers.cluster == ids[0]].sort_values("rank")
        if m.empty:
            continue
        row = m.iloc[0]
        statements.append(
            f"In cluster {esc(ids[0])} ({esc(label)}), <i>{esc(row.gene)}</i> was detected in "
            f"{100*row.pct_in:.1f}% of cells, compared with {100*row.pct_out:.1f}% across the remaining library "
            f"(log<sub>2</sub> fold change {row.avg_log2FC:.2f})."
        )
    return " ".join(statements)


class Report:
    def __init__(self, out):
        self.out = out
        self.figdir = out / "figures"
        self.tabdir = out / "tables"
        self.figdir.mkdir(parents=True, exist_ok=True)
        self.tabdir.mkdir(parents=True, exist_ok=True)
        self.manifest = []
        self.downloads = []
        self.body = []

    def figure(self, stem, title, caption, alt):
        n = len(self.manifest) + 1
        path = self.figdir / (stem + ".png")
        pdf = path.with_suffix(".pdf")
        self.manifest.append(
            dict(
                figure=n,
                stem=stem,
                title=title,
                caption=caption,
                png_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
        self.body.append(
            f'<figure id="fig-{n}"><img alt="{esc(alt)}" src="{data_uri(path,"image/png")}">'
            f"<figcaption><strong>Figure {n}. {esc(title)}.</strong> {esc(caption)} "
            f'<a download="{esc(pdf.name)}" href="{data_uri(pdf,"application/pdf")}">Download PDF</a></figcaption></figure>'
        )

    def export(self, name, frame, title):
        path = self.tabdir / (name + ".tsv.gz")
        payload = frame.to_csv(sep="\t", index=False, na_rep="NA").encode("utf-8")
        path.write_bytes(gzip.compress(payload, mtime=0))
        self.downloads.append(
            f'<a download="{esc(path.name)}" href="{data_uri(path,"application/gzip")}">{esc(title)} · {len(frame):,} rows</a>'
        )


def add_heatmap(report, cells, markers, expression, stem, scope, unit, local=False):
    axes = {"cluster_col": "subcluster", "label_col": "subgroup_label"} if local else {}
    output = render_marker_heatmap(cells, markers, expression, report.figdir / stem,
                                   scope=scope, unit=unit, **axes)
    if not output["pages"]:
        report.body.append(f"<p>Marker heatmap unavailable. {esc(output['reason'])}</p>")
        return
    for page in output["pages"]:
        report.figure(Path(page).name, f"Ranked marker expression in {scope}",
                      "Columns are genes and rows are graph clusters. Up to five markers per cluster are drawn from the positive ranks, with adjusted P < 0.05 and higher within-cluster detection. Each gene appears once. Colors show gene-wise z-scores across group means, clipped at ±2. Tables retain unclipped values, normalized expression and detection.",
                      f"Gene-by-group RNA expression heatmap for {scope}.")
    for key, title in [("matrix_path", "expression matrix"), ("markers_path", "displayed marker ranks")]:
        if output[key]:
            report.export(stem + "_" + key, read_table(output[key]), f"{scope} heatmap {title}")


def specimen_language(text, unit):
    if unit != "nuclei":
        return text

    # Only alter complete visible text nodes. Embedded file content and tag attributes
    # remain byte-identical. Broad cell-type names and method names retain their meaning.
    def edit(match):
        s = match.group(0)
        for old, new in [
            ("one cell", "one nucleus"),
            ("Cell counts", "Nucleus counts"),
            ("cell count", "nucleus count"),
            ("cells", "nuclei"),
            ("Cells", "Nuclei"),
        ]:
            s = re.sub(r"\b" + old + r"\b", new, s)
        return s

    return re.sub(r"(?<=>)[^<>]+(?=<)", edit, text)


def render(args):
    style()
    results = args.results
    analysis = results / "analysis"
    qcdir = results / "qc"
    qc = read_table(qcdir / "qc_cells.tsv.gz")
    flow = read_table(qcdir / "qc_flow.tsv")
    qc["retained_flag"] = truth(qc.retained)
    broad = read_table(analysis / "broad_cells.tsv")
    sub = read_table(analysis / "subgroup_cells.tsv")
    bm = read_table(analysis / "broad_markers.tsv")
    sm = read_table(analysis / "subgroup_markers.tsv")
    bd = read_table(analysis / "broad_dot.tsv")
    sd = read_table(analysis / "subgroup_dot.tsv")
    local_expression = subgroup_plot_values(analysis, sm, sd)
    ba = read_table(analysis / "broad_annotations.tsv")
    sa = read_table(analysis / "subgroup_annotations.tsv")
    status = read_table(analysis / "subgroup_status.tsv")
    sf = (
        read_table(qcdir / "qc_settings.tsv")
        if (qcdir / "qc_settings.tsv").exists()
        else pd.DataFrame(columns=["key", "value"])
    )
    settings = dict(zip(sf.key, sf.value)) if {"key", "value"}.issubset(sf) else {}
    input_kind = str(
        settings.get("input_kind", str(flow.step.iloc[0]).replace("input_", "").replace("_filtered", ""))
    )
    calling = {"cellranger": "Cell Ranger barcodes", "cellbender": "CellBender barcodes"}.get(
        input_kind, "input expression profiles"
    )
    unit_setting = str(settings.get("count_unit", "")).lower()
    count_unit = {"umi": "UMIs", "umis": "UMIs", "reads": "reads", "unknown": "counts"}.get(
        unit_setting, "UMIs" if input_kind in ["cellranger", "cellbender"] else "counts"
    )
    has_mt = "percent.mt" in qc and qc["percent.mt"].notna().any()
    doublet_calls = qc.get("scDblFinder.class", pd.Series(index=qc.index, dtype=str)).astype(str).str.lower()
    tested_doublet = (
        0
        if settings.get("doublet_status") == "not_assessed"
        else int(doublet_calls.isin(["singlet", "doublet"]).sum())
    )
    unit = "nuclei" if settings.get("assay") == "nuclei" else "cells"
    n = len(broad)
    total = len(qc)
    kept = qc[qc.retained_flag]
    counts = broad.broad_label.value_counts()
    if (
        qc.barcode.duplicated().any()
        or broad.barcode.duplicated().any()
        or set(broad.barcode) != set(kept.barcode)
    ):
        raise ValueError("Retained QC barcodes and clustering barcodes differ")
    if int(flow.n.iloc[0]) != total or int(flow.n.iloc[-1]) != n or not flow.n.is_monotonic_decreasing:
        raise ValueError("QC flow and barcode records disagree")
    if broad.broad_label.isna().any() or broad[["umap_1", "umap_2"]].isna().any().any():
        raise ValueError("Incomplete broad labels or embedding")
    if set(sub.barcode) != set(broad.barcode) or sub.barcode.duplicated().any():
        raise ValueError("Subgroup barcode IDs are duplicated or out of scope")
    if set(broad.cluster) != set(ba.cluster) or (broad.groupby("cluster").broad_label.nunique() != 1).any():
        raise ValueError("Broad label or cluster mismatch")
    local = sub.dropna(subset=["umap_1", "umap_2", "subcluster", "subgroup_label"])
    statuses = status.set_index("parent").status
    fits = [x for x in status.sort_values("n_cells", ascending=False).parent if x in set(local.parent)]
    split = [x for x in fits if statuses[x] == "supported_partition"]
    if (
        len(status) != len(statuses.index.unique())
        or sum(status.n_cells) != n
        or set(status.parent) != set(sub.parent)
    ):
        raise ValueError("Parent status table disagrees with subgroup membership")
    stability_file = analysis / "subgroup_resample_summary.tsv"
    stability = read_table(stability_file) if stability_file.exists() else None
    fit_summary = (
        f"Within-lineage clustering met the recorded criteria for a split in {len(split)} of {len(fits)} fitted compartments."
        if fits
        else "No compartment met the minimum size for a within-lineage fit."
    )
    num_clusters = broad.cluster.nunique()
    major = english_list(
        [f"{esc(label)} ({counts[label]:,}, {100*counts[label]/n:.1f}%)" for label in counts.index[:3]]
    )
    report = Report(args.out)
    b = report.body
    figdir = report.figdir
    b.append(
        f"<header><small>Single-library RNA sequencing · {esc(unit)}</small><h1>Cell populations and transcriptional states in {esc(args.sample)}</h1>"
        f"<p>{esc(args.context)}</p></header>"
    )
    b.append(
        f'<div class="abstract"><strong>Abstract</strong><p>We used the expression profiles in {esc(args.sample)} to identify broad populations and to assess heterogeneity within each population. '
        f"Quality control retained {fmt_fraction(n,total)} {esc(calling)}. The global graph yielded {num_clusters} clusters, "
        f"which received {len(counts)} broad labels. The largest groups were {major}. "
        f"{fit_summary} Marker contrasts, when available, describe variation observed in this library.</p></div>"
    )
    b.append(
        '<nav class="nav" aria-label="Contents">'
        + " ".join(
            f'<a href="#{i}">{t}</a>'
            for i, t in [
                ("qc", "Quality control"),
                ("broad", "Broad populations"),
                ("references", "Automatic annotation"),
                ("lineages", "Within-lineage results"),
                ("scope", "Interpretation"),
                ("methods", "Methods"),
                ("data", "Source tables"),
            ]
        )
        + "</nav>"
    )
    b.append('<h2 id="qc">Quality of the recovered cells</h2>')
    if tested_doublet:
        doublet_text = f'Among profiles tested by scDblFinder, {fmt_fraction(int((doublet_calls=="doublet").sum()),tested_doublet)} were called doublets. '
    else:
        doublet_text = "Doublet status was not assessed for this capture. "
    quality_text = (
        f"The {n:,} retained profiles had a median of {kept.nCount_RNA.median():,.0f} RNA {count_unit} "
        f"and {kept.nFeature_RNA.median():,.0f} detected genes. "
    )
    if has_mt and kept["percent.mt"].notna().any():
        mt = kept["percent.mt"].dropna()
        quality_text += (
            f"The median mitochondrial fraction was {mt.median():.1f}% "
            f"(interquartile range {mt.quantile(.25):.1f}–{mt.quantile(.75):.1f}%, {len(mt):,} measured profiles)."
        )
    else:
        quality_text += "A mitochondrial fraction was unavailable in the retained profiles."
    b.append("<p>" + doublet_text + quality_text + "</p>")
    if "dropletqc_empty_candidate" in qc and qc.dropletqc_empty_candidate.notna().any():
        candidate = qc.dropletqc_empty_candidate.astype(str).str.lower().isin(["true", "1"])
        flagged = qc.dropletqc_damage.eq("damaged_cell") & qc.retained_flag
        b.append(
            f"<p>The droplet model identified {fmt_fraction(int(candidate.sum()),int(qc.dropletqc_empty_candidate.notna().sum()))} assessed singlets as empty candidates. "
            f"Of these, {int((candidate & ~qc.retained_flag).sum()):,} met the full exclusion rule and {int((candidate & qc.retained_flag).sum()):,} remained in the analysis with a candidate flag. "
            f"The damage model separately flagged {int(flagged.sum()):,} retained cells.</p>"
        )
    qc_note = qcdir / "methods.txt"
    if qc_note.exists():
        b.append(paragraphs(qc_note))
    cut_features = float(settings.get("min_features", args.min_features))
    cut_mt = float(settings.get("max_mt", args.max_mt)) if has_mt else None
    plot_qc(qc, flow, cut_features, cut_mt, figdir / "fig01_quality", unit, count_unit)
    report.figure(
        "fig01_quality",
        "Cell retention and RNA quality",
        f"The bars follow the applied filters. Curves show the percentage of input or retained profiles at or below each value. The gene threshold was {cut_features:g}."
        + (f" The mitochondrial threshold was {cut_mt:g}%." if has_mt else "")
        + " Dotted lines identify the thresholds. RNA and gene counts use logarithmic spacing when all values are positive.",
        f"{n:,} of {total:,} profiles retained. Distributions show the measured quality metrics.",
    )
    plot_qc_joint(qc, cut_features, cut_mt, figdir / "qc_depth_quality", unit, count_unit)
    report.figure("qc_depth_quality", "RNA depth and quality before and after filtering",
                  "Each point represents one input profile. The first panel plots detected genes against RNA depth. When measured, the second plots mitochondrial fraction against depth. Colors show retention and dashed lines mark the QC thresholds.",
                  "Depth, RNA complexity and measured mitochondrial fraction by QC outcome.")
    has_scores = tested_doublet and "scDblFinder.score" in qc and qc["scDblFinder.score"].notna().any()
    droplet_cols = ["nuclear_fraction", "dropletqc_empty_candidate", "dropletqc_damage"]
    screened = all(c in qc for c in droplet_cols) and qc[droplet_cols].dropna().shape[0] > 0
    if has_scores or screened:
        has_droplets = plot_screen(qc, figdir / "doublet_droplet_screen", unit, count_unit)
        title = "Doublet and droplet assessment" if has_droplets else "Doublet assessment"
        caption = (
            "Score distributions use 30 equal-width bins and express each bin as a percentage of the singlet or doublet calls. "
            "The legend gives the number of barcodes in each call."
        )
        if not has_scores:
            title, caption = "Droplet assessment", ""
        if has_droplets:
            caption += (
                " The scatterplot shows singlets assessed for residual empty droplets. Nuclear fraction and RNA depth entered the droplet models. "
                "Potential damage was recorded as a flag. High-confidence empty calls were excluded. Open diamonds mark retained empty candidates when present."
            )
        report.figure(
            "doublet_droplet_screen",
            title,
            caption,
            title + " showing the recorded calls and their measured QC evidence.",
        )
    if not screened:
        reason = ("This is a nuclei preparation, for which the whole-cell damage model is inapplicable."
                  if unit == "nuclei" else "This run has no evaluable whole-cell nuclear-fraction droplet assessment.")
        b.append("<p><strong>DropletQC</strong>  " + reason + "</p>")
    threshold_file = qcdir / "qc_threshold_sensitivity.tsv"
    if threshold_file.exists():
        threshold = read_table(threshold_file)
        for col in ["cutoff"]:
            threshold[col] = threshold[col].map(lambda x: f"{x:,.3g}" if pd.notna(x) else "Unassessed")
        b.append(
            details(
                "Inspect applied gates and diagnostic thresholds",
                "<p>Diagnostic flags at three scaled median absolute deviations describe unusually low or high measurements. Only rows marked applied contributed exclusions.</p>"
                + table(
                    threshold,
                    {
                        "metric": "Metric",
                        "mode": "Use",
                        "rule": "Rule",
                        "cutoff": "Cutoff",
                        "reference_n": "Reference profiles",
                        "flagged_n": "Flagged",
                        "removed_by_gate_n": "Removed",
                        "status": "Status",
                    },
                ),
            )
        )
    b.append('<h2 id="broad">Broad cell populations</h2>')
    b.append(
        f"<p>Broad clusters contained {int(broad.cluster.value_counts().min()):,} to {int(broad.cluster.value_counts().max()):,} cells. "
        "Related clusters share a working identity. The overview pairs each identity with its abundance and its RNA evidence.</p>"
    )
    broad_text_file = results / "review" / "broad_interpretation.txt"
    broad_text = text_lines(broad_text_file) if broad_text_file.exists() else []
    if broad_text:
        b.append("<p>" + esc(broad_text[0]) + "</p>")
    broadstem = f"fig{len(report.manifest) + 1:02d}_broad_overview"
    plate = render_overview(analysis, figdir / broadstem, sample=args.sample, unit=unit)
    overview_markers = read_table(plate["markers"])
    report.figure(
        broadstem,
        "Broad cell populations and their marker evidence",
        f"A shows all {n:,} retained {unit} on their original RNA UMAP. B gives the composition of this capture. "
        "C shows up to three representative genes per identity. The display prioritizes measured lineage-panel genes, "
        "then positive cluster markers, and assigns each displayed gene to one group. Dot area gives the fraction with detected RNA. "
        + (
            "Color shows each gene’s standardized mean expression across identities. Read down each gene column. "
            if len(counts) > 1
            else "For the single identity, color gives the absolute log1p mean normalized expression. "
        )
        + "The accompanying tables give the expression, detection and selection evidence.",
        f"RNA UMAP, composition, and marker expression for {len(counts)} identities in {args.sample}.",
    )
    for key, title in [
        ("composition", "Broad composition (counts and fractions)"),
        ("dots", "Broad overview marker expression and detection"),
        ("markers", "Broad overview marker selection"),
    ]:
        report.export("overview_" + key, read_table(plate[key]), title)
    b.extend("<p>" + esc(line) + "</p>" for line in broad_text[1:])
    b.append(
        "<h3>Library-derived marker evidence</h3><p>"
        + (
            broad_examples(broad, bm, counts)
            or (
                "The global graph contained a single cluster. A within-library differential marker contrast was unavailable."
                if num_clusters == 1
                else "No positive marker passed the analysis thresholds for the listed examples."
            )
        )
        + "</p>"
    )
    order = sorted(broad.cluster.unique(), key=sort_key)
    labels = dict(zip(ba.cluster, ba.broad_label))
    gene_lists = [
        dict(scope="broad overview", parent="all", display_order=i, gene=gene)
        for i, gene in enumerate(overview_markers.gene.drop_duplicates(), 1)
    ]

    # Graph-cluster contrasts remain available when several clusters share one broad identity.
    marker_stem = f"fig{len(report.manifest)+1:02d}_global_markers"
    genes = plot_dot(bd, bm, order, labels, figdir / marker_stem, unit)
    if genes:
        marker_caption = (
            "Each row compares one original graph cluster with all other retained cells. Genes follow their positive "
            "marker rank within each cluster, skipping genes already displayed."
            if not bm.empty else
            "The plot shows up to eight detected genes with the highest mean expression in the available panel. "
            "A differential marker contrast was unavailable."
        )
        report.figure(
            marker_stem, "RNA expression in the original graph clusters", marker_caption
            + " Dot area gives the percentage with detected RNA. Color gives ln(1 + mean normalized RNA per 10,000 counts), "
              "including cells with zero expression.",
            f"Detection and normalized expression for {len(genes)} genes and {len(order)} graph clusters.",
        )
        gene_lists.extend(dict(scope="broad graph clusters", parent="all", display_order=i, gene=g)
                          for i, g in enumerate(genes, 1))
    broad_means = analysis / "broad_rna_means.tsv.gz"
    add_heatmap(report, broad, bm, broad_means if broad_means.exists() else bd,
                "broad_heatmap", "broad graph clusters", unit)
    program_file = results / "review" / "program_evidence.tsv"
    if program_file.exists():
        evidence = read_table(program_file)
        program_stem = f"fig{len(report.manifest)+1:02d}_broad_programs"
        programs = plot_programs(evidence, order, labels, figdir / program_stem)
        if programs:
            b.append(
                "<h3>Coexpression of lineage and state markers</h3><p>A multi-gene check asks how often two or more markers of a program occur in the same cell. The detection percentage is sensitive to RNA depth and to the number of genes in each panel.</p>"
            )
            report.figure(
                program_stem,
                "Co-detection of marker programs in global clusters",
                "Each tile gives the percentage of cells with at least two detected panel genes. Programs reaching 10% in any cluster are displayed, and numbers are printed at 10% or more. The program evidence table lists every panel, its individual genes and detection rates.",
                f"Co-detection heatmap across {len(order)} clusters and {len(programs)} programs.",
            )
    broad_proposals = (
        read_table(analysis / "broad_proposals.tsv") if (analysis / "broad_proposals.tsv").exists() else None
    )
    fine_proposals = (
        read_table(analysis / "subgroup_proposals.tsv")
        if (analysis / "subgroup_proposals.tsv").exists()
        else None
    )
    if broad_proposals is not None:
        decisions = ba.merge(
            broad_proposals[["cluster", "broad_label"]],
            on="cluster",
            suffixes=("", "_proposed"),
            validate="one_to_one",
        )
        changed = int((decisions.broad_label != decisions.broad_label_proposed).sum())
        reviewed = int(ba.source.eq("manual_review").sum())
        b.append(
            f"<p>The annotation record documents marker review for {reviewed} of {len(ba)} broad clusters. "
            f"The reported broad identity differs from the initial automatic proposal in {changed} clusters.</p>"
        )
    b.append(
        details(
            "Review each broad cluster and its marker evidence",
            annotation_evidence(ba, bm, proposals=broad_proposals),
        )
    )
    depth = qc_depth(broad, qc)
    lo = depth.nFeature_RNA.idxmin()
    hi = depth.nFeature_RNA.idxmax()
    b.append(
        f'<h3>RNA recovery by assigned identity</h3><p>Median complexity ranged from {depth.loc[lo,"nFeature_RNA"]:,.0f} genes in {esc(depth.loc[lo,"broad_label"])} '
        f'to {depth.loc[hi,"nFeature_RNA"]:,.0f} in {esc(depth.loc[hi,"broad_label"])}. Lower recovery limits the strength of conclusions from undetected markers.</p>'
    )
    depth_show = depth.copy()
    for col in ["nCount_RNA", "nFeature_RNA"]:
        depth_show[col] = depth_show[col].map(lambda x: f"{x:,.0f}")
    if "percent.mt" in depth_show:
        depth_show["percent.mt"] = depth_show["percent.mt"].map(
            lambda x: f"{x:.1f}" if pd.notna(x) else "Unassessed"
        )
    depth_headers = {
        "broad_label": "Broad label",
        "n_cells": "Cells",
        "nCount_RNA": "Median RNA " + count_unit,
        "nFeature_RNA": "Median genes",
    }
    if "percent.mt" in depth_show:
        depth_headers["percent.mt"] = "Median mitochondrial RNA (%)"
    if "damage_assessed" in depth and depth.damage_assessed.sum() > 0:
        depth_show["damage"] = [
            fmt_fraction(int(a), int(b)) if b else "Unassessed"
            for a, b in zip(depth.damage_flagged, depth.damage_assessed)
        ]
        depth_headers["damage"] = "Damage flags / assessed"
    b.append(table(depth_show, depth_headers))
    reference_start = len(b)
    add_reference_section(report, results, broad, sub)
    reference_end = len(b)
    b.append('<h2 id="lineages">Within-lineage expression states</h2>')
    b.append(
        f"<p>Cells grouped by broad identity were evaluated for a fresh graph fit. "
        f"{len(fits)} compartments had local coordinates, and {len(split)} met all criteria for a supported split. Graph partitions failing any criterion are shown for diagnostic review. "
        "The split criteria measure structure in this expression graph. Depth differences can also create a supported partition. Each local UMAP has its own coordinates and scale. The same numerical cluster ID can refer to different cells in different lineages.</p>"
    )
    if stability is None and fits:
        b.append(
            "<p>Repeated subsampling was not assessed in this run. Local split support reflects its size, marker and resolution checks.</p>"
        )
    elif stability is not None and fits:
        b.append(
            "<p>The resampling check refits the neighborhood graph and Louvain partition on repeated 80% samples of the cells in each parent's fitted principal-component space. "
            "The adjusted Rand index (ARI) compares the entire partition with the original assignments for the sampled cells. "
            "For each original cluster, the best-match Jaccard index is the largest intersection divided by union with a resampled cluster. "
            "Both summaries range up to 1. Per-cluster medians identify groups that recover less consistently than the overall partition.</p>"
        )
    status_show = status.copy()
    status_show["status"] = status_show.status.str.replace("_", " ", regex=False)
    status_show["reason"] = status_show.reason.str.replace("_", " ", regex=False)
    if not fits:
        b.append("<p>No lineage-specific UMAP or marker contrast was available.</p>")
    b.append(
        table(
            status_show,
            {
                "parent": "Parent label",
                "n_cells": "Cells",
                "n_clusters": "Groups",
                "status": "Decision",
                "reason": "Basis",
            },
        )
    )
    for i, parent in enumerate(fits, 1):
        cell = local[local.parent == parent]
        ann = sa[sa.parent == parent]
        mk = sm[sm.parent == parent]
        dot = local_expression[local_expression.parent == parent]
        order = sorted(cell.subcluster.unique(), key=sort_key)
        b.append(f"<h3>{esc(parent)}</h3>")
        selected = cell.subcluster.value_counts()
        accepted = statuses[parent] == "supported_partition"
        if len(order) > 1 and accepted:
            desc = english_list(
                [
                    f"{esc(short_label(cell[cell.subcluster==key].subgroup_label.iloc[0],parent))} "
                    f"(cluster {esc(key)}, {int(c):,} cells)"
                    for key, c in selected.iloc[:2].items()
                ]
            )
            b.append(
                f"<p>The local graph separated {len(cell):,} {esc(parent)} cells into {len(order)} groups. The two largest were {desc}.</p>"
            )
        elif len(order) > 1 and statuses[parent] == "stability_not_assessed":
            b.append(
                f"<p>The graph divided {len(cell):,} profiles into {len(order)} diagnostic clusters. Repeated subsampling was disabled, so the support for retaining this split is unassessed.</p>"
            )
        elif len(order) > 1:
            why = status.loc[status.parent == parent, "reason"].iloc[0].replace("_", " ")
            b.append(
                f"<p>The graph divided {len(cell):,} cells into {len(order)} diagnostic clusters. The split failed the prespecified criteria ({esc(why)}). We retain the parent label for biological interpretation.</p>"
            )
        else:
            b.append(
                f"<p>The local analysis retained one group of {len(cell):,} cells. A within-lineage marker contrast requires at least two groups.</p>"
            )
        if stability is not None:
            local_stability = stability[stability.parent == parent]
            tested = local_stability.dropna(subset=["median_ari", "median_jaccard"])
            if len(tested):
                b.append(
                    f"<p>Across {int(tested.n_repeats.iloc[0])} subsamples the median ARI was {tested.median_ari.iloc[0]:.2f}. "
                    f"The lowest cluster-specific median Jaccard index was {tested.median_jaccard.min():.2f}. "
                    f"The respective thresholds were {tested.ari_cutoff.iloc[0]:.2f} and {tested.jaccard_cutoff.iloc[0]:.2f}.</p>"
                )
                shown = tested.copy()
                shown["median_jaccard"] = shown.median_jaccard.map(lambda x: f"{x:.2f}")
                b.append(
                    details(
                        "Inspect per-cluster resampling support",
                        table(
                            shown,
                            {
                                "cluster": "Cluster",
                                "n_repeats": "Repeats",
                                "median_jaccard": "Median best-match Jaccard",
                                "assessment": "Assessment",
                            },
                        ),
                    )
                )
        if accepted and len(mk):
            examples = []
            for key in selected.index[:2]:
                top = mk[mk.cluster == key].sort_values("rank").head(1)
                if len(top):
                    g = top.iloc[0]
                    examples.append(
                        f"<i>{esc(g.gene)}</i> was detected in {100*g.pct_in:.0f}% of cluster {esc(key)} and {100*g.pct_out:.0f}% of other {esc(parent)} cells"
                    )
            if examples:
                b.append("<p>" + ". ".join(examples) + ".</p>")
        stem = f"lineage_{i:02d}_{slug(parent)}"
        labels = {
            key: short_label(label, parent)
            for key, label in zip(ann.cluster, ann.subgroup_label)
        }
        if len(order) > 1 and not dot.empty:
            plotted = cell[["barcode", "subcluster", "umap_1", "umap_2"]].rename(
                columns={"subcluster": "cluster"}
            )
            plotted["broad_label"] = plotted.cluster.map(
                lambda key: (
                    f"{key} · {labels[key]}" if accepted else f"Graph group {key}"
                )
            )
            local_plate = render_plate(
                plotted,
                dot,
                mk,
                figdir / stem,
                unit=unit,
                scope="local",
                sample=args.sample,
            )
            local_markers = read_table(local_plate["markers"]).gene.drop_duplicates()
            gene_lists.extend(
                dict(scope="subgroup", parent=parent, display_order=i, gene=g)
                for i, g in enumerate(local_markers, 1)
            )
            report.export(
                stem + "_expression",
                read_table(local_plate["dots"]),
                f"{parent}: within-lineage marker expression and detection",
            )
            report.figure(
                stem,
                f"Local RNA structure in {parent}",
                f"A gives the local UMAP of {len(cell):,} {unit}. B gives the number in each graph group. "
                "C pairs the groups with representative positive markers from the within-parent contrasts. "
                "Dot area measures detection and color measures relative expression within each gene. "
                + (
                    "This partition met the recorded support criteria."
                    if accepted
                    else "These graph group IDs describe an exploratory partition. The biological label remains the parent."
                ),
                f"Local UMAP, composition and RNA evidence for {len(order)} groups of {parent}.",
            )
        else:
            plot_local(cell, parent, figdir / (stem + "_embedding"), unit)
            report.figure(
                stem + "_embedding",
                f"Local embedding of {parent}",
                f"The {len(cell):,} {unit} are shown on their local RNA UMAP. Each point represents one retained profile.",
                f"Local UMAP of {len(cell):,} {unit} assigned to {parent}.",
            )
        if len(order) > 1:
            add_heatmap(report, cell, mk, dot, stem + "_heatmap", parent, unit, local=True)
        auto = fine_proposals[fine_proposals.parent == parent] if fine_proposals is not None else None
        if len(ann):
            b.append(
                details("Review local labels and leading genes", annotation_evidence(ann, mk, parent, auto))
            )
    b.append('<h2 id="scope">Interpretation and limits</h2>')
    b.append(
        f"<p>The most abundant captured broad population was {esc(counts.index[0])} "
        f"({fmt_fraction(int(counts.iloc[0]),n)} of retained cells). These proportions describe recovery after tissue processing and quality filtering. "
        "Cell counts from one library do not measure abundance across individuals. "
        "Groups defined by stress, cycling, or activation markers can occupy different positions along a continuous response.</p>"
    )
    uncertain = counts[
        counts.index.to_series()
        .str.contains("unresolved|uncertain|ambiguous|mixed", case=False, regex=True)
        .values
    ]
    if len(uncertain):
        b.append(
            f"<p>Cells carrying a mixed or unresolved label account for {fmt_fraction(int(uncertain.sum()),n)} retained cells. Their cluster-level marker tables preserve the evidence for reassessment.</p>"
        )
    b.append(
        "<p>Clustering and marker ranking used the same cells. Marker tests therefore describe within-library contrasts and provide no independent test of a new subtype. "
        "Broad identities and local programs require orthogonal evidence for lineage, spatial position, or functional activity.</p>"
    )
    if re.search("sarcoma|cancer|tumou?r", args.context, re.I):
        b.append(
            "<p>In tumor tissue, expression patterns shared by stromal and malignant cells complicate interpretation. Establishing malignant origin requires independent information such as matched DNA alterations or pathology.</p>"
        )
    if args.interpretation_file:
        b.extend(
            "<p>" + esc(line) + "</p>"
            for line in text_lines(args.interpretation_file)
            if line not in broad_text
        )
    b.append('<h2 id="methods">Methods and reproducibility</h2>')
    methodfile = args.methods_file or analysis / "methods.txt"
    if methodfile.exists():
        b.append(paragraphs(methodfile))
    else:
        raise FileNotFoundError("A clustering methods.txt or --methods-file is required")
    b.append(
        "<p>Expression panels and enrichment statistics were calculated from this library. The figure archive includes the coordinates, per-cluster expression summaries, reviewed labels and underlying positive marker ranks. Reference predictions are evaluated after the RNA graph and within-parent fits.</p>"
    )
    sweep = analysis / "resolution_sweep.tsv"
    if sweep.exists():
        sw = read_table(sweep)
        b.append(
            details(
                "Inspect graph settings and resolution sensitivity",
                table(sw, {x: x.replace("_", " ") for x in sw.columns}),
            )
        )
        report.export("resolution_sweep", sw, "Graph resolution sensitivity")
    b.append(
        '<h3>Method references</h3><ul class="refs">'
        + (
            '<li>Germain et al. Doublet identification in single-cell sequencing data using scDblFinder. <a href="https://doi.org/10.12688/f1000research.73600.2">F1000Research</a>.</li>'
            if tested_doublet
            else ""
        )
        + (
            '<li>Muskovic and Powell. DropletQC and the identification of empty droplets and damaged cells. <a href="https://doi.org/10.1186/s13059-021-02547-0">Genome Biology</a>.</li>'
            if "dropletqc_empty_candidate" in qc and qc.dropletqc_empty_candidate.notna().any()
            else ""
        )
        + (
            '<li>Choudhary and Satija. Modeling technical noise in single-cell RNA-seq data. <a href="https://doi.org/10.1186/s13059-021-02584-9">Genome Biology</a>.</li>'
            if "sctransform v2" in methodfile.read_text(encoding="utf-8").lower()
            else ""
        )
        + '<li>Becht et al. Dimensionality reduction for visualizing single-cell data using UMAP. <a href="https://doi.org/10.1038/nbt.4314">Nature Biotechnology</a>.</li>'
        + '<li>Domínguez Conde et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. <a href="https://doi.org/10.1126/science.abl5197">Science</a>.</li>'
        + '<li>Aran et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. <a href="https://doi.org/10.1038/s41590-018-0276-y">Nature Immunology</a>.</li></ul>'
    )
    report.export(
        "broad_top50_annotated",
        annotated_markers(bm, ba, ["cluster"], "broad_label"),
        "Broad markers with annotation, up to 50 per cluster",
    )
    report.export(
        "subgroup_top50_annotated",
        annotated_markers(sm, sa, ["parent", "cluster"], "subgroup_label"),
        "Subgroup markers with annotation, up to 50 per contrast",
    )
    for filename, frame, title in [
        ("qc_flow", flow, "Sequential QC counts"),
        ("qc_cells", qc.drop(columns="retained_flag"), "Barcode QC and dispositions"),
        ("depth_by_broad_label", depth, "Depth by broad label"),
        ("broad_cells", broad, "Broad cell labels and global coordinates"),
        ("broad_annotations", ba, "Broad annotation decisions"),
        ("broad_dot", bd, "Broad marker expression and detection"),
        ("subgroup_status", status, "Within-lineage analysis decisions"),
        ("subgroup_cells", sub, "Local labels and coordinates"),
        ("subgroup_annotations", sa, "Subgroup annotation decisions"),
        ("subgroup_dot", sd, "Local marker expression and detection"),
        (
            "displayed_genes",
            pd.DataFrame(gene_lists, columns=["scope", "parent", "display_order", "gene"]),
            "Displayed genes in figure order",
        ),
    ]:
        report.export(filename, frame, title)
    if len(sf):
        public_settings = sf.copy()
        for field in [
            "h5",
            "raw_h5",
            "mt_gene_file",
            "nuclear_fraction_tsv",
            "enrichment_only_nuclear_fractions",
            "bam",
            "damage_groups",
        ]:
            ids = public_settings.key == field
            public_settings.loc[ids, "value"] = public_settings.loc[ids, "value"].map(
                lambda x: Path(x).name if isinstance(x, str) and Path(x).is_absolute() else x
            )
        report.export("qc_settings", public_settings, "QC settings and input identifiers")
    threshold_file = qcdir / "qc_threshold_sensitivity.tsv"
    if threshold_file.exists():
        report.export(
            "qc_threshold_sensitivity",
            read_table(threshold_file),
            "QC thresholds, diagnostic flags and applied exclusions",
        )
    for fname, title in [
        ("subgroup_resample_runs", "Repeated subsampling, graph-level agreement"),
        ("subgroup_resample_jaccard", "Repeated subsampling, per-cluster matching"),
        ("subgroup_resample_summary", "Median resampling agreement and decision thresholds"),
        ("broad_panel_evidence", "Broad lineage panel scores"),
        ("broad_proposals", "Initial broad label proposals"),
        ("subgroup_proposals", "Initial subgroup proposals"),
    ]:
        path = analysis / (fname + ".tsv")
        if path.exists():
            report.export(fname, read_table(path), title)
    for fname, title in [
        ("cluster_droplet_flag_counts", "DropletQC flags by expression cluster"),
        ("top_marker_detection_flag_sensitivity", "Marker detection after excluding flagged cells"),
        ("program_evidence", "Evidence for reviewed expression programs"),
        ("subgroup_depth_sensitivity", "Within-parent depth sensitivity of selected subgroup markers"),
        ("subgroup_qc_audit", "RNA depth and droplet flags in local clusters"),
    ]:
        path = results / "review" / (fname + ".tsv")
        if path.exists():
            report.export(fname, read_table(path), title)
    b.append(
        '<h2 id="data">Source tables</h2><p class="print-note">The standalone HTML edition includes the complete annotated marker rankings, cell coordinates, quality-control records, review decisions and downloadable figure PDFs.</p><p class="web-download-info">Download gzip-compressed TSV files directly from this document. '
        "Marker detection columns pct_in and pct_out are fractions from 0 to 1. In the dot tables, pct is a percentage from 0 to 100. "
        "Broad marker contrasts use all other retained cells. Local marker contrasts use all other cells within the same parent. Ranks stop at the number of eligible genes when fewer than 50 qualify.</p>"
    )
    b.append('<div class="downloads">' + "".join(report.downloads) + "</div>")
    b.append(f"<footer>{esc(args.sample)} · Single-library RNA discovery report</footer>")
    manifest = pd.DataFrame(report.manifest)
    if manifest.png_sha256.duplicated().any():
        raise ValueError("Duplicate figure payloads")
    manifest.to_csv(args.out / "figure_manifest.tsv", sep="\t", index=False)
    report_path = args.out / "report.html"
    tmp = report_path.with_suffix(".tmp")
    tmp.write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'
        + esc(args.sample)
        + " | Cell populations and RNA states</title><style>"
        + CSS
        + "</style></head><body><main>"
        + "".join(
            specimen_language(piece, unit) if (i < reference_start or i >= reference_end) and not piece.startswith("<h3>Method references") else piece
            for i, piece in enumerate(b)
        )
        + "</main></body></html>",
        encoding="utf-8",
    )
    tmp.replace(report_path)
    print(f"{report_path}: {len(manifest)} figures, {len(report.downloads)} source tables")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, required=True, help="Directory containing qc/ and analysis/")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument(
        "--context", default="Single-library RNA expression analysis", help="A verified sample description"
    )
    p.add_argument(
        "--methods-file",
        type=Path,
        help="Plain-text methods, one paragraph per line; default analysis/methods.txt",
    )
    p.add_argument(
        "--interpretation-file",
        type=Path,
        help="Optional reviewed sample-specific interpretation, one paragraph per line",
    )
    p.add_argument("--min-features", type=float, default=200, help="Cutoff if qc_settings.tsv is absent")
    p.add_argument("--max-mt", type=float, default=20, help="Cutoff if qc_settings.tsv is absent")
    render(p.parse_args())


if __name__ == "__main__":
    main()
