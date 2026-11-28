"""Compare independently generated reference calls with the original RNA graph."""

import html
import json
import textwrap

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from discovery_figures import CMAP, PALETTE, sort_key
from figures import save
from reference_annotations import METHODS, fingerprint, validate

DISPLAY = {"celltypist": "CellTypist", "singler": "SingleR"}


def composition(cells, groups):
    keys = groups + ["status", "label"]
    result = cells.groupby(keys, sort=False, dropna=False).size().rename("n").reset_index()
    result["group_n"] = result.groupby(groups, dropna=False)["n"].transform("sum")
    result["percent"] = 100 * result.n / result.group_n
    return result


def comparison_figure(cells, method, stem):
    called = cells.status.eq("called")
    common = cells.loc[called, "label"].value_counts().head(7).index.tolist()
    mapped = cells.label.where(cells.label.isin(common), "Other called labels").where(called, cells.status)
    remaining = [v for v in mapped.unique() if v not in common]
    order = common + sorted(remaining)
    palette = dict(zip(common, PALETTE))
    status_colors = {"Other called labels": "#66777e", "out_of_scope": "#d5dce0",
                     "ambiguous": "#a8648b", "unassigned": "#a49e99",
                     "unscorable": "#353d48", "insufficient_detected_genes": "#d3b786"}
    for name in remaining:
        palette[name] = status_colors.get(name, "#9faeb1")
    clusters = sorted(cells.cluster.unique(), key=sort_key)
    counts = pd.crosstab(cells.cluster, mapped).reindex(index=clusters, columns=order, fill_value=0)
    values = counts.div(counts.sum(axis=1), axis=0) * 100
    height = max(5.1, .26 * len(clusters) + 2.25)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, height), constrained_layout=True,
                                     gridspec_kw={"width_ratios": [1, 1.1]})
    for label in sorted(order, key=lambda x: (x in common, x != "out_of_scope")):
        points = cells[mapped == label]
        left.scatter(points.umap_1, points.umap_2, s=4, color=palette[label],
                     linewidth=0, rasterized=True, alpha=.82, label=label)
    left.set_aspect("equal", adjustable="datalim")
    left.set(xticks=[], yticks=[], xlabel="RNA UMAP 1", ylabel="RNA UMAP 2")
    left.spines[["top", "right"]].set_visible(False)
    left.set_title(f"A    {DISPLAY[method]} calls", loc="left")
    handles = [Line2D([], [], marker="o", ls="", ms=5, color=palette[x]) for x in order]
    names = [textwrap.fill(str(x).replace("_", " "), 23) for x in order]
    left.legend(handles, names, loc="upper center", bbox_to_anchor=(.5, -.08),
                fontsize=8, ncol=2, frameon=False)
    image = right.imshow(values, cmap=CMAP, vmin=0, vmax=100, aspect="auto", interpolation="nearest")
    right.set_xticks(np.arange(len(order)), [textwrap.fill(v.replace("_", " "), 16) for v in order],
                     rotation=50, ha="right", fontsize=8)
    right.set_yticks(np.arange(len(clusters)),
                     [f"{c}  ({n:,})" for c, n in counts.sum(axis=1).items()], fontsize=8)
    right.set_ylabel("RNA graph cluster (profiles)")
    right.set_title("B    Calls within each cluster", loc="left")
    fig.colorbar(image, ax=right, fraction=.035, pad=.025, label="Profiles in cluster (%)")
    if len(clusters) <= 24:
        for i, j in zip(*np.where(values.to_numpy() >= 10)):
            value = values.iat[i, j]
            right.text(j, i, f"{value:.0f}", ha="center", va="center", fontsize=7,
                       color="white" if value >= 54 else "#0d3947")
    save(fig, stem)


def add_reference_section(report, results, broad, sub):
    report.body.append('<h2 id="references">Automatic cell-type annotation</h2>')
    base = results / "annotations"
    if not (base / "current.json").is_file():
        report.body.append("<p>This capture has no recorded reference classification run.</p>")
        return
    snapshot = json.loads((base / "current.json").read_text())
    if snapshot["fingerprint"] != fingerprint(results):
        report.body.append("<p>The input, broad labels or QC records changed after annotation. Repeat the annotate stage to update this comparison.</p>")
        return
    joined = broad.merge(sub[["barcode", "parent", "subcluster", "subgroup_label"]], on="barcode",
                         validate="one_to_one")
    report.body.append("<p>The two classifiers read RNA from the same retained barcodes. Their reference label vocabularies, training data and scores differ. Each figure uses the original RNA coordinates. The tables preserve marker-reviewed labels alongside both predictions.</p>")
    joined.insert(0, "sample", json.loads((results / "discovery_input.json").read_text())["sample"])
    active = []
    for method in METHODS:
        rec = snapshot["methods"][method]
        report.body.append(f"<h3>{DISPLAY[method]}</h3>")
        if rec["status"] != "complete":
            status = rec["status"]
            message = ("Classification was disabled for this run." if status == "disabled" else
                       "Classification failed. Inspect the method’s run.log in the recorded annotation directory and rerun the annotate stage.")
            report.body.append("<p>" + message + "</p>")
            continue
        directory = base / snapshot["generation"] / method
        meta = validate(directory, set(broad.barcode))
        calls = pd.read_csv(directory / "predictions.tsv", sep="\t", dtype={"barcode": str}, keep_default_na=False)
        cells = joined.merge(calls[["barcode", "label", "score", "status"]], on="barcode", validate="one_to_one")
        renamed = calls.rename(columns={c: method + "_" + c for c in calls if c != "barcode"})
        joined = joined.merge(renamed, on="barcode", validate="one_to_one")
        active.append(method)
        counts = cells.status.value_counts()
        status_text = ", ".join(f"{html.escape(str(s).replace('_', ' '))} {n:,}" for s, n in counts.items())
        report.body.append(f"<p>Of {len(cells):,} retained profiles, the recorded outcomes were {status_text}.</p>")
        if method == "celltypist":
            report.body.append("<p>CellTypist scores measure support within the selected model and scope. For an immune-only model, cells outside the eligible immune compartment receive an explicit scope status.</p>")
        else:
            report.body.append("<p>SingleR compares each RNA profile with the labeled reference and prunes weak assignments. Main and fine labels, when available, are evaluated separately. A healthy-tissue reference may give a tumor cell its nearest normal identity.</p>")
        metadata = pd.DataFrame([(k, v if isinstance(v, str) else json.dumps(v, ensure_ascii=False))
                                 for k, v in meta.items()], columns=["setting", "value"])
        report.export(method + "_metadata", metadata, DISPLAY[method] + " model, parameters and score definitions")
        # Show model provenance on the page as well as in the archive.
        selected = metadata[metadata.setting.str.lower().isin(
            ["model", "model_name", "reference", "reference_name", "scope", "score_definition",
             "reason", "species", "reference_version", "reference_release", "model_version"])]
        for row in selected.itertuples():
            report.body.append(f"<p class='small'><strong>{html.escape(row.setting.replace('_', ' ').capitalize())}</strong>  {html.escape(row.value)}</p>")
        for groups in (["cluster", "broad_label"], ["broad_label"], ["parent", "subcluster"]):
            tab = composition(cells, groups)
            key = "_".join(groups)
            report.export(f"{method}_by_{key}", tab, f"{DISPLAY[method]} predictions by {', '.join(groups)}")
        if (cells.status == "called").any():
            stem = "reference_" + method
            comparison_figure(cells, method, report.figdir / stem)
            report.figure(stem, f"{DISPLAY[method]} annotation across RNA clusters",
                          "A displays the most frequent called labels on the original RNA UMAP. B reports percentages of all retained profiles in each graph cluster, including unclassified profiles. The tables retain every label.",
                          f"{DISPLAY[method]} calls and their distribution across graph clusters.")
    if active:
        report.export("reference_predictions_by_barcode", joined.drop(columns=["umap_1","umap_2"]),
                      "Per-barcode RNA identity, local group, reference labels and scores")
        summary = joined.groupby(["cluster", "broad_label"], sort=False).size().rename("Profiles").to_frame()
        for method in active:
            output = []
            for (key, label), total in summary.Profiles.items():
                group = joined[joined.cluster == key]
                calls = group.loc[group[method + "_status"] == "called", method + "_label"].value_counts()
                if calls.empty:
                    output.append("No call")
                else:
                    names = " / ".join(calls[calls == calls.iloc[0]].index.astype(str))
                    output.append(f"{names} · {int(calls.iloc[0])}/{total} ({calls.iloc[0]/total:.0%})")
            summary[DISPLAY[method]] = output
        summary = summary.reset_index().rename(columns={"cluster": "RNA cluster", "broad_label": "Working identity"})
        report.body.append("<h3>Strongest reference call in each RNA cluster</h3><p>Each fraction uses all retained cells in that cluster. Tied leaders are displayed together.</p><div class='tablewrap'>" +
                           summary.to_html(index=False, border=0, escape=True) + "</div>")
    if len(active) == 2:
        both = joined.celltypist_status.eq("called") & joined.singler_status.eq("called")
        tally = joined[both].groupby(["celltypist_label", "singler_label"]).size().rename("n").reset_index()
        report.body.append(f"<p>Both methods issued a main label for {both.sum():,} of {len(joined):,} profiles. The paired table gives the original label names from each reference.</p>")
        report.export("paired_called_labels", tally, "Paired labels among profiles called by both methods")
