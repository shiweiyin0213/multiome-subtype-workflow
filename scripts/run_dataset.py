#!/usr/bin/env python3
"""Run RNA QC, broad annotation, within-lineage discovery and English reporting on a count dataset."""

import csv
import html
import json
from pathlib import Path
import subprocess
import sys
from argparse import Namespace
from run_discovery import parser


def records_for(args):
    from prepare_dataset import from_source, identify_kind

    cache = args.out / "prepared_inputs"
    cache.mkdir(parents=True, exist_ok=True)
    if args.libraries:
        sheet = args.libraries.resolve()
        with sheet.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if not rows or any(not r.get("sample") or not r.get("input") for r in rows):
            raise ValueError(
                "A library manifest requires sample and input columns and at least one capture."
            )
    else:
        sheet = None
        rows = [
            dict(input=str(args.input.resolve()), sample=args.sample or args.input.stem)
        ]
    records = []
    seen = set()
    for i, row in enumerate(rows, 1):
        local = Namespace(**vars(args))
        local.sample = row["sample"]
        local.input = (
            sheet.parent / row["input"] if sheet else Path(row["input"])
        ).resolve()
        for key in (
            "layer",
            "capture_field",
            "barcode_field",
            "gene_symbol_field",
            "rds_assay",
            "input_kind",
            "species",
            "assay",
            "platform",
            "count_unit",
            "context",
            "tissue",
            "annotations",
            "celltypist_scope",
        ):
            if row.get(key):
                setattr(local, key, row[key])
        for key in ("singler_reference", "celltypist_model"):
            if row.get(key):
                candidate = sheet.parent / row[key]
                setattr(local, key, str(candidate.resolve()) if candidate.is_file() else row[key])
        if row.get("cell_metadata"):
            local.cell_metadata = (sheet.parent / row["cell_metadata"]).resolve()
        if row.get("panel"):
            local.panel = (sheet.parent / row["panel"]).resolve()
        folder = cache / f"source_{i:03d}"
        folder.mkdir(exist_ok=True)
        kind = local.input_kind or identify_kind(local.input)
        for sample, h5 in from_source(local, folder):
            if sample in seen:
                raise ValueError(
                    f"Repeated capture name {sample!r}; use unique library identifiers."
                )
            seen.add(sample)
            records.append((sample, h5, local, kind))
    return records


def main():
    p = parser(dataset=True)
    p.description = __doc__
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--input",
        type=Path,
        help="H5, H5AD, MEX directory or Seurat/SingleCellExperiment RDS",
    )
    group.add_argument(
        "--libraries", type=Path, help="Tab-separated manifest, one input per capture"
    )
    p.add_argument(
        "--cell-metadata",
        type=Path,
        help="External TSV keyed by unique barcode, for count tables and MEX inputs",
    )
    p.add_argument("--layer", help="Raw-count H5AD layer, X or raw.X")
    p.add_argument(
        "--capture-field",
        help="Cell metadata column identifying independent capture(s)",
    )
    p.add_argument(
        "--barcode-field", help="AnnData obs column containing original barcodes"
    )
    p.add_argument(
        "--gene-symbol-field", help="Feature metadata column containing gene symbols"
    )
    p.add_argument(
        "--rds-assay",
        help="RNA assay for Seurat or count assay for SingleCellExperiment",
    )
    a = p.parse_args()
    if a.stage != "all" or a.h5:
        p.error(
            "Use --input for a new discovery run. For staged review or reporting use run_discovery.py on the capture results."
        )

    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    # A second submission must not replace prepared matrices or report tables mid-run.
    import fcntl

    run_lock = (a.out / ".discovery.lock").open("a")
    try:
        fcntl.flock(run_lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        p.error("Another analysis is writing this output directory.")
    source = (a.libraries or a.input).resolve()
    source_config = {
        "source": str(source),
        "manifest": a.libraries.read_text() if a.libraries else None,
        "layer": a.layer,
        "capture_field": a.capture_field,
        "barcode_field": a.barcode_field,
        "gene_symbol_field": a.gene_symbol_field,
        "rds_assay": a.rds_assay,
        "sample": a.sample,
        "cell_metadata": str(a.cell_metadata.resolve()) if a.cell_metadata else None,
    }
    gate = a.out / "source_config.json"
    if gate.exists() and json.loads(gate.read_text()) != source_config:
        p.error(
            "Different source configuration in this output directory. Choose a new --out."
        )
    gate.write_text(json.dumps(source_config, indent=2) + "\n")
    try:
        records = records_for(a)
    except (ValueError, OSError, KeyError) as e:
        p.error(str(e))
    if len(records) > 1 and any(
        [
            a.bam,
            a.nuclear_fraction,
            a.damage_groups,
            a.raw_h5,
            a.doublet_cache,
            a.broad_review,
            a.subgroup_review,
        ]
    ):
        p.error(
            "Use capture-specific QC files and label reviews with run_discovery.py separately for each capture."
        )
    # Keep the source -> capture -> analysis path relationship in the private report.
    jobs = []
    for i, (sample, h5, local, kind) in enumerate(records, 1):
        if not local.assay:
            local.assay = "unknown"
        out = a.out if len(records) == 1 else a.out / "captures" / f"capture_{i:03d}"
        cmd = [
            sys.executable,
            str(Path(__file__).with_name("run_discovery.py")),
            "--h5",
            str(h5),
            "--out",
            str(out),
            "--sample",
            sample,
            "--input-kind",
            kind,
            "--assay",
            local.assay,
        ]
        for key in (
            "species",
            "panel",
            "platform",
            "count_unit",
            "mt_pattern",
            "mt_genes",
            "context",
            "tissue",
            "seed",
            "cores",
            "min_features",
            "max_mt",
            "min_parent",
            "min_child",
            "stability_repeats",
            "bam",
            "nuclear_fraction",
            "damage_groups",
            "raw_h5",
            "doublet_cache",
            "library_notes",
            "broad_review",
            "subgroup_review",
            "methods_file",
            "interpretation_file",
            "annotations",
            "celltypist_model",
            "celltypist_scope",
            "singler_reference",
            "celltypist_python",
            "singler_rscript",
        ):
            value = getattr(local, key)
            if value is not None and value != "":
                cmd.extend(["--" + key.replace("_", "-"), str(value)])
        if local.skip_mt:
            cmd.append("--skip-mt")
        jobs.append(
            dict(
                sample=sample,
                source=str(local.input),
                layer=local.layer,
                assay=local.assay,
                capture_field=local.capture_field,
                prepared_input=str(h5),
                out=str(out),
                command=cmd,
            )
        )
    (a.out / "dataset_inputs.json").write_text(json.dumps(jobs, indent=2) + "\n")
    summary = []
    for job in jobs:
        subprocess.run(job["command"], check=True)
        out = Path(job["out"])
        with (out / "qc/qc_flow.tsv").open() as f:
            flow = list(csv.DictReader(f, delimiter="\t"))
        with (out / "analysis/broad_annotations.tsv").open() as f:
            groups = list(csv.DictReader(f, delimiter="\t"))
        with (out / "analysis/subgroup_status.tsv").open() as f:
            subs = list(csv.DictReader(f, delimiter="\t"))
        summary.append(
            dict(
                capture=job["sample"],
                input=int(flow[0]["n"]),
                retained=int(flow[-1]["n"]),
                clusters=len(groups),
                supported_partitions=sum(
                    row["status"] == "supported_partition" for row in subs
                ),
                report=str((out / "report/report.html").relative_to(a.out)),
            )
        )
    with (a.out / "capture_summary.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=summary[0], delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    items = [
        f'<li><a href="{html.escape(r["report"], quote=True)}">{html.escape(r["capture"])}</a> — {r["retained"]:,} retained cells; {r["clusters"]} broad graph clusters.</li>'
        for r in summary
    ]
    (a.out / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>Single-cell RNA discovery</title><main><h1>RNA discovery by capture</h1><ul>'
        + "".join(items)
        + "</ul></main></html>"
    )
    print(a.out / "index.html")


if __name__ == "__main__":
    main()
