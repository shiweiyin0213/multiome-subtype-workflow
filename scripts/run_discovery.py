#!/usr/bin/env python3
"""Discover broad lineages and expression programs within one single-cell library."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shlex
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parent


def parser(dataset=False):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--stage",
        choices=["all", "qc", "broad", "subgroups", "labels", "annotate", "report"],
        default="all",
    )
    p.add_argument(
        "--out", type=Path, required=True, help="Private project results directory"
    )
    p.add_argument("--sample", required=not dataset, help="Capture/library identifier")
    p.add_argument("--h5", type=Path, help="Called-barcode, integer RNA counts")
    p.add_argument("--input-kind", choices=["cellranger", "cellbender", "counts"])
    p.add_argument(
        "--assay", choices=["whole-cell", "nuclei", "unknown"], default="unknown"
    )
    p.add_argument(
        "--species",
        default="auto",
        help="Auto-detect human/mouse; supply a documented taxon for other organisms",
    )
    p.add_argument("--platform", choices=["droplet", "plate", "unknown"])
    p.add_argument("--count-unit", choices=["umi", "reads", "unknown"])
    mt = p.add_mutually_exclusive_group()
    mt.add_argument(
        "--mt-genes", type=Path, help="One mitochondrial feature identifier per line"
    )
    mt.add_argument(
        "--mt-pattern", help="Regex identifying mitochondrial genes for this annotation"
    )
    mt.add_argument(
        "--skip-mt",
        action="store_true",
        help="Explicitly proceed without mitochondrial assessment",
    )
    p.add_argument("--tissue", default="")
    p.add_argument("--context", default="", help="Sample description for the report")
    p.add_argument(
        "--panel",
        type=Path,
        help="TSV with lineage and gene columns, matched to the tissue and species",
    )
    p.add_argument(
        "--raw-h5",
        type=Path,
        help="Matched raw droplet matrix for optional diagnostics",
    )
    p.add_argument(
        "--doublet-cache",
        type=Path,
        help="Exact same input, QC and seed; reusable scDblFinder model output",
    )
    p.add_argument("--bam", type=Path)
    p.add_argument("--nuclear-fraction", type=Path)
    p.add_argument("--damage-groups", type=Path)
    p.add_argument(
        "--library-notes",
        type=Path,
        help="Record capture and alignment provenance in QC methods",
    )
    p.add_argument("--min-features", type=int, default=200)
    p.add_argument("--max-mt", type=float, default=20)
    p.add_argument("--min-parent", type=int, default=80)
    p.add_argument("--min-child", type=int, default=20)
    p.add_argument(
        "--stability-repeats",
        type=int,
        default=10,
        help="Within-parent 80%% graph resamples; 0 skips, >=3 assesses",
    )
    p.add_argument("--cores", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--broad-review", type=Path)
    p.add_argument("--subgroup-review", type=Path)
    p.add_argument("--methods-file", type=Path)
    p.add_argument(
        "--interpretation-file",
        type=Path,
        help="Optional evidence-reviewed English interpretation",
    )
    p.add_argument("--annotations", choices=["both", "celltypist", "singler", "none"], default="both")
    p.add_argument("--celltypist-model", default="auto", help="Official model name or trusted local model file")
    p.add_argument("--celltypist-scope", choices=["auto", "immune", "all"], default="auto")
    p.add_argument("--singler-reference", default="auto", help="celldex reference or local labeled reference RDS")
    p.add_argument("--celltypist-python", default=sys.executable, help="Python with CellTypist installed")
    p.add_argument("--singler-rscript", default="Rscript", help="Rscript with SingleR and celldex installed")
    return p


def optional(command, flag, value):
    if value is not None:
        command.extend([flag, str(value)])


def execute(out, stage, command):
    command = list(map(str, command))
    print(shlex.join(command), flush=True)
    record = {
        "stage": stage,
        "start_utc": datetime.now(timezone.utc).isoformat(),
        "argv": command,
    }
    try:
        subprocess.run(command, check=True)
        record["success"] = True
    except (subprocess.CalledProcessError, OSError):
        record["success"] = False
        raise
    finally:
        record["end_utc"] = datetime.now(timezone.utc).isoformat()
        with (out / "commands.jsonl").open("a") as f:
            f.write(json.dumps(record) + "\n")


def main():
    p = parser()
    a = p.parse_args()
    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    stages = ["qc", "broad", "subgroups", "annotate", "report"] if a.stage == "all" else [a.stage]
    if a.panel and not a.panel.is_file():
        p.error(f"Cannot read marker panel: {a.panel}")
    if a.stage == "labels" and a.subgroup_review is None:
        p.error("--stage labels requires --subgroup-review to apply a naming revision.")
    qc = a.out / "qc"
    analysis = a.out / "analysis"
    manifest_path = a.out / "discovery_input.json"
    saved = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    if saved and a.sample != saved["sample"]:
        p.error("This results directory belongs to a different sample.")
    if "qc" in stages:
        if not (a.h5 and a.input_kind and a.assay):
            p.error("QC requires --h5, --input-kind and --assay.")
        if a.assay == "nuclei" and (a.bam or a.nuclear_fraction or a.damage_groups):
            p.error(
                "Whole-cell DropletQC damage classification is unsuitable for isolated nuclei."
            )
        from select_references import inspect_h5, write_json

        evidence = inspect_h5(a.h5)
        detected = evidence["detected_species"]
        requested = a.species.strip()
        if not requested:
            p.error("Empty species name.")
        species = detected if requested.casefold() == "auto" else requested
        if species in ("unsupported", "ambiguous"):
            species = "unknown"
        if detected in ("mixed_or_conflicting", "ambiguous") or (
            detected in ("human", "mouse") and species.casefold() != detected
        ):
            p.error(
                f"Check mixed/conflicting species evidence ({detected}) and the supplied --species."
            )
        if species.casefold() in ("human", "mouse", "unknown"):
            species = species.casefold()
        platform = a.platform or (
            "droplet" if a.input_kind in ("cellranger", "cellbender") else "unknown"
        )
        count_unit = a.count_unit or (
            "umi" if a.input_kind in ("cellranger", "cellbender") else "unknown"
        )
        if saved and (str(a.h5.resolve()), a.input_kind, a.assay) != (
            saved.get("h5"),
            saved.get("input_kind"),
            saved.get("assay"),
        ):
            p.error(
                "A different input was used here. Select a new --out for that input."
            )
        saved = dict(
            sample=a.sample,
            h5=str(a.h5.resolve()),
            input_kind=a.input_kind,
            assay=a.assay,
            species=species,
            tissue=a.tissue,
            context=a.context,
            platform=platform,
            count_unit=count_unit,
            species_evidence=evidence,
        )
        write_json(manifest_path, saved)
    if any(s in stages for s in ("broad", "subgroups")) and not a.panel:
        if saved.get("panel"):
            a.panel = Path(saved["panel"])
        elif saved.get("species") in ("human", "mouse"):
            a.panel = ROOT / "assets" / ("core_lineages_" + saved["species"] + ".tsv")
    if "broad" in stages and saved:
        from select_references import write_json

        saved["panel"] = str(a.panel.resolve()) if a.panel else None
        write_json(manifest_path, saved)
    for stage in stages:
        if stage == "qc":
            cmd = [
                "Rscript",
                SCRIPTS / "cluster/discovery_qc.R",
                "--h5",
                a.h5,
                "--sample",
                a.sample,
                "--species",
                saved["species"],
                "--assay",
                a.assay,
                "--input-kind",
                a.input_kind,
                "--out",
                qc,
                "--platform",
                saved["platform"],
                "--count-unit",
                saved["count_unit"],
                "--seed",
                a.seed,
                "--cores",
                a.cores,
                "--min-features",
                a.min_features,
                "--max-mt",
                a.max_mt,
            ]
            if a.skip_mt:
                cmd.append("--skip-mt")
            for flag, val in [
                ("--mt-genes", a.mt_genes),
                ("--mt-pattern", a.mt_pattern),
                ("--raw-h5", a.raw_h5),
                ("--doublet-cache", a.doublet_cache),
                ("--bam", a.bam),
                ("--nuclear-fraction", a.nuclear_fraction),
                ("--damage-groups", a.damage_groups),
                ("--library-notes", a.library_notes),
            ]:
                optional(cmd, flag, val)
        elif stage in ("broad", "subgroups", "labels"):
            cmd = [
                "Rscript",
                SCRIPTS / "cluster/expression_clusters.R",
                "--stage",
                stage,
                "--out",
                analysis,
            ]
            if stage != "labels":
                cmd.extend(
                    [
                        "--singlets",
                        qc / "singlets.rds",
                        "--seed",
                        a.seed,
                        "--min-parent",
                        a.min_parent,
                        "--min-child",
                        a.min_child,
                    ]
                )
                optional(cmd, "--panel", a.panel)
                if stage == "subgroups":
                    cmd.extend(["--stability-repeats", a.stability_repeats])
                unit = saved.get(
                    "count_unit",
                    "umi"
                    if saved.get("input_kind") in ("cellranger", "cellbender")
                    else "unknown",
                )
                cmd.extend(["--normalization", "sct" if unit == "umi" else "log"])
            if stage == "subgroups":
                optional(cmd, "--broad-review", a.broad_review)
            if stage in ("subgroups", "labels"):
                optional(cmd, "--subgroup-review", a.subgroup_review)
        elif stage == "annotate":
            cmd = [sys.executable, SCRIPTS / "reference_annotations.py", "--results", a.out,
                   "--species", saved.get("species", "unknown"), "--methods", a.annotations,
                   "--celltypist-model", a.celltypist_model, "--celltypist-scope", a.celltypist_scope,
                   "--singler-reference", a.singler_reference, "--cores", a.cores,
                   "--celltypist-python", a.celltypist_python, "--singler-rscript", a.singler_rscript]
        else:
            cmd = [
                sys.executable,
                SCRIPTS / "discovery_report.py",
                "--results",
                a.out,
                "--out",
                a.out / "report",
                "--sample",
                a.sample,
            ]
            context = a.context or saved.get("context")
            optional(cmd, "--context", context or None)
            optional(cmd, "--methods-file", a.methods_file)
            optional(cmd, "--interpretation-file", a.interpretation_file)
        execute(a.out, stage, cmd)


if __name__ == "__main__":
    main()
