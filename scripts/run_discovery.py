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


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["all", "qc", "broad", "subgroups", "labels", "report"], default="all")
    p.add_argument("--out", type=Path, required=True, help="Private project results directory")
    p.add_argument("--sample", required=True, help="Capture/library identifier")
    p.add_argument("--h5", type=Path, help="Called-barcode, integer RNA counts")
    p.add_argument("--input-kind", choices=["cellranger", "cellbender"])
    p.add_argument("--assay", choices=["whole-cell", "nuclei"])
    p.add_argument("--species", choices=["auto", "human", "mouse"], default="auto")
    p.add_argument("--tissue", default="")
    p.add_argument("--context", default="", help="Sample description for the report")
    p.add_argument("--panel", type=Path, help="TSV with lineage and gene columns, matched to the tissue and species")
    p.add_argument("--raw-h5", type=Path, help="Matched raw droplet matrix for optional diagnostics")
    p.add_argument("--doublet-cache", type=Path, help="Exact same input, QC and seed; reusable scDblFinder model output")
    p.add_argument("--bam", type=Path)
    p.add_argument("--nuclear-fraction", type=Path)
    p.add_argument("--damage-groups", type=Path)
    p.add_argument("--library-notes", type=Path, help="Record capture and alignment provenance in QC methods")
    p.add_argument("--min-features", type=int, default=200)
    p.add_argument("--max-mt", type=float, default=20)
    p.add_argument("--min-parent", type=int, default=80)
    p.add_argument("--min-child", type=int, default=20)
    p.add_argument("--cores", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--broad-review", type=Path)
    p.add_argument("--subgroup-review", type=Path)
    p.add_argument("--methods-file", type=Path)
    p.add_argument("--interpretation-file", type=Path, help="Optional evidence-reviewed English interpretation")
    return p


def optional(command, flag, value):
    if value is not None:
        command.extend([flag, str(value)])


def execute(out, stage, command):
    command = list(map(str, command))
    print(shlex.join(command), flush=True)
    record = {"stage": stage, "start_utc": datetime.now(timezone.utc).isoformat(), "argv": command}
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
    stages = ["qc", "broad", "subgroups", "report"] if a.stage == "all" else [a.stage]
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
            p.error("Whole-cell DropletQC damage classification is unsuitable for isolated nuclei.")
        from select_references import inspect_h5, write_json
        evidence = inspect_h5(a.h5)
        detected = evidence["detected_species"]
        species = detected if a.species == "auto" else a.species
        if species not in ("human", "mouse") or detected not in (species, "unknown"):
            p.error(f"Check species evidence ({detected}) and the supplied --species.")
        if saved and (str(a.h5.resolve()), a.input_kind, a.assay) != (saved.get("h5"), saved.get("input_kind"), saved.get("assay")):
            p.error("A different input was used here. Select a new --out for that input.")
        saved = dict(sample=a.sample, h5=str(a.h5.resolve()), input_kind=a.input_kind,
                     assay=a.assay, species=species, tissue=a.tissue, context=a.context,
                     species_evidence=evidence)
        write_json(manifest_path, saved)
    if any(s in stages for s in ("broad", "subgroups")) and not a.panel:
        if saved.get("species") == "mouse" and saved.get("tissue", "").lower() in ("inner ear", "cochlea", "vestibular ganglion"):
            a.panel = ROOT / "assets/example_lineage_panels_mouse.tsv"
        elif saved.get("species") == "human" and any(x in (saved.get("tissue","")+" "+saved.get("context","")).lower() for x in ("sarcoma", "tumor", "tumour", "carcinoma")):
            a.panel = ROOT / "assets/example_lineage_panels_human_tumor.tsv"

    for stage in stages:
        if stage == "qc":
            cmd = ["Rscript", SCRIPTS / "cluster/discovery_qc.R", "--h5", a.h5, "--sample", a.sample,
                   "--species", saved["species"], "--assay", a.assay, "--input-kind", a.input_kind,
                   "--out", qc, "--seed", a.seed,
                   "--cores", a.cores, "--min-features", a.min_features, "--max-mt", a.max_mt]
            for flag, val in [("--raw-h5", a.raw_h5), ("--doublet-cache", a.doublet_cache), ("--bam", a.bam), ("--nuclear-fraction", a.nuclear_fraction), ("--damage-groups", a.damage_groups), ("--library-notes", a.library_notes)]:
                optional(cmd, flag, val)
        elif stage in ("broad", "subgroups", "labels"):
            cmd = ["Rscript", SCRIPTS / "cluster/expression_clusters.R", "--stage", stage, "--out", analysis]
            if stage != "labels":
                cmd.extend(["--singlets", qc / "singlets.rds", "--seed", a.seed,
                            "--min-parent", a.min_parent, "--min-child", a.min_child])
                optional(cmd, "--panel", a.panel)
            if stage == "subgroups":
                optional(cmd, "--broad-review", a.broad_review)
            if stage in ("subgroups", "labels"):
                optional(cmd, "--subgroup-review", a.subgroup_review)
        else:
            cmd = [sys.executable, SCRIPTS / "discovery_report.py", "--results", a.out,
                   "--out", a.out / "report", "--sample", a.sample]
            context = a.context or saved.get("context")
            optional(cmd, "--context", context or None)
            optional(cmd, "--methods-file", a.methods_file)
            optional(cmd, "--interpretation-file", a.interpretation_file)
        execute(a.out, stage, cmd)


if __name__ == "__main__":
    main()
