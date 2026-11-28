"""Run reference classifiers on the retained cells, publishing one consistent set of results."""

import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

SCRIPTS = Path(__file__).resolve().parent
METHODS = ("celltypist", "singler")


def fingerprint(results):
    digest = hashlib.sha256()
    for filename in ("discovery_input.json", "analysis/broad_cells.tsv", "qc/qc_cells.tsv.gz"):
        with (results / filename).open("rb") as stream:
            for chunk in iter(lambda: stream.read(1048576), b""):
                digest.update(chunk)
    return digest.hexdigest()


def retained_barcodes(results):
    with (results / "analysis/broad_cells.tsv").open() as f:
        values = [r["barcode"] for r in csv.DictReader(f, delimiter="\t")]
    if not values or "" in values or len(values) != len(set(values)):
        raise ValueError("Broad cell table contains empty or duplicate barcodes.")
    return set(values)


def validate(directory, barcodes):
    metadata = json.loads((directory / "metadata.json").read_text())
    seen = set()
    with (directory / "predictions.tsv").open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        if not {"barcode", "label", "score", "status"} <= set(rows.fieldnames or []):
            raise ValueError("Missing columns in predictions.tsv")
        for row in rows:
            barcode = row["barcode"]
            if barcode in seen or not row["status"].strip():
                raise ValueError("Repeated barcode or missing prediction status.")
            seen.add(barcode)
            if row["status"] == "called":
                if row["label"] in ("", "NA") or not math.isfinite(float(row["score"])):
                    raise ValueError("Called barcode missing a label or finite method score.")
    if seen != barcodes:
        raise ValueError(f"Prediction barcode mismatch ({len(barcodes-seen)} missing, {len(seen-barcodes)} extra).")
    return metadata


def run(a):
    base = a.results / "annotations"
    base.mkdir(parents=True, exist_ok=True)
    with (base / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        current = fingerprint(a.results)
        barcodes = retained_barcodes(a.results)
        generation = Path(tempfile.mkdtemp(dir=base, prefix="run_"))
        snapshot = {"generation": generation.name, "fingerprint": current, "methods": {}}
        for name in METHODS:
            if a.methods not in ("both", name):
                snapshot["methods"][name] = {"status": "disabled"}
                continue
            dest = generation / name
            dest.mkdir()
            command = ([a.celltypist_python, SCRIPTS / "annotate_celltypist.py",
                        "--model", a.celltypist_model, "--scope", a.celltypist_scope]
                       if name == "celltypist" else
                       [a.singler_rscript, SCRIPTS / "cluster/annotate_singler.R",
                        "--reference", a.singler_reference, "--cores", str(a.cores)])
            command += ["--results", a.results, "--species", a.species, "--out", dest]
            record = {"argv": list(map(str, command))}
            try:
                with (dest / "run.log").open("w") as log:
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
                validate(dest, barcodes)
                record["status"] = "complete"
            except (OSError, ValueError, TypeError, subprocess.CalledProcessError) as exc:
                # A missing reference should leave the other classifier and the RNA report usable.
                record.update(status="failed", reason=str(exc))
                print(f"{name}: failed; inspect {dest / 'run.log'}", file=sys.stderr, flush=True)
            snapshot["methods"][name] = record
        if current != fingerprint(a.results):
            raise RuntimeError("Input or broad labels changed during classification. Repeat the annotation stage.")
        temp = generation / "manifest.json"
        temp.write_text(json.dumps(snapshot, indent=2) + "\n")
        os.replace(temp, base / "current.json")
        print(", ".join(f"{name}={info['status']}" for name, info in snapshot["methods"].items()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, required=True)
    p.add_argument("--species", required=True)
    p.add_argument("--methods", choices=["both", *METHODS, "none"], default="both")
    p.add_argument("--celltypist-python", default=sys.executable)
    p.add_argument("--singler-rscript", default="Rscript")
    p.add_argument("--celltypist-model", default="auto")
    p.add_argument("--celltypist-scope", choices=["auto", "all", "immune"], default="auto")
    p.add_argument("--singler-reference", default="auto")
    p.add_argument("--cores", default=1, type=int)
    run(p.parse_args())
