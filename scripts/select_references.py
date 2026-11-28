#!/usr/bin/env python3
"""Identify the RNA species in a 10x H5 and select applicable published references."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile

import h5py


CATALOG = Path(__file__).resolve().parents[1] / "assets/reference_catalog.json"
SPECIES_PATTERNS = {
    "human": re.compile(r"(?<![a-z0-9])(?:grch\d+|hg\d+|homo[ _-]sapiens|human)(?![a-z0-9])", re.I),
    "mouse": re.compile(r"(?<![a-z0-9])(?:grcm\d+|mm\d+|mus[ _-]musculus|mouse)(?![a-z0-9])", re.I),
}
ENSEMBL = re.compile(r"(?:^|_)(ENS[A-Z]*G)\d{11}(?:\.\d+)?$")
SPECIES_PREFIXES = {"ENSG": "human", "ENSMUSG": "mouse"}


def inspect_h5(path):
    """Read feature metadata only. Counts, barcodes and patient data are not needed."""
    genomes, identifiers, modalities = Counter(), Counter(), Counter()
    with h5py.File(path, "r") as h5:
        if "matrix/features" in h5:
            features = h5["matrix/features"]
            types = features["feature_type"].asstr()[:]
            modalities.update(types)
            rna = types == "Gene Expression"
            if not rna.any():
                raise ValueError("No Gene Expression features in this H5.")
            if "genome" in features:
                genomes.update(features["genome"].asstr()[:][rna])
            rna_ids = features["id"].asstr()[:][rna]
        else:
            # Cell Ranger v2 stores each RNA genome in a group of its own.
            rna_ids = []
            for genome, group in h5.items():
                if isinstance(group, h5py.Group) and "genes" in group and "gene_names" in group:
                    ids = group["genes"].asstr()[:]
                    rna_ids.extend(ids)
                    genomes[genome] += len(ids)
            if not rna_ids:
                raise ValueError("Expected 10x RNA feature metadata (matrix/features or v2 genome groups).")
            modalities["Gene Expression"] = len(rna_ids)
        for gene_id in rna_ids:
            matched = ENSEMBL.search(gene_id)
            if matched:
                identifiers[SPECIES_PREFIXES.get(matched[1], "other:" + matched[1])] += 1

    genomes.pop("", None)
    genome_species = {s for tag in genomes for s, pattern in SPECIES_PATTERNS.items() if pattern.search(tag)}
    species = genome_species | set(identifiers)
    if len(species) > 1:
        detected = "mixed_or_conflicting"
    elif len(species) == 1:
        detected = next(iter(species))
        if detected.startswith("other:"):
            detected = "unsupported"
        elif len(genomes) > 1 and any(not any(p.search(tag) for p in SPECIES_PATTERNS.values()) for tag in genomes):
            detected = "ambiguous"
    else:
        detected = "unknown"
    return {"detected_species": detected, "rna_genomes": dict(sorted(genomes.items())),
            "ensembl_ids_by_species": dict(sorted(identifiers.items())),
            "feature_types": dict(sorted(modalities.items()))}


def reference_plan(evidence, requested, tissue, context, lineages, catalog):
    detected = evidence["detected_species"]
    if requested == "auto":
        species = detected
    elif detected in (requested, "unknown"):
        species = requested
    else:
        raise ValueError(f"--species {requested} conflicts with RNA evidence ({detected}); check the input.")
    tissue = " ".join(tissue.casefold().replace("_", " ").split())
    lineages = set(lineages)
    tumor_tissues = {t for entry in catalog["references"] if entry["context"] == "tumor"
                     for t in entry.get("tissues", [])}
    if tissue in tumor_tissues:
        if context == "healthy":
            raise ValueError("The tumor tissue supplied conflicts with --context healthy.")
        context = "tumor"
    selected = []
    for entry in catalog["references"]:
        if entry["species"] != species or entry["context"] != context:
            continue
        if entry.get("tissues") and tissue not in entry["tissues"]:
            continue
        if entry.get("lineage") and entry["lineage"] not in lineages:
            continue
        selected.append(entry)
    example_panel = next((p["path"] for p in catalog["example_panels"] if p["species"] == species
                          and p.get("context", context) == context
                          and ("tissues" not in p or tissue in p["tissues"])), None)
    return {"species": species, "species_request": requested, **evidence,
            "tissue": tissue, "context": context, "requested_lineages": sorted(lineages),
            "catalog_version": catalog["version"], "example_panel": example_panel, "references": selected}


def write_json(path, result):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=path.parent, encoding="utf-8", delete=False) as handle:
        json.dump(result, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    Path(handle.name).replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", required=True, type=Path)
    parser.add_argument("--species", choices=["auto", "human", "mouse"], default="auto")
    parser.add_argument("--tissue", default="", help="User-supplied tissue or histology, e.g. sarcoma")
    parser.add_argument("--context", choices=["unknown", "tumor", "healthy"], default="unknown")
    parser.add_argument("--lineage", action="append", choices=["T", "NK", "myeloid"], default=[],
                        help="Repeat once per independently identified query lineage")
    parser.add_argument("--out", type=Path, help="Save the complete JSON plan and species evidence")
    parser.add_argument("--print-species", action="store_true", help="Print only the resolved species")
    args = parser.parse_args()
    try:
        evidence = inspect_h5(args.h5)
        with CATALOG.open() as handle:
            catalog = json.load(handle)
        result = reference_plan(evidence, args.species, args.tissue, args.context, args.lineage, catalog)
        if args.out:
            write_json(args.out, result)
        if result["species"] not in SPECIES_PATTERNS:
            parser.exit(2, f"RNA species is {result['species']}. Check the reference assembly and Ensembl IDs. "
                           "For missing metadata, supply a confirmed --species. Separate mixed-species RNA first.\n")
        print(result["species"] if args.print_species else json.dumps(result, indent=2, ensure_ascii=False))
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"Cannot select references: {exc}\n")


if __name__ == "__main__":
    main()
