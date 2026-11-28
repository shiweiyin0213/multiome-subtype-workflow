"""Score retained cells with a species- and population-compatible CellTypist model."""

import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_dataset import validate_counts


DEFAULT_MODEL = "Immune_All_Low.pkl"
CATALOG_URL = "https://celltypist.cog.sanger.ac.uk/models/models.json"
IMMUNE_MODELS = {DEFAULT_MODEL, "Immune_All_High.pkl"}
# Human entries in the official catalog whose training species is absent from
# both the name and the short description (catalog accessed 2026-11-27).
HUMAN_MODELS = IMMUNE_MODELS | {
    "Adult_COVID19_PBMC.pkl",
    "Autopsy_COVID19_Lung.pkl",
    "COVID19_Immune_Landscape.pkl",
    "Healthy_COVID19_PBMC.pkl",
    "Lethal_COVID19_Lung.pkl",
    "PaediatricAdult_COVID19_Airway.pkl",
    "PaediatricAdult_COVID19_PBMC.pkl",
    "Thymus_Allograft_PBMC.pkl",
}
IMMUNE = re.compile(
    r"(?:^|\b)(?:immune|myeloid|lymphoid|lymphocytes?|T[- ]cells?|B[- ]cells?|"
    r"NK|monocytes?|macrophages?|dendritic|mast cells?|plasma cells?|plasmablasts?|"
    r"neutrophils?|eosinophils?|basophils?|granulocytes?|granulocytic|microglia|natural killer)\b",
    re.I,
)
UNCERTAIN = re.compile(
    r"\b(?:unresolved|unknown|unassigned|ambiguous|mixed|doublet|"
    r"contamination|low.confidence|non[- ]?(?:immune|lymphoid|myeloid))\b",
    re.I,
)


def immune_candidates(labels):
    return labels.str.contains(IMMUNE, na=False) & ~labels.str.contains(
        UNCERTAIN, na=False
    )


def read_rna(path, selected_barcodes):
    """Select RNA from 10x H5. Preserve original barcodes and collapse duplicate symbols."""
    with h5py.File(path) as f:
        if "matrix" in f:
            m = f["matrix"]
            features = m["features"]
            genes = features["name"].asstr()[:]
            keep = (
                features["feature_type"].asstr()[:] == "Gene Expression"
                if "feature_type" in features
                else np.ones(len(genes), dtype=bool)
            )
        else:
            genomes = [
                g for g in f.values() if isinstance(g, h5py.Group) and "gene_names" in g
            ]
            if len(genomes) != 1:
                raise ValueError(
                    "Expected a single-genome 10x matrix with RNA gene symbols."
                )
            m = genomes[0]
            genes = m["gene_names"].asstr()[:]
            keep = np.ones(len(genes), dtype=bool)
        barcodes = pd.Index(m["barcodes"].asstr()[:])
        if not barcodes.is_unique:
            raise ValueError("Duplicate barcodes in the capture count matrix.")
        positions = barcodes.get_indexer(selected_barcodes)
        if (positions < 0).any():
            raise ValueError(
                f"{sum(positions < 0)} reviewed barcodes are missing from the count matrix."
            )
        x = sparse.csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])
        )
        counts = validate_counts(x[:, positions][keep]).T.tocsr()
    keys, symbols = pd.factorize(genes[keep], sort=False)
    if len(keys) != len(symbols):
        group = sparse.csr_matrix(
            (np.ones(len(keys), dtype=np.int32), (np.arange(len(keys)), keys)),
            shape=(len(keys), len(symbols)),
        )
        counts = (counts @ group).tocsr()
    return counts, pd.Index(symbols)


def model_file(requested, species):
    """Fetch just the selected official model or read an explicitly supplied, trusted path."""
    from celltypist import models

    if "/" in requested or requested.startswith("~"):
        source = Path(requested).expanduser().resolve(strict=True)
        return source, {
            "provenance": "user-supplied trusted local model",
            "source": str(source),
        }
    catalog = {m["filename"]: m for m in models.get_models_index()["models"]}
    if requested not in catalog:
        raise ValueError(
            f"Unknown official CellTypist model {requested}. For a trusted local model, supply its path."
        )
    rec = catalog[requested]
    animal_tags = {
        "mouse": "mouse",
        "macaque": "macaque",
        "pig": "pig",
        "human": "human",
    }
    model_species = next(
        (s for tag, s in animal_tags.items() if tag in requested.lower()), None
    )
    if model_species is None and (
        requested in HUMAN_MODELS or "human" in rec.get("details", "").lower()
    ):
        model_species = "human"
    if model_species and model_species != species:
        raise ValueError(
            f"{requested} is a {model_species} model; capture species is {species}."
        )
    if model_species is None:
        raise ValueError(
            f"No verified species in official metadata for {requested}. "
            "Supply a trusted local model path after verifying the species."
        )
    path = Path(models.get_model_path(requested))
    if not path.is_file():
        models.download_models(model=[requested])
    if not path.is_file():
        raise FileNotFoundError(
            f"Download failed for {requested}; check the CellTypist cache or network."
        )
    return path, {
        "provenance": "CellTypist official catalog",
        "catalog_url": CATALOG_URL,
        "reference_version": rec.get("version"),
        "source": rec.get("source"),
        "model_url": rec.get("url"),
        "details": rec.get("details"),
    }


def summarize_probabilities(prob, cutoff):
    winners = prob.gt(cutoff)
    n = winners.sum(axis=1)
    out = pd.DataFrame(index=prob.index)
    out["score"] = prob.max(axis=1)
    out["best_label"] = prob.idxmax(axis=1)
    out["status"] = np.select(
        [n == 1, n > 1], ["called", "ambiguous"], default="unassigned"
    )
    out["label"] = out["best_label"].where(n == 1, "")
    out["passing_labels"] = [
        "|".join(prob.columns[mask]) for mask in winners.to_numpy()
    ]
    return out


def run(results, species, requested, scope, out_dir, threshold=0.5):
    manifest = json.loads((results / "discovery_input.json").read_text())
    cells = pd.read_csv(
        results / "analysis/broad_cells.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    if (cells.barcode == "").any() or not cells.barcode.is_unique:
        raise ValueError(
            "Expected unique, nonempty original barcodes within a single capture."
        )
    known_species = str(manifest.get("species") or "unknown").lower()
    if species == "auto":
        species = known_species
    if known_species not in ("unknown", "auto", "", species):
        raise ValueError(
            f"Conflicting species: capture metadata says {known_species}, requested {species}."
        )
    output = pd.DataFrame(
        {
            "label": "",
            "score": np.nan,
            "best_label": "",
            "passing_labels": "",
            "status": "out_of_scope",
        },
        index=pd.Index(cells.barcode, name="barcode"),
    )
    reference = (
        DEFAULT_MODEL if requested == "auto" and species == "human" else requested
    )
    reference_name = Path(reference).name
    if reference_name in HUMAN_MODELS and species != "human":
        raise ValueError(
            f"{reference_name} is a human CellTypist model; capture species is {species}."
        )
    if scope == "auto" and reference_name not in IMMUNE_MODELS and requested != "auto":
        raise ValueError(
            "Specify --scope all (tissue-matched capture) or --scope immune for this model."
        )
    effective_scope = "immune" if scope == "auto" else scope
    meta = {
        "method": "CellTypist",
        "reference": reference_name,
        "species": species,
        "scope": effective_scope,
        "scope_requested": scope,
        "sample": manifest.get("sample"),
        "threshold": threshold,
        "mode": "prob match",
        "majority_voting": False,
        "score_definition": "Maximum one-vs-rest sigmoid score; exactly one class must exceed the threshold for a call.",
        "normalization": "log1p(10000 * raw gene UMI / total RNA counts per cell)",
        "scope_basis": "Reviewed intrinsic broad_label immune candidates"
        if effective_scope == "immune"
        else "All retained cells by explicit request",
    }
    eligible = (
        immune_candidates(cells["broad_label"])
        if effective_scope == "immune"
        else pd.Series(True, index=cells.index)
    )
    selected = pd.Index(cells.loc[eligible, "barcode"], name="barcode")
    if requested == "auto" and species != "human":
        output["status"] = "unsupported"
        meta.update(
            reference=None,
            scope="none",
            reason="No default CellTypist reference for this species and tissue.",
        )
    elif selected.empty:
        meta["reason"] = "No retained cells met the model's requested population scope."
    else:
        from anndata import AnnData
        import celltypist

        path, provenance = model_file(reference, species)
        model = celltypist.models.Model.load(str(path.resolve()))
        counts, genes = read_rna(manifest["h5"], selected)
        model_features = pd.Index(model.classifier.features)
        shared = genes.intersection(model_features)
        min_shared = min(
            len(model_features), max(20, int(np.ceil(0.01 * len(model_features))))
        )
        meta.update(
            provenance,
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            versions={
                p: version(p)
                for p in ("celltypist", "scikit-learn", "scanpy", "anndata")
            },
            n_input_genes=len(genes),
            n_model_genes=len(model_features),
            n_shared_genes=len(shared),
            minimum_shared_genes=min_shared,
        )
        if len(shared) < min_shared:
            output.loc[selected, "status"] = "incompatible_features"
            meta[
                "reason"
            ] = "Insufficient model gene-symbol overlap; verify species and gene identifiers."
        else:
            totals = np.asarray(counts.sum(axis=1)).ravel()
            informative = (totals > 0) & (
                np.asarray(counts[:, genes.isin(shared)].sum(axis=1)).ravel() > 0
            )
            output.loc[selected[~informative], "status"] = "unscorable"
            usable = np.flatnonzero(informative)
            for start in range(0, len(usable), 512):
                idx = usable[start : start + 512]
                block = (
                    counts[idx]
                    .astype(np.float32)
                    .multiply((10000 / totals[idx])[:, None])
                    .tocsr()
                )
                np.log1p(block.data, out=block.data)
                a = AnnData(
                    block,
                    obs=pd.DataFrame(index=selected[idx]),
                    var=pd.DataFrame(index=genes),
                )
                pred = celltypist.annotate(
                    a,
                    model=model,
                    majority_voting=False,
                    mode="prob match",
                    p_thres=threshold,
                )
                calls = summarize_probabilities(pred.probability_matrix, threshold)
                output.loc[calls.index, calls.columns] = calls
    meta.update(
        n_retained=len(cells),
        n_evaluated=int(
            output.status.isin(["called", "ambiguous", "unassigned"]).sum()
        ),
        status_counts={s: int(n) for s, n in output.status.value_counts().items()},
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    output.to_csv(
        out_dir / "predictions.tsv",
        sep="\t",
        columns=["label", "score", "status", "best_label", "passing_labels"],
    )
    (out_dir / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--species", default="auto")
    parser.add_argument(
        "--model",
        default="auto",
        help="Official model name or explicitly trusted local pickle path.",
    )
    parser.add_argument(
        "--scope",
        choices=("auto", "immune", "all"),
        default="auto",
        help="Use all only when the selected reference covers the input population.",
    )
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.threshold < 1:
        parser.error("--threshold must be between zero and one")
    run(
        args.results,
        args.species.lower(),
        args.model,
        args.scope,
        args.out,
        args.threshold,
    )
