"""Convert raw single-cell RNA counts to per-capture sparse 10x-format inputs."""

from pathlib import Path
import gzip
import csv
import re
import subprocess
import tempfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

HERE = Path(__file__).resolve().parent


def validate_counts(x):
    x = sparse.csc_matrix(x)
    if x.ndim != 2 or min(x.shape) < 1:
        raise ValueError("Empty count matrix.")
    if (
        not np.isfinite(x.data).all()
        or (x.data < 0).any()
        or not np.all(x.data == np.floor(x.data))
    ):
        raise ValueError(
            "Expected nonnegative integer molecule/read counts. Supply the raw counts layer; log-normalized or scaled expression cannot reproduce raw-count QC."
        )
    x.sum_duplicates()
    x.eliminate_zeros()
    if (x.data > np.iinfo(np.int32).max).any():
        raise ValueError("Count values exceed the supported integer range.")
    return x.astype(np.int32)


def write_h5(path, x, ids, genes, barcodes, genomes=None):
    if pd.Index(barcodes).has_duplicates or len(barcodes) != x.shape[1]:
        raise ValueError("Barcodes must be unique within a capture.")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with h5py.File(tmp, "w") as h:
        m = h.create_group("matrix")
        for key, val in (
            ("data", x.data),
            ("indices", x.indices),
            ("indptr", x.indptr),
            ("shape", x.shape),
        ):
            m.create_dataset(key, data=val, compression="gzip")
        utf8 = h5py.string_dtype("utf-8")
        m.create_dataset("barcodes", data=list(barcodes), dtype=utf8)
        f = m.create_group("features")
        for key, val in (
            ("name", genes),
            ("id", ids),
            ("feature_type", ["Gene Expression"] * len(ids)),
        ):
            f.create_dataset(key, data=list(val), dtype=utf8)
        if genomes is not None:
            f.create_dataset("genome", data=list(genomes), dtype=utf8)
    tmp.replace(path)


def mex_file(folder, stems):
    for stem in stems:
        for suffix in ("", ".gz"):
            path = folder / (stem + suffix)
            if path.is_file():
                return path
    raise ValueError(f"Cannot find {', '.join(stems)} in {folder}.")


def load_mex(folder):
    ft = pd.read_csv(
        mex_file(folder, ["features.tsv", "genes.tsv"]),
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
    )
    bar = pd.read_csv(
        mex_file(folder, ["barcodes.tsv"]),
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
    )[0]
    file = mex_file(folder, ["matrix.mtx"])
    with (gzip.open if file.suffix == ".gz" else open)(file, "rb") as f:
        x = sparse.csr_matrix(mmread(f))
    if x.shape != (len(ft), len(bar)):
        raise ValueError("Matrix dimensions disagree with feature and barcode lists.")
    rna = (
        (ft[2] == "Gene Expression").to_numpy()
        if ft.shape[1] >= 3
        else np.ones(len(ft), bool)
    )
    if not rna.any():
        raise ValueError("No RNA features found in this MEX directory.")
    ft = ft.loc[rna].reset_index(drop=True)
    md_file = next(
        (
            f
            for f in (folder / "cell_metadata.tsv.gz", folder / "cell_metadata.tsv")
            if f.exists()
        ),
        None,
    )
    obs = pd.DataFrame(index=pd.Index(bar, name="barcode"))
    if md_file:
        meta = pd.read_csv(md_file, sep="\t", dtype=str, keep_default_na=False)
        if "barcode" not in meta or meta.barcode.tolist() != list(bar):
            raise ValueError(
                "MEX cell metadata barcode order does not match barcodes.tsv."
            )
        obs = meta.set_index("barcode")
    return (
        validate_counts(x[rna]),
        ft[0].tolist(),
        ft[min(1, ft.shape[1] - 1)].tolist(),
        obs,
    )


def load_anndata(path, layer, symbol_field, barcode_field):
    import anndata as ad

    ann = ad.read_h5ad(path, backed="r")
    try:
        if layer in (None, "auto"):
            if "counts" not in ann.layers:
                raise ValueError(
                    "Choose the documented raw RNA counts using --layer X, --layer raw.X or a named --layer. No layer named counts was found."
                )
            layer = "counts"
        if layer == "raw.X":
            if ann.raw is None:
                raise ValueError("No raw.X in this h5ad.")
            value, var = ann.raw.X, ann.raw.var
        elif layer == "X":
            value, var = ann.X, ann.var
        else:
            if layer not in ann.layers:
                raise ValueError(f"Missing RNA layer {layer!r}.")
            value, var = ann.layers[layer], ann.var
        if symbol_field and symbol_field not in var:
            raise ValueError(f"Missing gene symbol field {symbol_field!r}.")
        symbol_field = symbol_field or next(
            (
                k
                for k in ("gene_symbols", "gene_symbol", "gene_name", "feature_name")
                if k in var
            ),
            None,
        )
        ids = var["gene_ids"] if "gene_ids" in var else var.index
        genes = var[symbol_field] if symbol_field else var.index
        if pd.isna(genes).any() or pd.isna(ids).any():
            raise ValueError("Missing gene identifiers or gene symbols.")
        feat = next((k for k in ("feature_types", "feature_type") if k in var), None)
        mask = (
            (var[feat].astype(str) == "Gene Expression").to_numpy()
            if feat
            else np.ones(len(var), bool)
        )
        if not mask.any():
            raise ValueError("No Gene Expression features.")
        if not sparse.issparse(value):
            if hasattr(value, "to_memory"):
                value = value.to_memory()
            else:
                value = sparse.vstack(
                    [
                        sparse.csr_matrix(value[i : i + 512])
                        for i in range(0, value.shape[0], 512)
                    ],
                    format="csr",
                )
        obs = ann.obs.copy()
        if barcode_field:
            if barcode_field not in obs:
                raise ValueError(f"Missing barcode field {barcode_field!r}.")
            if obs[barcode_field].isna().any():
                raise ValueError("Missing original barcode.")
            obs.index = obs[barcode_field].astype(str)
        value = sparse.csr_matrix(value)
        return (
            validate_counts(value[:, mask].T),
            np.asarray(ids, dtype=str)[mask],
            np.asarray(genes, dtype=str)[mask],
            obs,
        )
    finally:
        ann.file.close()


def load_delimited(path):
    """Genes in rows, cell IDs across columns; accumulate sparse blocks."""
    sep = "," if ".csv" in path.name.lower() else "\t"
    with (gzip.open if path.suffix.lower() == ".gz" else open)(path, "rt") as f:
        header = next(csv.reader(f, delimiter=sep))
    cells = pd.Index(header[1:])
    if not len(cells) or (cells == "").any() or cells.has_duplicates:
        raise ValueError(
            "A delimited matrix needs a feature ID column followed by unique cell columns."
        )
    values = []
    genes = []
    for frame in pd.read_csv(
        path, sep=sep, index_col=0, chunksize=256, keep_default_na=False
    ):
        try:
            block = sparse.csr_matrix(frame.to_numpy(dtype=float))
        except ValueError as exc:
            raise ValueError(
                "Expected gene-by-cell raw counts; put annotations in a separate metadata file."
            ) from exc
        values.append(block)
        genes.extend(frame.index.astype(str).tolist())
    if not values:
        raise ValueError("Empty expression matrix.")
    return (
        validate_counts(sparse.vstack(values, format="csc")),
        genes,
        genes,
        pd.DataFrame(index=cells),
    )


def identify_kind(source):
    if source.suffix.lower() not in (".h5", ".hdf5") or not source.is_file():
        return "counts"
    with h5py.File(source, "r") as f:
        if (
            "droplet_latents" in f or "global_latents" in f
        ) and "filtered" in source.name.lower():
            return "cellbender"
        version = str(f.attrs.get("software_version", "")).lower()
        if "filtered" in source.name.lower() and "cellranger" in version:
            return "cellranger"
    return "counts"


def from_source(args, dest):
    source = args.input.resolve()
    if not source.exists():
        raise ValueError(f"Missing input {source}")
    ext = source.suffix.lower()
    genomes = None
    if ext in (".h5", ".hdf5") and source.is_file():
        if source.name.casefold().startswith(("raw_", "raw-", "raw.")):
            raise ValueError(
                "Supply the called-barcode H5, not the unfiltered droplet matrix."
            )
        with h5py.File(source, "r") as f:
            if "matrix/barcodes" not in f:
                if args.capture_field or args.cell_metadata:
                    raise ValueError("For legacy 10x H5 use one file per capture.")
                return [(args.sample, source)]
            m = f["matrix"]
            bar = m["barcodes"].asstr()[:]
            if not args.cell_metadata:
                if args.capture_field or args.barcode_field:
                    raise ValueError(
                        "A pooled 10x H5 needs --cell-metadata and a capture column."
                    )
                suffixes = {
                    g.group(1)
                    for b in bar
                    if (g := re.fullmatch(r"[ACGTN]{12,32}-(\d+)", b))
                }
                if len(suffixes) > 1:
                    raise ValueError(
                        "Multiple 10x GEM group suffixes. Supply a barcode-keyed --cell-metadata TSV with a documented --capture-field, or original per-capture inputs."
                    )
                return [(args.sample, source)]
            if args.barcode_field:
                raise ValueError(
                    "Use the 10x barcode as the external metadata join key."
                )
            feat = m["features"]
            keep = feat["feature_type"].asstr()[:] == "Gene Expression"
            if not keep.any():
                raise ValueError("No Gene Expression features.")
            x = sparse.csc_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
            )
            x = validate_counts(x[keep])
            ids = feat["id"].asstr()[:][keep]
            genes = feat["name"].asstr()[:][keep]
            if "genome" in feat:
                genomes = feat["genome"].asstr()[:][keep]
            obs = pd.DataFrame(index=bar)
    elif ext == ".h5ad":
        x, ids, genes, obs = load_anndata(
            source, args.layer, args.gene_symbol_field, args.barcode_field
        )
    elif source.is_dir():
        x, ids, genes, obs = load_mex(source)
    elif source.name.lower().endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz")):
        x, ids, genes, obs = load_delimited(source)
    elif ext == ".rds":
        with tempfile.TemporaryDirectory(dir=dest) as tmp:
            cmd = [
                "Rscript",
                str(HERE / "cluster/export_expression_rds.R"),
                "--input",
                str(source),
                "--out",
                tmp,
            ]
            for flag, val in [
                ("--assay", args.rds_assay),
                ("--capture-field", args.capture_field),
                ("--feature-name", args.gene_symbol_field),
            ]:
                if val:
                    cmd.extend([flag, val])
            subprocess.run(cmd, check=True)
            x, ids, genes, obs = load_mex(Path(tmp))
        if args.barcode_field:
            raise ValueError("The RDS export uses the raw assay's cell names.")
    else:
        raise ValueError(
            "Supply a 10x H5, a Matrix Market directory, an AnnData H5AD or a Seurat/SingleCellExperiment RDS."
        )
    if getattr(args, "cell_metadata", None):
        meta = pd.read_csv(
            args.cell_metadata, sep="\t", dtype=str, keep_default_na=False
        )
        if (
            "barcode" not in meta
            or meta.barcode.duplicated().any()
            or obs.index.has_duplicates
        ):
            raise ValueError(
                "External metadata requires unique barcode identifiers in both files."
            )
        meta = meta.set_index("barcode")
        if not obs.index.isin(meta.index).all():
            raise ValueError("Missing barcodes in external metadata.")
        overlap = set(obs.columns) & set(meta.columns)
        for col in overlap:
            if not np.array_equal(
                obs[col].astype(str).values, meta.loc[obs.index, col].astype(str).values
            ):
                raise ValueError(
                    f"Conflicting embedded and external metadata for {col!r}."
                )
        obs = obs.join(meta.drop(columns=list(overlap)), how="left")
    capture_field = (
        "capture" if ext == ".rds" and args.capture_field else args.capture_field
    )
    if not capture_field:
        capture_field = next(
            (k for k in ("capture_id", "library_id") if k in obs), None
        )
    if capture_field:
        if capture_field not in obs:
            raise ValueError(f"Missing capture metadata {capture_field!r}.")
        if obs[capture_field].isna().any():
            raise ValueError("Capture identifiers contain missing values.")
        labels = obs[capture_field].astype(str).to_numpy()
    else:
        labels = np.full(x.shape[1], args.sample, dtype=object)
    if any(not str(v).strip() for v in labels) or any(
        not str(v).strip() for v in obs.index
    ):
        raise ValueError("Blank capture or barcode.")
    outputs = []
    for i, name in enumerate(pd.unique(labels), 1):
        selected = np.flatnonzero(labels == name)
        out = dest / f"capture_{i:03d}" / "called_rna_counts.h5"
        write_h5(
            out,
            x[:, selected],
            ids,
            genes,
            obs.index[selected].astype(str),
            genomes=genomes,
        )
        outputs.append((str(name), out))
    return outputs
