from __future__ import annotations

import os
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed" / "ra_macrophage"
TABLE = ROOT / "results" / "tables"
PROCESSED.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)


def normalize_sample_prefix(value: str) -> str:
    value = value.upper()
    match = re.search(r"(SA\d+P?|HC\d+)", value)
    return match.group(1) if match else value


def aggregate_etab_sample(matrix_path: str) -> dict[str, object]:
    path = Path(matrix_path)
    prefix = path.name.removesuffix(".matrix.mtx")
    source = normalize_sample_prefix(prefix)
    gene_path = path.with_name(f"{prefix}.genes.tsv")
    barcode_path = path.with_name(f"{prefix}.barcodes.tsv")
    matrix = mmread(path).tocsr()
    genes = pd.read_csv(gene_path, sep="\t", header=None, names=["gene_id", "gene_symbol"])
    barcodes = pd.read_csv(barcode_path, header=None)
    if matrix.shape[0] != len(genes):
        raise RuntimeError(f"{prefix}: matrix rows {matrix.shape[0]} != genes {len(genes)}")
    if matrix.shape[1] != len(barcodes):
        raise RuntimeError(f"{prefix}: matrix cols {matrix.shape[1]} != barcodes {len(barcodes)}")
    counts = np.asarray(matrix.sum(axis=1)).ravel().astype(np.int64)
    return {
        "sample_key": source,
        "matrix_prefix": prefix,
        "genes": genes,
        "counts": counts,
        "cells": matrix.shape[1],
        "nonzero_entries": int(matrix.nnz),
        "total_umi": int(counts.sum()),
    }


def build_etab8322() -> None:
    sdrf = pd.read_csv(RAW / "E-MTAB-8322" / "E-MTAB-8322.sdrf.txt", sep="\t", low_memory=False)
    metadata_cols = [
        "Source Name",
        "Characteristics[disease]",
        "Characteristics[response to treatment]",
        "Characteristics[disease staging]",
        "Characteristics[individual]",
        "Characteristics[sex]",
        "Characteristics[age]",
    ]
    metadata = sdrf[metadata_cols].drop_duplicates().copy()
    metadata["sample_key"] = metadata["Source Name"].map(normalize_sample_prefix)
    if metadata["sample_key"].duplicated().any():
        raise RuntimeError("Non-unique sample keys in E-MTAB-8322 metadata.")

    matrices = sorted((RAW / "E-MTAB-8322").glob("*.matrix.mtx"))
    workers = max(1, min(12, os.cpu_count() or 4))
    print(f"Aggregating {len(matrices)} E-MTAB-8322 matrices with {workers} processes", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(aggregate_etab_sample, [str(p) for p in matrices]))

    results = sorted(results, key=lambda x: str(x["sample_key"]))
    genes = results[0]["genes"].copy()
    for result in results[1:]:
        if not genes[["gene_id", "gene_symbol"]].equals(result["genes"][["gene_id", "gene_symbol"]]):
            raise RuntimeError("Gene annotation differs between E-MTAB-8322 matrices.")

    count_matrix = np.column_stack([result["counts"] for result in results])
    sample_keys = [str(result["sample_key"]) for result in results]
    counts_df = pd.DataFrame(count_matrix, columns=sample_keys)
    counts_df.insert(0, "gene_symbol", genes["gene_symbol"].values)
    counts_df.insert(0, "gene_id", genes["gene_id"].str.split(".").str[0].values)

    library_sizes = count_matrix.sum(axis=0)
    cpm = np.divide(
        count_matrix * 1_000_000,
        library_sizes,
        out=np.zeros_like(count_matrix, dtype=float),
        where=library_sizes > 0,
    )
    log2_cpm = np.log2(cpm + 1)
    log2_df = pd.DataFrame(log2_cpm, columns=sample_keys)
    log2_df.insert(0, "gene_symbol", genes["gene_symbol"].values)
    log2_df.insert(0, "gene_id", genes["gene_id"].str.split(".").str[0].values)

    sample_qc = pd.DataFrame(
        {
            "sample_key": sample_keys,
            "matrix_prefix": [result["matrix_prefix"] for result in results],
            "cells": [result["cells"] for result in results],
            "nonzero_entries": [result["nonzero_entries"] for result in results],
            "total_umi": [result["total_umi"] for result in results],
        }
    ).merge(metadata, on="sample_key", how="left", validate="one_to_one")

    counts_df.to_parquet(PROCESSED / "etab8322_sample_pseudobulk_counts.parquet", index=False)
    log2_df.to_parquet(PROCESSED / "etab8322_sample_pseudobulk_log2cpm.parquet", index=False)
    sample_qc.to_csv(TABLE / "etab8322_sample_qc.csv", index=False)

    obs = sample_qc.set_index("sample_key")
    var = genes.rename(columns={"gene_id": "gene_id_full", "gene_symbol": "gene_symbol"}).copy()
    var.index = var["gene_id_full"].str.split(".").str[0].astype(str)
    adata = ad.AnnData(X=count_matrix.T.astype(np.float32), obs=obs, var=var)
    adata.write_h5ad(PROCESSED / "etab8322_sample_pseudobulk.h5ad", compression="gzip")
    print(sample_qc.to_string(index=False).encode("ascii", "replace").decode(), flush=True)


def build_gse243917() -> None:
    path = RAW / "GSE243917" / "GSE243917_myeloid_RNA_processed.h5ad"
    adata = ad.read_h5ad(path, backed="r")
    obs = adata.obs[["donor", "ct_subtype", "n_genes", "total_counts", "percent_mito"]].copy()
    obs["ct_subtype"] = obs["ct_subtype"].astype(str)
    # The processed matrix is library-size normalized and log1p transformed.
    # Mean expression is therefore the appropriate pseudobulk summary.
    sums: dict[tuple[str, str], np.ndarray] = {}
    counts: dict[tuple[str, str], int] = {}
    for (donor, subtype), cell_ids in obs.groupby(
        ["donor", "ct_subtype"], observed=True
    ).groups.items():
        indices = obs.index.get_indexer(cell_ids)
        block = adata[indices, :].to_memory().X
        block = block.toarray() if hasattr(block, "toarray") else np.asarray(block)
        key = (str(donor), str(subtype))
        sums[key] = block.mean(axis=0)
        counts[key] = len(subtype)
    matrix = pd.DataFrame(
        np.vstack(list(sums.values())),
        index=pd.MultiIndex.from_tuples(list(sums), names=["donor", "ct_subtype"]),
        columns=adata.var_names.astype(str),
    )
    matrix.to_parquet(PROCESSED / "gse243917_myeloid_state_mean_expression.parquet")
    state_qc = pd.DataFrame(
        [{"donor": k[0], "ct_subtype": k[1], "cells": v} for k, v in counts.items()]
    )
    state_qc.to_csv(TABLE / "gse243917_myeloid_state_qc.csv", index=False)

    markers = ["MERTK", "TREM2", "LYVE1", "SPP1", "CD68", "C1QA", "IL1B", "SELENOP", "FCN1"]
    present = [x for x in markers if x in matrix.columns]
    marker_summary = matrix[present].reset_index()
    marker_summary.to_csv(TABLE / "gse243917_state_marker_expression.csv", index=False)
    print(f"GSE243917: {len(matrix)} donor-state pools, {len(matrix.columns)} genes", flush=True)
    print(state_qc.to_string(index=False), flush=True)


def main() -> None:
    build_etab8322()
    build_gse243917()


if __name__ == "__main__":
    main()
