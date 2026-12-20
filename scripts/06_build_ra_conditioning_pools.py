from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import vstack


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "E-MTAB-8322"
OUT = ROOT / "data" / "processed" / "ra_conditioning"
TABLE = ROOT / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)

STATE_ORDER = ["active", "refractory", "remission", "healthy"]
CELLS_PER_POOL = 256
SEED = 20261129


def load_cells(payload: tuple[str, str, int, int]) -> tuple[str, str, object, list[str], list[str]]:
    prefix, state, n_take, seed = payload
    matrix = mmread(RAW / f"{prefix}.matrix.mtx").tocsr()
    genes = pd.read_csv(
        RAW / f"{prefix}.genes.tsv",
        sep="\t",
        header=None,
        names=["gene_id", "gene_symbol"],
    )
    barcodes = pd.read_csv(RAW / f"{prefix}.barcodes.tsv", header=None)[0].astype(str)
    if matrix.shape[0] != len(genes) or matrix.shape[1] != len(barcodes):
        raise RuntimeError(f"{prefix}: dimension mismatch")
    rng = np.random.default_rng(seed)
    selected = np.sort(rng.choice(matrix.shape[1], size=n_take, replace=False))
    values = matrix[:, selected].transpose().tocsr().astype(np.float32)
    obs_names = [f"{state}|{prefix}|{barcodes.iloc[i]}" for i in selected]
    gene_ids = genes["gene_id"].astype(str).str.split(".").str[0].tolist()
    return state, prefix, values, obs_names, gene_ids


def main() -> None:
    qc = pd.read_csv(TABLE / "etab8322_sample_qc_with_state.csv")
    qc = qc[qc["state"].isin(STATE_ORDER)]
    payloads = []
    allocations = []
    for state in STATE_ORDER:
        samples = qc[qc["state"].eq(state)].sort_values("sample_key")
        prefixes = samples["matrix_prefix"].astype(str).tolist()
        n_samples = len(prefixes)
        base, remainder = divmod(CELLS_PER_POOL, n_samples)
        for index, prefix in enumerate(prefixes):
            n_take = base + int(index < remainder)
            payloads.append((prefix, state, n_take, SEED + index))
            allocations.append(
                {"state": state, "matrix_prefix": prefix, "requested_cells": n_take}
            )

    workers = max(1, min(12, os.cpu_count() or 4))
    print(f"Loading {len(payloads)} RA macrophage samples with {workers} processes", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(load_cells, payloads))

    reference_genes = None
    summaries = []
    for state in STATE_ORDER:
        state_rows = [row for row in results if row[0] == state]
        matrices = [row[2] for row in state_rows]
        obs_names = [name for row in state_rows for name in row[3]]
        genes = state_rows[0][4]
        if reference_genes is None:
            reference_genes = genes
        if genes != reference_genes:
            raise RuntimeError("Gene annotation mismatch across conditioning samples.")
        matrix = vstack(matrices, format="csr")
        obs = pd.DataFrame(
            {
                "sample_key": [
                    row[1] for row in state_rows for _ in row[3]
                ],
                "state": state,
            },
            index=obs_names,
        )
        var = pd.DataFrame(index=pd.Index(genes, name="gene_id"))
        adata = ad.AnnData(X=matrix, obs=obs, var=var)
        adata.obs_names_make_unique()
        adata.var_names_make_unique()
        adata.write_h5ad(OUT / f"{state}_synovial_macrophage_256cells.h5ad", compression="gzip")
        total_umi = np.asarray(matrix.sum(axis=1)).ravel()
        summaries.append(
            {
                "state": state,
                "cells": adata.n_obs,
                "genes": adata.n_vars,
                "samples": obs["sample_key"].nunique(),
                "median_umi": float(np.median(total_umi)),
                "min_umi": int(total_umi.min()),
                "max_umi": int(total_umi.max()),
            }
        )
        print(f"Wrote {state}: {adata.n_obs} cells, {obs['sample_key'].nunique()} samples", flush=True)

    pd.DataFrame(summaries).to_csv(TABLE / "ra_conditioning_pool_summary.csv", index=False)
    pd.DataFrame(allocations).to_csv(TABLE / "ra_conditioning_cell_allocations.csv", index=False)


if __name__ == "__main__":
    main()
