from __future__ import annotations

import os
import time
from pathlib import Path

import anndata as ad
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
SCRATCH = ROOT / "work" / "ra_alphagenome_chunks"
SCRATCH.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)

CHUNK_SIZE = 40
MAX_WORKERS = 12
CONDITIONS = {
    "ra_active_synovial_macrophage": PROCESSED
    / "ra_conditioning"
    / "active_synovial_macrophage_256cells.h5ad",
    "ra_refractory_synovial_macrophage": PROCESSED
    / "ra_conditioning"
    / "refractory_synovial_macrophage_256cells.h5ad",
    "ra_remission_synovial_macrophage": PROCESSED
    / "ra_conditioning"
    / "remission_synovial_macrophage_256cells.h5ad",
    "healthy_synovial_macrophage": PROCESSED
    / "ra_conditioning"
    / "healthy_synovial_macrophage_256cells.h5ad",
}


def configure_proxy() -> None:
    proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
    if proxy:
        return
    try:
        import winreg

        location = r"Software\Microsoft\Windows\CurrentVersion\Internet Settings"
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, location) as key:
            enabled, _ = winreg.QueryValueEx(key, "ProxyEnable")
            server, _ = winreg.QueryValueEx(key, "ProxyServer")
    except (FileNotFoundError, OSError):
        return
    if not enabled or not server:
        return
    if "=" in server:
        parts = dict(item.split("=", 1) for item in server.split(";") if "=" in item)
        server = parts.get("https") or parts.get("http") or ""
    if server and "://" not in server:
        server = f"http://{server}"
    if server:
        os.environ["HTTP_PROXY"] = server
        os.environ["HTTPS_PROXY"] = server
        os.environ["http_proxy"] = server
        os.environ["https_proxy"] = server
        os.environ["GRPC_PROXY"] = server
        os.environ["grpc_proxy"] = server


def main() -> None:
    configure_proxy()
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    key = (ROOT / "API.txt").read_text().strip()
    variants = (
        pd.read_parquet(
            PROCESSED / "open_targets_ra" / "ra_primary_noncoding_variants.parquet"
        )
        .drop_duplicates("variant_id")
        .sort_values(["chromosome", "position"])
        .reset_index(drop=True)
    )
    variants["canonical_variant"] = (
        "chr"
        + variants["chromosome"].astype(str)
        + ":"
        + variants["position"].astype(str)
        + ":"
        + variants["ref"].astype(str)
        + ">"
        + variants["alt"].astype(str)
    )
    variant_strings = variants["canonical_variant"].tolist()
    scorer = variant_scorers.RECOMMENDED_VARIANT_SCORERS[
        "SC_GENE_EXPRESSION_DENOISED"
    ]
    model = dna_client.create(key, timeout=120)

    chunks = []
    for condition_name, cells_path in CONDITIONS.items():
        cells = ad.read_h5ad(cells_path)
        condition_dir = SCRATCH / condition_name
        condition_dir.mkdir(parents=True, exist_ok=True)
        for offset in range(0, len(variant_strings), CHUNK_SIZE):
            chunk_strings = variant_strings[offset : offset + CHUNK_SIZE]
            chunk_path = condition_dir / (
                f"chunk_{offset:05d}_{offset + len(chunk_strings) - 1:05d}.parquet"
            )
            if chunk_path.exists():
                chunks.append(pd.read_parquet(chunk_path))
                print(f"{condition_name}: cached {chunk_path.name}", flush=True)
                continue

            parsed = [genome.Variant.from_str(value) for value in chunk_strings]
            intervals = [
                variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
                for variant in parsed
            ]
            started = time.time()
            last_error = None
            tidy = None
            for attempt in range(5):
                try:
                    scores = model.score_variants(
                        intervals=intervals,
                        variants=parsed,
                        cell_conditionings=[cells] * len(parsed),
                        cell_condition_names=[condition_name] * len(parsed),
                        variant_scorers=[scorer],
                        progress_bar=False,
                        max_workers=MAX_WORKERS,
                    )
                    tidy = variant_scorers.tidy_scores(
                        scores, filter_protein_coding=True
                    )
                    break
                except Exception as exc:
                    last_error = exc
                    if attempt == 4:
                        raise
                    wait = 10 * (2**attempt)
                    print(
                        f"{condition_name}: transient error {exc}; reconnect in {wait}s",
                        flush=True,
                    )
                    time.sleep(wait)
                    model = dna_client.create(key, timeout=120)
            if tidy is None:
                raise RuntimeError(f"Scoring failed: {last_error}")
            tidy["cell_condition"] = condition_name
            tidy["disease_state"] = condition_name.removesuffix(
                "_synovial_macrophage"
            ).removeprefix("ra_")
            for column in tidy.select_dtypes(include=["object", "str"]).columns:
                tidy[column] = tidy[column].map(
                    lambda value: value if pd.isna(value) else str(value)
                )
            tidy.to_parquet(chunk_path, index=False)
            chunks.append(tidy)
            print(
                f"{condition_name}: {offset + len(chunk_strings)}/{len(variant_strings)} "
                f"variants in {time.time() - started:.1f}s",
                flush=True,
            )

    all_scores = pd.concat(chunks, ignore_index=True)
    all_scores.to_parquet(
        TABLE / "ra_alphagenome_custom_condition_scores.parquet", index=False
    )
    summary = (
        all_scores.groupby(["cell_condition", "disease_state"], as_index=False)
        .agg(
            rows=("raw_score", "size"),
            variants=("variant_id", "nunique"),
            genes=("gene_id", "nunique"),
        )
    )
    summary.to_csv(TABLE / "ra_alphagenome_score_summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
