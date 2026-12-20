from __future__ import annotations

import os
import time
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
SCRATCH = ROOT / "work" / "ra_builtin_control_chunks"
SCRATCH.mkdir(parents=True, exist_ok=True)

CHUNK_SIZE = 40
MAX_WORKERS = 12
CONDITIONS = {
    "blood_cd14_monocyte": "UBERON:0000178_CL:0001054",
    "blood_inflammatory_macrophage": "UBERON:0000178_CL:0000863",
    "synovial_cell": "UBERON:0002018_CL:0000214",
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
    if enabled and server:
        if "://" not in server:
            server = f"http://{server}"
        for name in (
            "HTTP_PROXY",
            "HTTPS_PROXY",
            "http_proxy",
            "https_proxy",
            "GRPC_PROXY",
            "grpc_proxy",
        ):
            os.environ[name] = server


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
    variant_strings = (
        "chr"
        + variants["chromosome"].astype(str)
        + ":"
        + variants["position"].astype(str)
        + ":"
        + variants["ref"].astype(str)
        + ">"
        + variants["alt"].astype(str)
    ).tolist()
    scorer = variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"]
    model = dna_client.create(key, timeout=120)
    chunks = []
    for condition_name, curie in CONDITIONS.items():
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
            for attempt in range(5):
                try:
                    scores = model.score_variants(
                        intervals=intervals,
                        variants=parsed,
                        conditions=[curie] * len(parsed),
                        variant_scorers=[scorer],
                        progress_bar=False,
                        max_workers=MAX_WORKERS,
                    )
                    tidy = variant_scorers.tidy_scores(
                        scores, filter_protein_coding=True
                    )
                    break
                except Exception:
                    if attempt == 4:
                        raise
                    time.sleep(10 * (2**attempt))
                    model = dna_client.create(key, timeout=120)
            tidy["control_condition"] = condition_name
            tidy["condition_curie"] = curie
            for column in tidy.select_dtypes(include=["object", "str"]).columns:
                tidy[column] = tidy[column].map(
                    lambda value: value if pd.isna(value) else str(value)
                )
            tidy.to_parquet(chunk_path, index=False)
            chunks.append(tidy)
            print(
                f"{condition_name}: {offset + len(chunk_strings)}/{len(variant_strings)} "
                f"in {time.time() - started:.1f}s",
                flush=True,
            )
    output = pd.concat(chunks, ignore_index=True)
    output.to_parquet(
        TABLE / "ra_alphagenome_builtin_control_scores.parquet", index=False
    )
    summary = (
        output.groupby(["control_condition", "biosample_curie"], as_index=False)
        .agg(
            rows=("raw_score", "size"),
            variants=("variant_id", "nunique"),
            genes=("gene_id", "nunique"),
        )
    )
    summary.to_csv(TABLE / "ra_alphagenome_builtin_control_summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
