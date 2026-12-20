from __future__ import annotations

import json
import gzip
import re
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLE = ROOT / "results" / "tables"
RAW.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)

BIOSTUDIES_WORKERS = 24
NCBI_WORKERS = 4
PRINT_LOCK = threading.Lock()


def parse_ncbi_size(value: str) -> int | None:
    match = re.fullmatch(r"\s*([0-9.]+)\s*([KMGT]?)\s*", value, re.I)
    if not match:
        return None
    number = float(match.group(1))
    unit = match.group(2).upper()
    powers = {"": 0, "K": 1, "M": 2, "G": 3, "T": 4}
    return int(number * (1024 ** powers[unit]))


def ncbi_suppl_files(accession: str) -> dict[str, tuple[str, int | None]]:
    prefix = accession[:-3] if len(accession) > 3 else accession
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}nnn/{accession}/suppl/"
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    result: dict[str, tuple[str, int | None]] = {}
    for line in response.text.splitlines():
        match = re.search(
            r'href="([^"]+)">[^<]+</a>\s+[0-9-]+\s+[0-9:]+\s+([0-9.]+[KMGT]?)',
            line,
            re.I,
        )
        if match:
            name, human_size = match.groups()
            result[name] = (url + name, parse_ncbi_size(human_size))
    return result


def biostudies_files(accession: str) -> list[dict[str, Any]]:
    response = requests.get(
        f"https://www.ebi.ac.uk/biostudies/api/v1/files/{accession}",
        params={"start": 0, "length": 100},
        timeout=60,
    )
    response.raise_for_status()
    payload = response.json()
    total = int(payload.get("recordsFiltered") or 0)
    rows = payload.get("data", [])
    if len(rows) != total:
        raise RuntimeError(f"{accession}: expected {total} files, received {len(rows)}")
    return rows


def build_manifest() -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []

    for accession in ("E-MTAB-8322", "E-MTAB-8873", "E-MTAB-8316", "E-MTAB-6141"):
        for item in biostudies_files(accession):
            path = item["path"]
            size = int(item.get("Size") or 0)
            if accession == "E-MTAB-8322" and path == "Merged.matrix.csv":
                continue
            targets.append(
                {
                    "source": accession,
                    "category": "synovial_macrophage_or_metadata",
                    "name": path,
                    "url": f"https://www.ebi.ac.uk/biostudies/files/{accession}/{path}",
                    "dest": RAW / accession / path,
                    "expected_size": size,
                }
            )

    gse243917 = ncbi_suppl_files("GSE243917")
    selected_243917 = [
        "GSE243917_myeloid_RNA_processed.h5ad.gz",
        "GSE243917_B_RNA_processed.h5ad.gz",
        "GSE243917_T_RNA_processed.h5ad.gz",
        "GSE243917_endothelial_RNA_processed.h5ad.gz",
        "GSE243917_fibroblast_RNA_processed.h5ad.gz",
    ]
    for name in selected_243917:
        url, size = gse243917[name]
        targets.append(
            {
                "source": "GSE243917",
                "category": "synovial_multimodal",
                "name": name,
                "url": url,
                "dest": RAW / "GSE243917" / name,
                "expected_size": size,
            }
        )

    gse134420 = ncbi_suppl_files("GSE134420")
    for name in ("GSE134420_RAW.tar", "filelist.txt"):
        url, size = gse134420[name]
        targets.append(
            {
                "source": "GSE134420",
                "category": "resident_macrophage_validation",
                "name": name,
                "url": url,
                "dest": RAW / "GSE134420" / name,
                "expected_size": size,
            }
        )

    gse327124 = ncbi_suppl_files("GSE327124")
    for name, (url, size) in gse327124.items():
        if not name.endswith(".txt.gz"):
            continue
        targets.append(
            {
                "source": "GSE327124",
                "category": "myeloid_crispr",
                "name": name,
                "url": url,
                "dest": RAW / "GSE327124" / name,
                "expected_size": size,
            }
        )
    return targets


def download_one(item: dict[str, Any]) -> dict[str, Any]:
    dest = Path(item["dest"])
    expected = item.get("expected_size")
    if dest.exists() and (not expected or dest.stat().st_size == expected):
        return {**{k: v for k, v in item.items() if k != "dest"}, "status": "cached", "bytes": dest.stat().st_size}

    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    started = time.time()
    written = 0
    try:
        for attempt in range(5):
            try:
                with requests.get(
                    item["url"],
                    stream=True,
                    timeout=(30, 600),
                    headers={"User-Agent": "Codex-RA-analysis/1.0"},
                ) as response:
                    response.raise_for_status()
                    with part.open("wb") as handle:
                        for chunk in response.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                handle.write(chunk)
                                written += len(chunk)
                break
            except requests.RequestException:
                if attempt == 4:
                    raise
                time.sleep(2**attempt)
        if expected:
            tolerance = max(131_072, int(expected * 0.05)) if item["source"].startswith("GSE") else 0
            if abs(written - expected) > tolerance:
                raise RuntimeError(
                    f"size mismatch: expected about {expected}, got {written}, tolerance {tolerance}"
                )
        if dest.suffix == ".gz" or dest.name.endswith(".txt.gz"):
            with gzip.open(part, "rb") as handle:
                while handle.read(1024 * 1024):
                    pass
        if dest.suffix == ".tar":
            with tarfile.open(part, "r:*") as archive:
                archive.getnames()
        part.replace(dest)
        elapsed = max(time.time() - started, 0.001)
        with PRINT_LOCK:
            print(
                f"DOWNLOADED {item['source']}/{item['name']} "
                f"{written / 1024 / 1024:.1f} MB in {elapsed:.1f}s",
                flush=True,
            )
        return {
            **{k: v for k, v in item.items() if k != "dest"},
            "status": "downloaded",
            "bytes": written,
            "seconds": round(elapsed, 2),
        }
    except Exception as exc:
        if part.exists():
            part.unlink()
        with PRINT_LOCK:
            print(f"FAILED {item['source']}/{item['name']}: {exc}", flush=True)
        return {
            **{k: v for k, v in item.items() if k != "dest"},
            "status": "failed",
            "bytes": written,
            "error": str(exc),
        }


def main() -> None:
    targets = build_manifest()
    total_expected = sum(int(x.get("expected_size") or 0) for x in targets)
    print(
        f"Selected {len(targets)} files, expected {total_expected / 1024 / 1024:.1f} MB; "
        f"BioStudies workers={BIOSTUDIES_WORKERS}, NCBI workers={NCBI_WORKERS}",
        flush=True,
    )
    started = time.time()
    rows: list[dict[str, Any]] = []
    groups = [
        ([x for x in targets if x["source"].startswith("E-MTAB-")], BIOSTUDIES_WORKERS),
        ([x for x in targets if x["source"].startswith("GSE")], NCBI_WORKERS),
    ]
    completed = 0
    for group, workers in groups:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(download_one, item): item for item in group}
            for future in as_completed(futures):
                rows.append(future.result())
                completed += 1
                if completed % 10 == 0 or completed == len(targets):
                    done = sum(int(row.get("bytes") or 0) for row in rows)
                    print(
                        f"Progress {completed}/{len(targets)}; "
                        f"{done / 1024 / 1024:.1f} MB processed",
                        flush=True,
                    )

    manifest = pd.DataFrame(rows).sort_values(["source", "name"])
    manifest.to_csv(TABLE / "selected_public_download_manifest.csv", index=False)
    summary = {
        "files": len(rows),
        "downloaded": int((manifest["status"] == "downloaded").sum()),
        "cached": int((manifest["status"] == "cached").sum()),
        "failed": int((manifest["status"] == "failed").sum()),
        "bytes": int(manifest["bytes"].fillna(0).sum()),
        "elapsed_seconds": round(time.time() - started, 2),
    }
    (TABLE / "selected_public_download_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)
    if summary["failed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
