from __future__ import annotations

import os
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
SCRATCH = ROOT / "work" / "segmented_downloads"
SCRATCH.mkdir(parents=True, exist_ok=True)

FILES = {
    "GSE296117": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296117/suppl/GSE296117_RA_geo.rds",
    "GSE243917_ATAC": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243917/suppl/GSE243917_ATAC_ALL_CT_processed.h5ad.gz",
    "GTEX_V8_EQTL_EUR": "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_EUR.tar",
}
SEGMENT_SIZE = 32 * 1024 * 1024
WORKERS_PER_FILE = 6


def total_size(url: str) -> int:
    response = requests.get(
        url,
        headers={"Range": "bytes=0-0", "User-Agent": "Codex-RA/1.0"},
        timeout=60,
    )
    response.raise_for_status()
    content_range = response.headers.get("Content-Range", "")
    match = re.search(r"/(\d+)$", content_range)
    if not match:
        raise RuntimeError(f"Cannot parse Content-Range: {content_range}")
    return int(match.group(1))


def download_segment(
    url: str, start: int, end: int, path: Path, attempts: int = 6
) -> int:
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return expected
    for attempt in range(attempts):
        try:
            with requests.get(
                url,
                headers={
                    "Range": f"bytes={start}-{end}",
                    "User-Agent": "Codex-RA/1.0",
                    "Accept-Encoding": "identity",
                },
                stream=True,
                timeout=(30, 600),
            ) as response:
                response.raise_for_status()
                response.raw.decode_content = False
                with path.open("wb") as handle:
                    for chunk in response.raw.stream(1024 * 1024, decode_content=False):
                        if chunk:
                            handle.write(chunk)
            if path.stat().st_size != expected:
                raise RuntimeError(
                    f"{path.name}: expected {expected}, got {path.stat().st_size}"
                )
            return expected
        except Exception:
            if path.exists():
                path.unlink()
            if attempt == attempts - 1:
                raise
            time.sleep(2**attempt)
    raise RuntimeError("unreachable")


def download_file(name: str, url: str) -> dict[str, object]:
    size = total_size(url)
    dest_dir = RAW / name
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / url.rsplit("/", 1)[-1]
    if dest.exists() and dest.stat().st_size == size:
        return {"name": name, "bytes": size, "status": "cached", "segments": 0}

    scratch = SCRATCH / name
    scratch.mkdir(parents=True, exist_ok=True)
    jobs = []
    for index, start in enumerate(range(0, size, SEGMENT_SIZE)):
        end = min(size - 1, start + SEGMENT_SIZE - 1)
        jobs.append((index, start, end, scratch / f"segment_{index:04d}.part"))

    started = time.time()
    completed = 0
    with ThreadPoolExecutor(max_workers=WORKERS_PER_FILE) as pool:
        futures = {
            pool.submit(download_segment, url, start, end, path): index
            for index, start, end, path in jobs
        }
        for future in as_completed(futures):
            future.result()
            completed += 1
            if completed % 10 == 0 or completed == len(jobs):
                print(
                    f"{name}: {completed}/{len(jobs)} segments "
                    f"in {time.time() - started:.1f}s",
                    flush=True,
                )

    part = dest.with_suffix(dest.suffix + ".part")
    with part.open("wb") as output:
        for _, _, _, path in jobs:
            with path.open("rb") as handle:
                while True:
                    chunk = handle.read(8 * 1024 * 1024)
                    if not chunk:
                        break
                    output.write(chunk)
    if part.stat().st_size != size:
        raise RuntimeError(f"merged size mismatch: {part.stat().st_size} != {size}")
    part.replace(dest)
    for _, _, _, path in jobs:
        path.unlink()
    return {
        "name": name,
        "bytes": size,
        "status": "downloaded",
        "segments": len(jobs),
    }


def main() -> None:
    started = time.time()
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {
            pool.submit(download_file, name, url): name for name, url in FILES.items()
        }
        for future in as_completed(futures):
            print(future.result(), flush=True)
    print(f"Large download completed in {time.time() - started:.1f}s", flush=True)


if __name__ == "__main__":
    main()
