from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "3dst_spatial"
OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://raw.githubusercontent.com/mssanjavickovic/3dst/master/data/"

COUNTS = {
    "RA1": 4,
    "RA2": 7,
    "RA3": 4,
    "RA4": 5,
    "RA5": 3,
    "RA6": 4,
}


def targets() -> list[tuple[str, str]]:
    rows = []
    for sample, count in COUNTS.items():
        for index in range(1, count + 1):
            rows.append(
                (
                    f"{sample}_norm.exp.values.{index}",
                    f"{sample}_norm.exp.values.{index}",
                )
            )
            rows.append(
                (
                    f"{sample}_{index}_annotations.txt",
                    f"{sample}_{index}_annotations.txt",
                )
            )
    return rows


def download(item: tuple[str, str]) -> str:
    filename, remote_name = item
    dest = OUT / filename
    if dest.exists() and dest.stat().st_size > 0:
        return f"cached {filename}"
    for attempt in range(4):
        try:
            response = requests.get(
                BASE + remote_name,
                headers={"User-Agent": "Codex-RA/1.0"},
                timeout=120,
            )
            response.raise_for_status()
            temp = dest.with_suffix(dest.suffix + ".part")
            temp.write_bytes(response.content)
            temp.replace(dest)
            return f"downloaded {filename} {len(response.content) / 1024 / 1024:.2f} MB"
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    raise RuntimeError("unreachable")


def main() -> None:
    items = targets()
    with ThreadPoolExecutor(max_workers=16) as pool:
        futures = [pool.submit(download, item) for item in items]
        for future in as_completed(futures):
            print(future.result(), flush=True)


if __name__ == "__main__":
    main()
