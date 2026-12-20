from __future__ import annotations

import sys
import time
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT, configure_proxy


FILES = {
    "GSE89408_GEO_count_matrix_rename.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/"
        "GSE89408/suppl/GSE89408_GEO_count_matrix_rename.txt.gz"
    ),
    "GSE89408_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/"
        "GSE89408/matrix/GSE89408_series_matrix.txt.gz"
    ),
}


def download(session: requests.Session, url: str, destination: Path) -> None:
    temporary = destination.with_suffix(destination.suffix + ".part")
    for attempt in range(4):
        try:
            with session.get(url, stream=True, timeout=180) as response:
                response.raise_for_status()
                with temporary.open("wb") as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            temporary.replace(destination)
            return
        except requests.RequestException:
            if temporary.exists():
                temporary.unlink()
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def main() -> None:
    configure_proxy()
    output = ROOT / "data" / "raw" / "GSE89408"
    output.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        for name, url in FILES.items():
            destination = output / name
            if destination.exists() and destination.stat().st_size > 0:
                print(f"cached: {name}", flush=True)
                continue
            download(session, url, destination)
            print(f"downloaded: {name} ({destination.stat().st_size} bytes)", flush=True)


if __name__ == "__main__":
    main()
