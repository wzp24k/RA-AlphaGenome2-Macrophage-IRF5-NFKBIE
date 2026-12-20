from __future__ import annotations

import sys
import time
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT, configure_proxy


FILES = {
    "GSE314078": {
        "GSE314078_WT.htseq.counts_GEO.txt.gz": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/"
            "GSE314078/suppl/GSE314078_WT.htseq.counts_GEO.txt.gz"
        ),
        "GSE314078_series_matrix.txt.gz": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/"
            "GSE314078/matrix/GSE314078_series_matrix.txt.gz"
        ),
    },
    "GSE314080": {
        "GSE314080_RA_SynovialBiopsy_MACS_RNAseq_Rerun2021_final_count_GEO.txt.gz": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/"
            "GSE314080/suppl/"
            "GSE314080_RA_SynovialBiopsy_MACS_RNAseq_Rerun2021_"
            "final_count_GEO.txt.gz"
        ),
        "GSE314080_series_matrix.txt.gz": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/"
            "GSE314080/matrix/GSE314080_series_matrix.txt.gz"
        ),
    },
    "GSE246421": {
        "GSE246421_RAW.tar": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/"
            "GSE246421/suppl/GSE246421_RAW.tar"
        ),
        "GSE246421_series_matrix.txt.gz": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/"
            "GSE246421/matrix/GSE246421_series_matrix.txt.gz"
        ),
    },
}


def download_resume(
    session: requests.Session,
    url: str,
    destination: Path,
    attempts: int = 6,
) -> None:
    for attempt in range(attempts):
        existing = destination.stat().st_size if destination.exists() else 0
        headers = {"Range": f"bytes={existing}-"} if existing else {}
        try:
            with session.get(
                url,
                headers=headers,
                stream=True,
                timeout=240,
            ) as response:
                if existing and response.status_code == 416:
                    return
                response.raise_for_status()
                mode = "ab" if existing and response.status_code == 206 else "wb"
                with destination.open(mode) as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            return
        except requests.RequestException:
            if attempt + 1 == attempts:
                raise
            time.sleep(2**attempt)


def main() -> None:
    configure_proxy()
    with requests.Session() as session:
        for accession, files in FILES.items():
            folder = ROOT / "data" / "raw" / accession
            folder.mkdir(parents=True, exist_ok=True)
            for name, url in files.items():
                destination = folder / name
                if destination.exists() and destination.stat().st_size > 0:
                    print(f"cached: {accession}/{name}", flush=True)
                    continue
                download_resume(session, url, destination)
                print(
                    f"downloaded: {accession}/{name} "
                    f"({destination.stat().st_size} bytes)",
                    flush=True,
                )


if __name__ == "__main__":
    main()
