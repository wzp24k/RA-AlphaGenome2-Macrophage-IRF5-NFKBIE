from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
API = "https://api.platform.opentargets.org/api/v4/graphql"
MAX_WORKERS = 20

QUERY = """
query($id: String!) {
  credibleSet(studyLocusId: $id) {
    studyLocusId
    colocalisation {
      count
      rows {
        rightStudyType
        h3
        h4
        clpp
        betaRatioSignAverage
        numberColocalisingVariants
        colocalisationMethod
        otherStudyLocus {
          studyLocusId
          studyId
          qtlGeneId
          studyType
          chromosome
          locusStart
          locusEnd
          region
          variant { id rsIds }
          study { id traitFromSource publicationTitle }
        }
      }
    }
  }
}
"""


def post(payload: dict, attempts: int = 5) -> dict:
    error = None
    for attempt in range(attempts):
        try:
            response = requests.post(API, json=payload, timeout=120)
            response.raise_for_status()
            data = response.json()
            if data.get("errors"):
                raise RuntimeError(str(data["errors"]))
            return data["data"]
        except (requests.RequestException, RuntimeError, ValueError) as exc:
            error = exc
            time.sleep(2**attempt)
    raise RuntimeError(str(error))


def fetch(study_locus_id: str) -> list[dict]:
    result = post({"query": QUERY, "variables": {"id": study_locus_id}})["credibleSet"]
    rows = []
    for row in (result.get("colocalisation") or {}).get("rows") or []:
        if row.get("rightStudyType") == "gwas":
            continue
        other = row.get("otherStudyLocus") or {}
        study = other.get("study") or {}
        variant = other.get("variant") or {}
        rows.append(
            {
                "study_locus_id": study_locus_id,
                "right_study_type": row.get("rightStudyType"),
                "h3": row.get("h3"),
                "h4": row.get("h4"),
                "clpp": row.get("clpp"),
                "beta_ratio_sign_average": row.get("betaRatioSignAverage"),
                "number_colocalising_variants": row.get("numberColocalisingVariants"),
                "colocalisation_method": row.get("colocalisationMethod"),
                "qtl_study_locus_id": other.get("studyLocusId"),
                "qtl_study_id": other.get("studyId"),
                "qtl_gene_id": other.get("qtlGeneId"),
                "qtl_study_type": other.get("studyType"),
                "qtl_chromosome": other.get("chromosome"),
                "qtl_locus_start": other.get("locusStart"),
                "qtl_locus_end": other.get("locusEnd"),
                "qtl_region": other.get("region"),
                "qtl_variant_id": variant.get("id"),
                "qtl_variant_rsid": (variant.get("rsIds") or [None])[0],
                "qtl_trait": study.get("traitFromSource"),
                "qtl_publication": study.get("publicationTitle"),
            }
        )
    return rows


def main() -> None:
    credible = pd.read_parquet(PROCESSED / "open_targets_ra" / "credible_sets.parquet")
    ids = credible["study_locus_id"].drop_duplicates().tolist()
    rows = []
    failures = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
        futures = {pool.submit(fetch, value): value for value in ids}
        for completed, future in enumerate(as_completed(futures), start=1):
            locus_id = futures[future]
            try:
                rows.extend(future.result())
            except Exception as exc:
                failures.append({"study_locus_id": locus_id, "error": str(exc)})
            if completed % 25 == 0 or completed == len(ids):
                print(f"Colocalisation: {completed}/{len(ids)}", flush=True)
    output = pd.DataFrame(rows)
    output.to_csv(TABLE / "ra_open_targets_qtl_colocalisations.csv", index=False)
    pd.DataFrame(failures).to_csv(
        TABLE / "ra_open_targets_qtl_colocalisation_failures.csv", index=False
    )
    loci_with_qtl = output["study_locus_id"].nunique() if len(output) else 0
    print(
        f"QTL colocalisation rows={len(output)}, loci with QTL={loci_with_qtl}, "
        f"failures={len(failures)}",
        flush=True,
    )
    if len(output):
        print(
            output.sort_values("h4", ascending=False)
            .head(30)[
                [
                    "study_locus_id",
                    "qtl_study_type",
                    "qtl_gene_id",
                    "qtl_variant_rsid",
                    "h4",
                    "clpp",
                    "qtl_trait",
                ]
            ]
            .to_string(index=False),
            flush=True,
        )


if __name__ == "__main__":
    main()
