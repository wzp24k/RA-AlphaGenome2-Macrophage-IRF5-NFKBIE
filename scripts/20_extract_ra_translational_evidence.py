from __future__ import annotations

import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
API = "https://api.platform.opentargets.org/api/v4/graphql"
QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    tractability { label value modality }
    drugAndClinicalCandidates {
      count
      rows {
        drug { id name }
        maxClinicalStage
      }
    }
  }
}
"""


def fetch(row: dict, attempts: int = 5) -> dict:
    for attempt in range(attempts):
        try:
            response = requests.post(
                API,
                json={"query": QUERY, "variables": {"id": row["target_id"]}},
                timeout=60,
            )
            response.raise_for_status()
            payload = response.json()
            if payload.get("errors"):
                raise RuntimeError(str(payload["errors"]))
            target = payload["data"]["target"]
            drugs = (target.get("drugAndClinicalCandidates") or {}).get("rows") or []
            approved_modalities = [
                item["modality"]
                for item in target.get("tractability") or []
                if item.get("label") == "Approved Drug" and item.get("value")
            ]
            return {
                **row,
                "approved_drug_modalities": ",".join(sorted(set(approved_modalities))),
                "known_drug_candidates": len(drugs),
                "known_drug_names": "; ".join(
                    f"{item['drug']['name']} ({item.get('maxClinicalStage')})"
                    for item in drugs[:10]
                    if item.get("drug")
                ),
                "tractability_json": json.dumps(
                    target.get("tractability") or [], ensure_ascii=False
                ),
            }
        except Exception:
            if attempt == attempts - 1:
                raise
            time.sleep(2**attempt)
    raise RuntimeError("unreachable")


def main() -> None:
    evidence = pd.read_csv(TABLE / "ra_integrated_candidate_evidence.csv").head(30)
    rows = [
        {
            "preliminary_rank": int(row.preliminary_rank),
            "target_symbol": row.target_symbol,
            "target_id": row.target_id,
        }
        for row in evidence.itertuples()
    ]
    with ThreadPoolExecutor(max_workers=12) as pool:
        futures = [pool.submit(fetch, row) for row in rows]
        output = [future.result() for future in as_completed(futures)]
    frame = pd.DataFrame(output).sort_values("preliminary_rank")
    frame.to_csv(TABLE / "ra_top30_translational_evidence.csv", index=False)
    print(
        frame[
            [
                "preliminary_rank",
                "target_symbol",
                "approved_drug_modalities",
                "known_drug_candidates",
                "known_drug_names",
            ]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
