from __future__ import annotations

import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "open_targets_ra"
TABLE = ROOT / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)

API = "https://api.platform.opentargets.org/api/v4/graphql"
STUDY_IDS = [
    "GCST90132222",
    "GCST90132223",
    "GCST90132224",
    "GCST90132225",
    "GCST90132226",
    "GCST90132227",
]
MAX_WORKERS = 32
CODING_OR_SPLICE = {
    "missense_variant",
    "synonymous_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "inframe_insertion",
    "inframe_deletion",
    "protein_altering_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "splice_region_variant",
}


def post_graphql(payload: dict[str, Any], attempts: int = 5) -> dict[str, Any]:
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            response = requests.post(API, json=payload, timeout=120)
            response.raise_for_status()
            data = response.json()
            if data.get("errors"):
                raise RuntimeError(json.dumps(data["errors"], ensure_ascii=False))
            return data["data"]
        except (requests.RequestException, RuntimeError, ValueError) as exc:
            last_error = exc
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(f"GraphQL request failed: {last_error}")


def fetch_study(study_id: str) -> dict[str, Any]:
    query = """
    query($id: String!) {
      study(studyId: $id) {
        id
        studyType
        publicationTitle
        publicationFirstAuthor
        pubmedId
        nCases
        nControls
        nSamples
        traitFromSource
        hasSumstats
        summarystatsLocation
        credibleSets { count }
      }
    }
    """
    return post_graphql({"query": query, "variables": {"id": study_id}})["study"]


def fetch_index() -> pd.DataFrame:
    query = """
    query($studyIds: [String!]!, $page: Pagination) {
      credibleSets(studyIds: $studyIds, page: $page) {
        count
        rows {
          studyLocusId
          studyId
        }
      }
    }
    """
    first = post_graphql(
        {
            "query": query,
            "variables": {
                "studyIds": STUDY_IDS,
                "page": {"index": 0, "size": 100},
            },
        }
    )["credibleSets"]
    total = int(first["count"])
    rows = list(first["rows"])
    page = 1
    while len(rows) < total:
        result = post_graphql(
            {
                "query": query,
                "variables": {
                    "studyIds": STUDY_IDS,
                    "page": {"index": page, "size": 100},
                },
            }
        )["credibleSets"]
        rows.extend(result["rows"])
        page += 1
    frame = pd.DataFrame(rows).drop_duplicates("studyLocusId")
    frame["requested_study_count"] = len(STUDY_IDS)
    frame["api_total"] = total
    return frame


def fetch_locus(study_locus_id: str) -> dict[str, Any]:
    query = """
    query($id: String!) {
      credibleSet(studyLocusId: $id) {
        studyLocusId
        studyId
        chromosome
        region
        locusStart
        locusEnd
        finemappingMethod
        confidence
        credibleSetIndex
        purityMeanR2
        purityMinR2
        sampleSize
        beta
        standardError
        zScore
        pValueMantissa
        pValueExponent
        credibleSetlog10BF
        effectAlleleFrequencyFromSource
        qualityControls
        study {
          id
          studyType
          publicationTitle
          publicationFirstAuthor
          pubmedId
          nCases
          nControls
          nSamples
          traitFromSource
        }
        variant {
          id
          rsIds
          chromosome
          position
          referenceAllele
          alternateAllele
          mostSevereConsequence { id label }
        }
        l2GPredictions {
          rows {
            target { id approvedSymbol }
            score
          }
        }
        locus {
          count
          rows {
            posteriorProbability
            is95CredibleSet
            is99CredibleSet
            r2Overall
            beta
            standardError
            pValueMantissa
            pValueExponent
            variant {
              id
              rsIds
              chromosome
              position
              referenceAllele
              alternateAllele
              mostSevereConsequence { id label }
            }
          }
        }
      }
    }
    """
    return post_graphql({"query": query, "variables": {"id": study_locus_id}})["credibleSet"]


def first_rsid(values: Any) -> str | None:
    if isinstance(values, list) and values:
        return str(values[0])
    return None


def consequence_label(value: Any) -> str | None:
    if isinstance(value, dict):
        return value.get("label") or value.get("id")
    return None


def flatten_locus(
    locus: dict[str, Any],
) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]]]:
    study = locus.get("study") or {}
    lead = locus.get("variant") or {}
    l2g_rows = ((locus.get("l2GPredictions") or {}).get("rows") or [])
    top_l2g = l2g_rows[0] if l2g_rows else {}
    top_l2g_target = top_l2g.get("target") or {}
    cs = {
        "study_locus_id": locus["studyLocusId"],
        "study_id": locus.get("studyId"),
        "chromosome": locus.get("chromosome"),
        "region": locus.get("region"),
        "locus_start": locus.get("locusStart"),
        "locus_end": locus.get("locusEnd"),
        "finemapping_method": locus.get("finemappingMethod"),
        "confidence": locus.get("confidence"),
        "credible_set_index": locus.get("credibleSetIndex"),
        "purity_mean_r2": locus.get("purityMeanR2"),
        "purity_min_r2": locus.get("purityMinR2"),
        "sample_size": locus.get("sampleSize"),
        "beta": locus.get("beta"),
        "standard_error": locus.get("standardError"),
        "z_score": locus.get("zScore"),
        "p_value_mantissa": locus.get("pValueMantissa"),
        "p_value_exponent": locus.get("pValueExponent"),
        "log10_bf": locus.get("credibleSetlog10BF"),
        "effect_allele_frequency": locus.get("effectAlleleFrequencyFromSource"),
        "quality_controls": json.dumps(locus.get("qualityControls") or [], ensure_ascii=False),
        "study_type": study.get("studyType"),
        "publication_title": study.get("publicationTitle"),
        "publication_first_author": study.get("publicationFirstAuthor"),
        "pubmed_id": study.get("pubmedId"),
        "n_cases": study.get("nCases"),
        "n_controls": study.get("nControls"),
        "n_samples": study.get("nSamples"),
        "trait_from_source": study.get("traitFromSource"),
        "lead_variant_id": lead.get("id"),
        "lead_rsid": first_rsid(lead.get("rsIds")),
        "lead_position": lead.get("position"),
        "lead_ref": lead.get("referenceAllele"),
        "lead_alt": lead.get("alternateAllele"),
        "lead_consequence": consequence_label(lead.get("mostSevereConsequence")),
        "top_l2g_target_id": top_l2g_target.get("id"),
        "top_l2g_target_symbol": top_l2g_target.get("approvedSymbol"),
        "top_l2g_score": top_l2g.get("score"),
        "l2g_target_count": len(l2g_rows),
        "variant_count_in_locus": (locus.get("locus") or {}).get("count"),
    }
    variant_rows = []
    for row in ((locus.get("locus") or {}).get("rows") or []):
        variant = row.get("variant") or {}
        variant_rows.append(
            {
                "study_locus_id": locus["studyLocusId"],
                "study_id": locus.get("studyId"),
                "chromosome": locus.get("chromosome"),
                "variant_id": variant.get("id"),
                "rsid": first_rsid(variant.get("rsIds")),
                "position": variant.get("position"),
                "ref": variant.get("referenceAllele"),
                "alt": variant.get("alternateAllele"),
                "consequence": consequence_label(variant.get("mostSevereConsequence")),
                "posterior_probability": row.get("posteriorProbability"),
                "is_95_credible_set": row.get("is95CredibleSet"),
                "is_99_credible_set": row.get("is99CredibleSet"),
                "r2_overall": row.get("r2Overall"),
                "beta": row.get("beta"),
                "standard_error": row.get("standardError"),
                "p_value_mantissa": row.get("pValueMantissa"),
                "p_value_exponent": row.get("pValueExponent"),
            }
        )
    l2g_rows_flat = []
    for rank, row in enumerate(l2g_rows, start=1):
        target = row.get("target") or {}
        l2g_rows_flat.append(
            {
                "study_locus_id": locus["studyLocusId"],
                "study_id": locus.get("studyId"),
                "target_id": target.get("id"),
                "target_symbol": target.get("approvedSymbol"),
                "l2g_score": row.get("score"),
                "rank": rank,
            }
        )
    return cs, variant_rows, l2g_rows_flat


def main() -> None:
    started = time.time()
    print(f"Fetching study metadata for {len(STUDY_IDS)} studies", flush=True)
    with ThreadPoolExecutor(max_workers=min(6, MAX_WORKERS)) as pool:
        studies = list(pool.map(fetch_study, STUDY_IDS))
    pd.DataFrame(studies).to_parquet(OUT / "study_summary.parquet", index=False)

    print("Fetching credible-set index", flush=True)
    index = fetch_index()
    print(f"Credible sets returned: {len(index)} / API total {index.api_total.iloc[0]}", flush=True)
    if len(index) != int(index.api_total.iloc[0]):
        raise RuntimeError("Credible-set index pagination did not return all rows.")

    ids = index["studyLocusId"].tolist()
    results: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
        future_map = {pool.submit(fetch_locus, locus_id): locus_id for locus_id in ids}
        completed = 0
        for future in as_completed(future_map):
            locus_id = future_map[future]
            try:
                results.append(future.result())
            except Exception as exc:
                failures.append({"study_locus_id": locus_id, "error": str(exc)})
            completed += 1
            if completed % 25 == 0 or completed == len(ids):
                print(f"Credible sets processed: {completed}/{len(ids)}", flush=True)

    if failures:
        pd.DataFrame(failures).to_csv(OUT / "credible_set_failures.csv", index=False)
        raise RuntimeError(f"{len(failures)} credible sets failed; see credible_set_failures.csv")

    credible_sets = []
    variants = []
    l2g = []
    for locus in results:
        cs, cs_variants, cs_l2g = flatten_locus(locus)
        credible_sets.append(cs)
        variants.extend(cs_variants)
        l2g.extend(cs_l2g)

    cs_frame = pd.DataFrame(credible_sets)
    variant_frame = pd.DataFrame(variants)
    l2g_frame = pd.DataFrame(l2g)

    variant_frame["is_primary_noncoding"] = (
        variant_frame["is_95_credible_set"].fillna(False)
        & (variant_frame["posterior_probability"].fillna(0) >= 0.1)
        & (~variant_frame["consequence"].isin(CODING_OR_SPLICE))
    )
    variant_frame["in_mhc"] = (
        variant_frame["chromosome"].astype(str).str.replace("chr", "", regex=False).eq("6")
        & variant_frame["position"].between(25_000_000, 35_000_000)
    )
    primary = variant_frame[variant_frame["is_primary_noncoding"]].copy()
    primary_loci = primary["study_locus_id"].nunique()
    primary_variants = primary["variant_id"].nunique()

    cs_frame.to_parquet(OUT / "credible_sets.parquet", index=False)
    variant_frame.to_parquet(OUT / "credible_set_variants.parquet", index=False)
    l2g_frame.to_parquet(OUT / "l2g_predictions.parquet", index=False)
    primary.to_parquet(OUT / "ra_primary_noncoding_variants.parquet", index=False)

    primary.to_csv(TABLE / "ra_primary_noncoding_variants.csv", index=False)
    cs_frame.to_csv(TABLE / "ra_credible_sets_summary.csv", index=False)

    summary = pd.DataFrame(
        [
            {"metric": "studies_requested", "value": len(STUDY_IDS)},
            {"metric": "credible_sets", "value": len(cs_frame)},
            {"metric": "credible_set_variant_rows", "value": len(variant_frame)},
            {"metric": "unique_credible_set_variants", "value": variant_frame["variant_id"].nunique()},
            {"metric": "primary_noncoding_loci", "value": primary_loci},
            {"metric": "primary_noncoding_unique_variants", "value": primary_variants},
            {"metric": "mhc_primary_loci", "value": primary.loc[primary["in_mhc"], "study_locus_id"].nunique()},
            {"metric": "non_mhc_primary_loci", "value": primary.loc[~primary["in_mhc"], "study_locus_id"].nunique()},
            {"metric": "elapsed_seconds", "value": round(time.time() - started, 2)},
        ]
    )
    summary.to_csv(TABLE / "open_targets_ra_extraction_summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)
    print(f"Outputs: {OUT}", flush=True)


if __name__ == "__main__":
    main()
