from __future__ import annotations

import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import pearsonr


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
API = "https://api.platform.opentargets.org/api/v4/graphql"
RA_LOCUS = "6845a7007d0cf34a3562eeed2e015f46"
PQTL_LOCUS = "62215cd46f50eb1de160f4b1e1af2c31"


def post(query: str, variables: dict) -> dict:
    response = requests.post(API, json={"query": query, "variables": variables}, timeout=60)
    response.raise_for_status()
    payload = response.json()
    if payload.get("errors"):
        raise RuntimeError(payload["errors"])
    return payload["data"]


def credible_set(study_locus_id: str) -> dict:
    query = """
    query($id:String!) {
      credibleSet(studyLocusId:$id) {
        studyLocusId studyId beta pValueMantissa pValueExponent
        variant { id rsIds position referenceAllele alternateAllele }
        study { id traitFromSource }
      }
    }
    """
    return post(query, {"id": study_locus_id})["credibleSet"]


def colocalization() -> dict:
    query = """
    query($id:String!) {
      credibleSet(studyLocusId:$id) {
        colocalisation {
          rows {
            h4 clpp
            otherStudyLocus {
              studyId
              study { traitFromSource }
            }
          }
        }
      }
    }
    """
    rows = post(query, {"id": RA_LOCUS})["credibleSet"]["colocalisation"]["rows"]
    for row in rows:
        trait = ((row.get("otherStudyLocus") or {}).get("study") or {}).get(
            "traitFromSource", ""
        )
        if trait == "Circulating NFKBIE levels":
            return row
    raise RuntimeError("NFKBIE pQTL colocalization row not found")


def dosage(genotypes: dict[str, str], allele: str) -> np.ndarray:
    return np.array(
        [
            sum(base == allele for base in genotype.replace("|", ""))
            for genotype in genotypes.values()
        ]
    )


def main() -> None:
    ra = credible_set(RA_LOCUS)
    pqtl = credible_set(PQTL_LOCUS)
    coloc = colocalization()

    panel_url = (
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
        "integrated_call_samples_v3.20130502.ALL.panel"
    )
    panel = pd.read_csv(io.StringIO(requests.get(panel_url, timeout=60).text), sep="\t")
    eur = set(panel.loc[panel["super_pop"].eq("EUR"), "sample"])

    variation_base = "https://rest.ensembl.org/variation/human/{rs}?genotypes=1;pops=1"
    genotypes = {}
    for rsid in ("rs28362854", "rs28362855"):
        response = requests.get(
            variation_base.format(rs=rsid),
            headers={"Content-Type": "application/json"},
            timeout=120,
        )
        response.raise_for_status()
        raw = response.json()["genotypes"]
        genotypes[rsid] = {
            item["sample"].split(":")[-1]: item["genotype"]
            for item in raw
            if item["sample"].split(":")[-1] in eur
        }

    common = sorted(set(genotypes["rs28362854"]) & set(genotypes["rs28362855"]))
    dose_pqtl = dosage({s: genotypes["rs28362854"][s] for s in common}, "T")
    dose_ra = dosage({s: genotypes["rs28362855"][s] for s in common}, "T")
    dosage_r = float(pearsonr(dose_pqtl, dose_ra).statistic)

    ld_url = (
        "https://rest.ensembl.org/ld/human/pairwise/"
        "rs28362854/rs28362855?population_name=1000GENOMES%3Aphase_3%3AEUR"
    )
    ld = requests.get(
        ld_url, headers={"Content-Type": "application/json"}, timeout=60
    ).json()[0]

    result = pd.DataFrame(
        [
            {
                "ra_credible_set": RA_LOCUS,
                "pqtl_credible_set": PQTL_LOCUS,
                "ra_variant": ra["variant"]["rsIds"][0],
                "ra_variant_id": ra["variant"]["id"],
                "ra_effect_allele": ra["variant"]["alternateAllele"],
                "ra_beta": ra["beta"],
                "ra_p": float(f"{ra['pValueMantissa']}e{ra['pValueExponent']}"),
                "pqtl_lead_variant": pqtl["variant"]["rsIds"][0],
                "pqtl_lead_variant_id": pqtl["variant"]["id"],
                "pqtl_effect_allele": pqtl["variant"]["alternateAllele"],
                "pqtl_beta": pqtl["beta"],
                "pqtl_p": float(
                    f"{pqtl['pValueMantissa']}e{pqtl['pValueExponent']}"
                ),
                "coloc_h4": coloc["h4"],
                "coloc_clpp": coloc["clpp"],
                "eur_ld_r2": float(ld["r2"]),
                "eur_ld_dprime": float(ld["d_prime"]),
                "eur_t_allele_dosage_r": dosage_r,
                "eur_samples": len(common),
            }
        ]
    )
    result.to_csv(
        TABLE / "ra_nfkbie_pqtl_allele_direction.csv", index=False
    )
    print(result.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
