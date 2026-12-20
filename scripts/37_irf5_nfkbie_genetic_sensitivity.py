from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed" / "open_targets_ra"
TABLE = ROOT / "results" / "tables"
STUDY_METADATA = {
    "GCST90132222": {
        "ancestry": "Multi-ancestry",
        "phenotype": "All RA",
    },
    "GCST90132223": {
        "ancestry": "European",
        "phenotype": "All RA",
    },
    "GCST90132224": {
        "ancestry": "East Asian",
        "phenotype": "All RA",
    },
    "GCST90132225": {
        "ancestry": "Multi-ancestry",
        "phenotype": "Seropositive RA",
    },
    "GCST90132226": {
        "ancestry": "European",
        "phenotype": "Seropositive RA",
    },
    "GCST90132227": {
        "ancestry": "East Asian",
        "phenotype": "Seropositive RA",
    },
}


def cross_ancestry_table() -> pd.DataFrame:
    l2g = pd.read_parquet(PROCESSED / "l2g_predictions.parquet")
    rows = []
    for gene, frame in l2g[l2g["target_symbol"].isin(["IRF5", "NFKBIE"])].groupby(
        "target_symbol"
    ):
        for study_id, study_frame in frame.groupby("study_id"):
            best = study_frame.sort_values("l2g_score", ascending=False).iloc[0]
            rows.append(
                {
                    "gene": gene,
                    "study_id": study_id,
                    **STUDY_METADATA[study_id],
                    "loci_with_gene": study_frame["study_locus_id"].nunique(),
                    "max_l2g": best["l2g_score"],
                    "best_rank_in_locus": best["rank"],
                    "is_top_l2g_target": bool(best["rank"] == 1),
                }
            )
    return pd.DataFrame(rows).sort_values(
        ["gene", "phenotype", "ancestry"]
    )


def single_instrument_estimate(
    gene: str,
    instrument: str,
    exposure_dataset: str,
    beta_exposure: float,
    se_exposure: float,
    p_exposure: float,
    beta_outcome: float,
    se_outcome: float,
    p_outcome: float,
) -> dict[str, object]:
    beta_ratio = beta_outcome / beta_exposure
    se_ratio = np.sqrt(
        se_outcome**2 / beta_exposure**2
        + beta_outcome**2 * se_exposure**2 / beta_exposure**4
    )
    z_value = beta_ratio / se_ratio
    p_value = 2 * norm.sf(abs(z_value))
    return {
        "gene": gene,
        "method": "single_instrument_wald_ratio",
        "instrument": instrument,
        "exposure_dataset": exposure_dataset,
        "beta_exposure": beta_exposure,
        "se_exposure": se_exposure,
        "p_exposure": p_exposure,
        "instrument_f_statistic": (beta_exposure / se_exposure) ** 2,
        "beta_outcome": beta_outcome,
        "se_outcome": se_outcome,
        "p_outcome": p_outcome,
        "mr_beta": beta_ratio,
        "mr_se": se_ratio,
        "mr_ci_low": beta_ratio - 1.96 * se_ratio,
        "mr_ci_high": beta_ratio + 1.96 * se_ratio,
        "mr_p": p_value,
        "caveat": (
            "Single-instrument sensitivity analysis. This is not independent "
            "replication and does not establish causality."
        ),
    }


def mr_table() -> pd.DataFrame:
    gtex = pd.read_csv(
        TABLE / "ra_irf5_gtex_coloc_harmonized_variants.csv"
    )
    valid = gtex.dropna(
        subset=[
            "beta_eqtl",
            "se",
            "beta_ra_aligned",
            "standard_error",
            "pvalue",
            "p_value",
        ]
    )
    irf5_instrument = valid.sort_values("pvalue").iloc[0]
    irf5 = single_instrument_estimate(
        gene="IRF5",
        instrument=str(irf5_instrument["rsid"]),
        exposure_dataset="GTEx_v8_whole_blood",
        beta_exposure=float(irf5_instrument["beta_eqtl"]),
        se_exposure=float(irf5_instrument["se"]),
        p_exposure=float(irf5_instrument["pvalue"]),
        beta_outcome=float(irf5_instrument["beta_ra_aligned"]),
        se_outcome=float(irf5_instrument["standard_error"]),
        p_outcome=float(irf5_instrument["p_value"]),
    )

    pqtl = pd.read_csv(TABLE / "ra_nfkbie_pqtl_allele_direction.csv").iloc[0]
    nfkbie_gwas = pd.read_csv(TABLE / "ra_nfkbie_region_gwas.csv")
    nfkbie_gwas = nfkbie_gwas[
        nfkbie_gwas["rsid"].eq(pqtl["ra_variant"])
    ].iloc[0]
    nfkbie = single_instrument_estimate(
        gene="NFKBIE",
        instrument=str(pqtl["pqtl_lead_variant"]),
        exposure_dataset="GCST90860505_circulating_NFKBIE",
        beta_exposure=float(pqtl["pqtl_beta"]),
        se_exposure=(
            abs(float(pqtl["pqtl_beta"]))
            / norm.isf(float(pqtl["pqtl_p"]) / 2)
        ),
        p_exposure=float(pqtl["pqtl_p"]),
        beta_outcome=float(pqtl["ra_beta"]),
        se_outcome=float(nfkbie_gwas["standard_error"]),
        p_outcome=float(pqtl["ra_p"]),
    )
    irf5["se_exposure_source"] = "reported_eqtl_se"
    irf5["se_outcome_source"] = "reported_gwas_se"
    nfkbie["se_exposure_source"] = "derived_from_beta_and_p"
    nfkbie["se_outcome_source"] = "reported_gwas_se"
    return pd.DataFrame([irf5, nfkbie])


def main() -> None:
    cross_ancestry = cross_ancestry_table()
    cross_ancestry.to_csv(
        TABLE / "ra_irf5_nfkbie_cross_ancestry_l2g.csv",
        index=False,
    )
    mr = mr_table()
    mr.to_csv(
        TABLE / "ra_irf5_nfkbie_single_instrument_mr_sensitivity.csv",
        index=False,
    )
    print(cross_ancestry.to_string(index=False), flush=True)
    print(mr.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
