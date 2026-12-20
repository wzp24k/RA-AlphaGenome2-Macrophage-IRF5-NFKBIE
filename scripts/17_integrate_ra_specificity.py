from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"


def main() -> None:
    custom = pd.read_parquet(TABLE / "ra_alphagenome_custom_rnaseq_scores.parquet")
    control = pd.read_parquet(TABLE / "ra_alphagenome_builtin_control_scores.parquet")
    custom["abs_score"] = custom["raw_score"].abs()
    control["abs_score"] = control["raw_score"].abs()
    custom["custom_percentile"] = custom.groupby("cell_condition")[
        "abs_score"
    ].rank(pct=True)
    control["control_percentile"] = control.groupby("control_condition")[
        "abs_score"
    ].rank(pct=True)

    custom_state = custom.pivot_table(
        index=["variant_id", "gene_id", "gene_name"],
        columns="disease_state",
        values="raw_score",
        aggfunc="first",
    ).reset_index()
    custom_pct = custom.pivot_table(
        index=["variant_id", "gene_id"],
        columns="disease_state",
        values="custom_percentile",
        aggfunc="first",
    )
    custom_pct.columns = [f"custom_pct_{x}" for x in custom_pct.columns]
    control_pct = control.pivot_table(
        index=["variant_id", "gene_id"],
        columns="control_condition",
        values="control_percentile",
        aggfunc="first",
    )
    control_pct.columns = [f"control_pct_{x}" for x in control_pct.columns]
    merged = (
        custom_state.merge(custom_pct.reset_index(), on=["variant_id", "gene_id"])
        .merge(control_pct.reset_index(), on=["variant_id", "gene_id"])
    )
    merged["max_control_percentile"] = merged[
        [x for x in merged.columns if x.startswith("control_pct_")]
    ].max(axis=1)
    merged["active_specificity_delta"] = (
        merged["custom_pct_active"] - merged["max_control_percentile"]
    )
    merged["refractory_specificity_delta"] = (
        merged["custom_pct_refractory"] - merged["max_control_percentile"]
    )
    merged["remission_specificity_delta"] = (
        merged["custom_pct_remission"] - merged["max_control_percentile"]
    )
    merged["healthy_specificity_delta"] = (
        merged["custom_pct_healthy"] - merged["max_control_percentile"]
    )

    variants = pd.read_parquet(
        PROCESSED / "open_targets_ra" / "ra_primary_noncoding_variants.parquet"
    ).drop_duplicates("variant_id")
    variants["canonical_variant"] = (
        "chr"
        + variants["chromosome"].astype(str)
        + ":"
        + variants["position"].astype(str)
        + ":"
        + variants["ref"].astype(str)
        + ">"
        + variants["alt"].astype(str)
    )
    merged = merged.merge(
        variants[
            ["canonical_variant", "study_locus_id", "rsid", "posterior_probability"]
        ],
        left_on="variant_id",
        right_on="canonical_variant",
        how="left",
    )
    l2g = pd.read_parquet(PROCESSED / "open_targets_ra" / "l2g_predictions.parquet")
    linked = merged.merge(
        l2g,
        left_on=["study_locus_id", "gene_id"],
        right_on=["study_locus_id", "target_id"],
        how="inner",
    ).drop_duplicates(["variant_id", "study_locus_id", "gene_id"])
    linked.to_csv(TABLE / "ra_alphagenome_specificity_l2g.csv", index=False)

    gene = (
        linked.groupby(["gene_id", "gene_name"], as_index=False)
        .agg(
            max_l2g_score=("l2g_score", "max"),
            n_variants=("variant_id", "nunique"),
            n_loci=("study_locus_id", "nunique"),
            max_active_specificity=("active_specificity_delta", "max"),
            max_refractory_specificity=("refractory_specificity_delta", "max"),
            max_remission_specificity=("remission_specificity_delta", "max"),
            max_healthy_specificity=("healthy_specificity_delta", "max"),
            max_active_effect=("active", lambda x: np.nanmax(np.abs(x))),
        )
        .sort_values(
            ["max_active_specificity", "max_active_effect", "max_l2g_score"],
            ascending=False,
        )
    )
    gene.to_csv(TABLE / "ra_alphagenome_specificity_gene_rank.csv", index=False)
    print(
        f"specificity variant-target rows={len(linked)}, genes={len(gene)}",
        flush=True,
    )
    print(gene.head(30).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
