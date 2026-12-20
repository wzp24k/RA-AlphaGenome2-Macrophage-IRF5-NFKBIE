from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
(PROCESSED / "ra_alphagenome").mkdir(parents=True, exist_ok=True)


def canonical_variant(frame: pd.DataFrame) -> pd.Series:
    return (
        "chr"
        + frame["chromosome"].astype(str)
        + ":"
        + frame["position"].astype(str)
        + ":"
        + frame["ref"].astype(str)
        + ">"
        + frame["alt"].astype(str)
    )


def main() -> None:
    scores = pd.read_parquet(TABLE / "ra_alphagenome_custom_condition_scores.parquet")
    scores["abs_score"] = scores["raw_score"].abs()
    scores["direction"] = np.sign(scores["raw_score"]).astype(int)
    scores["condition_percentile"] = scores.groupby("cell_condition")[
        "abs_score"
    ].rank(pct=True)

    variant_condition = (
        scores.sort_values("abs_score", ascending=False)
        .drop_duplicates(["variant_id", "cell_condition"])
        .rename(
            columns={
                "gene_id": "top_effect_gene_id",
                "gene_name": "top_effect_gene",
                "raw_score": "top_effect_score",
            }
        )[
            [
                "variant_id",
                "cell_condition",
                "disease_state",
                "top_effect_gene_id",
                "top_effect_gene",
                "top_effect_score",
                "abs_score",
                "direction",
                "condition_percentile",
            ]
        ]
    )
    variant_condition.to_csv(
        TABLE / "ra_alphagenome_variant_condition_summary.csv", index=False
    )

    primary = pd.read_parquet(
        PROCESSED / "open_targets_ra" / "ra_primary_noncoding_variants.parquet"
    ).drop_duplicates("variant_id")
    primary["canonical_variant"] = canonical_variant(primary)
    variant_map = primary[["canonical_variant", "study_locus_id", "rsid"]]
    scored = scores.merge(
        variant_map, left_on="variant_id", right_on="canonical_variant", how="left"
    )

    l2g = pd.read_parquet(PROCESSED / "open_targets_ra" / "l2g_predictions.parquet")
    linked = scored.merge(
        l2g,
        left_on=["study_locus_id", "gene_id"],
        right_on=["study_locus_id", "target_id"],
        how="inner",
    )
    linked = linked.drop_duplicates(
        ["variant_id", "study_locus_id", "gene_id", "cell_condition"]
    )
    linked.to_parquet(
        PROCESSED / "ra_alphagenome" / "l2g_condition_effects.parquet",
        index=False,
    )

    pivot = linked.pivot_table(
        index=["variant_id", "study_locus_id", "gene_id", "gene_name", "l2g_score"],
        columns="disease_state",
        values="raw_score",
        aggfunc="first",
    ).reset_index()
    for state in ("active", "refractory", "remission", "healthy"):
        if state not in pivot:
            pivot[state] = np.nan
        pivot[f"abs_{state}"] = pivot[state].abs()
    pivot["active_vs_healthy"] = pivot["active"] - pivot["healthy"]
    pivot["refractory_vs_active"] = pivot["refractory"] - pivot["active"]
    pivot["remission_vs_active"] = pivot["remission"] - pivot["active"]
    pivot["max_abs_effect"] = pivot[
        ["abs_active", "abs_refractory", "abs_remission", "abs_healthy"]
    ].max(axis=1)
    pivot["state_reversal"] = (
        np.sign(pivot["active"]).ne(np.sign(pivot["healthy"]))
        & pivot["abs_active"].ge(0.01)
        & pivot["abs_healthy"].ge(0.01)
    ).fillna(False)
    pivot.to_csv(TABLE / "ra_alphagenome_l2g_evidence.csv", index=False)

    gene = (
        pivot.groupby(["gene_id", "gene_name"], as_index=False)
        .agg(
            max_l2g_score=("l2g_score", "max"),
            n_variants=("variant_id", "nunique"),
            n_loci=("study_locus_id", "nunique"),
            max_abs_active=("abs_active", "max"),
            max_abs_refractory=("abs_refractory", "max"),
            max_abs_remission=("abs_remission", "max"),
            max_abs_healthy=("abs_healthy", "max"),
            max_abs_effect=("max_abs_effect", "max"),
            n_state_reversals=("state_reversal", "sum"),
        )
        .sort_values(["max_abs_active", "max_l2g_score"], ascending=False)
    )
    gene["active_prominent"] = gene["max_abs_active"].rank(
        pct=True, ascending=False
    ).le(0.10)
    gene["state_specific"] = (
        gene["max_abs_active"] - gene["max_abs_healthy"]
    ).gt(0)
    gene.to_csv(TABLE / "ra_alphagenome_gene_rank.csv", index=False)

    missing = primary.loc[
        ~primary["canonical_variant"].isin(scores["variant_id"].unique()),
        ["canonical_variant", "study_locus_id", "rsid", "consequence"],
    ]
    missing.to_csv(TABLE / "ra_alphagenome_unscored_variants.csv", index=False)
    print(
        f"score rows={len(scores)}, scored variants={scores['variant_id'].nunique()}, "
        f"unscored primary variants={len(missing)}, linked target rows={len(linked)}",
        flush=True,
    )
    print(gene.head(30).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
