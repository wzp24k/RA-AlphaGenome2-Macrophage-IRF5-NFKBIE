from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
FIGURE = ROOT / "results" / "figures"
EQTL_FILES = {
    "Nedelec_QTD379": "irf5_QTS000021_QTD000379.csv",
    "Nedelec_QTD384": "irf5_QTS000021_QTD000384.csv",
    "Nedelec_QTD389": "irf5_QTS000021_QTD000389.csv",
    "Quach_QTD409": "irf5_QTS000024_QTD000409.csv",
    "Quach_QTD414": "irf5_QTS000024_QTD000414.csv",
    "Quach_QTD419": "irf5_QTS000024_QTD000419.csv",
    "Quach_QTD424": "irf5_QTS000024_QTD000424.csv",
}


def l2g_topk_calibration() -> pd.DataFrame:
    summary = pd.read_csv(
        TABLE / "ra_alphagenome_variant_condition_summary.csv"
    )
    evidence = pd.read_csv(TABLE / "ra_alphagenome_l2g_evidence.csv")
    variant_locus = evidence[["variant_id", "study_locus_id"]].drop_duplicates()
    locus_l2g = (
        evidence[["study_locus_id", "gene_name", "l2g_score"]]
        .drop_duplicates()
        .sort_values(
            ["study_locus_id", "l2g_score"],
            ascending=[True, False],
        )
    )
    locus_l2g["l2g_rank"] = locus_l2g.groupby("study_locus_id").cumcount() + 1
    top_one = locus_l2g[locus_l2g["l2g_rank"].eq(1)][
        ["study_locus_id", "gene_name"]
    ].rename(columns={"gene_name": "top_l2g_gene"})
    joined = (
        summary.merge(variant_locus, on="variant_id", how="left")
        .merge(top_one, on="study_locus_id", how="left")
        .dropna(subset=["top_l2g_gene"])
    )
    joined["top1_match"] = joined["top_effect_gene"].eq(
        joined["top_l2g_gene"]
    )
    top_three = joined[
        ["variant_id", "cell_condition", "top_effect_gene", "study_locus_id"]
    ].merge(
        locus_l2g[locus_l2g["l2g_rank"].le(3)],
        on="study_locus_id",
    )
    top_three["match"] = top_three["top_effect_gene"].eq(
        top_three["gene_name"]
    )
    top3 = (
        top_three.groupby(["variant_id", "cell_condition"])["match"]
        .max()
        .rename("top3_match")
        .reset_index()
    )
    joined = joined.merge(
        top3,
        on=["variant_id", "cell_condition"],
        how="left",
    )
    return (
        joined.groupby("cell_condition", as_index=False)
        .agg(
            variant_conditions=("variant_id", "nunique"),
            top1_match_fraction=("top1_match", "mean"),
            top3_match_fraction=("top3_match", "mean"),
        )
    )


def irf5_eqtl_direction_check() -> pd.DataFrame:
    alpha = pd.read_parquet(
        TABLE / "ra_alphagenome_custom_rnaseq_scores.parquet"
    )
    alpha = alpha[
        alpha["gene_name"].eq("IRF5")
        & alpha["cell_condition"].eq("ra_active_synovial_macrophage")
    ].copy()
    alpha["position"] = (
        alpha["variant_id"].str.extract(r"^chr[^:]+:(\d+):")[0].astype(int)
    )
    alpha = (
        alpha.groupby("position", as_index=False)["raw_score"]
        .mean()
        .rename(columns={"raw_score": "alphagenome_score"})
    )
    eqtl = pd.read_csv(
        TABLE / "ra_irf5_gtex_coloc_harmonized_variants.csv"
    )
    joined = alpha.merge(
        eqtl[["position_eqtl", "rsid", "beta_eqtl", "pvalue"]],
        left_on="position",
        right_on="position_eqtl",
    )
    joined["same_direction"] = np.sign(
        joined["alphagenome_score"]
    ).eq(np.sign(joined["beta_eqtl"]))
    result = spearmanr(
        joined["alphagenome_score"],
        joined["beta_eqtl"],
    )
    joined["spearman_rho_all_overlapping"] = result.statistic
    joined["spearman_p_all_overlapping"] = result.pvalue
    return joined


def irf5_multidataset_calibration() -> pd.DataFrame:
    alpha = pd.read_parquet(
        TABLE / "ra_alphagenome_custom_rnaseq_scores.parquet"
    )
    alpha = alpha[
        alpha["gene_name"].eq("IRF5")
        & alpha["cell_condition"].eq("ra_active_synovial_macrophage")
    ].copy()
    alpha["position"] = (
        alpha["variant_id"].str.extract(r"^chr[^:]+:(\d+):")[0].astype(int)
    )
    alpha = (
        alpha.groupby("position", as_index=False)["raw_score"]
        .mean()
        .rename(columns={"raw_score": "alphagenome_score"})
    )
    rows = []
    for dataset, filename in EQTL_FILES.items():
        eqtl = pd.read_csv(TABLE / filename)
        joined = alpha.merge(
            eqtl[["position", "beta", "pvalue", "rsid"]],
            on="position",
        )
        correlation = spearmanr(
            joined["alphagenome_score"],
            joined["beta"],
        )
        for row in joined.itertuples():
            rows.append(
                {
                    "dataset": dataset,
                    "position": row.position,
                    "rsid": row.rsid,
                    "alphagenome_score": row.alphagenome_score,
                    "eqtl_beta": row.beta,
                    "eqtl_p": row.pvalue,
                    "same_direction": bool(
                        np.sign(row.alphagenome_score) == np.sign(row.beta)
                    ),
                    "dataset_spearman_rho": correlation.statistic,
                    "dataset_spearman_p": correlation.pvalue,
                    "dataset_overlap_variants": len(joined),
                }
            )
    return pd.DataFrame(rows)


def calibration_plot(
    topk: pd.DataFrame,
    multidataset: pd.DataFrame,
) -> None:
    FIGURE.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    topk.set_index("cell_condition")[
        ["top1_match_fraction", "top3_match_fraction"]
    ].plot(
        kind="bar",
        ax=axes[0],
        color=["#3B6EA8", "#D08C34"],
        width=0.72,
    )
    axes[0].set_ylim(0, 0.5)
    axes[0].set_ylabel("Fraction of variant-condition pairs")
    axes[0].set_title("AlphaGenome versus Open Targets L2G")
    axes[0].set_xlabel("")
    axes[0].tick_params(axis="x", rotation=30)

    dataset_summary = (
        multidataset.groupby("dataset")
        .agg(
            rho=("dataset_spearman_rho", "first"),
            direction_agreement=("same_direction", "mean"),
        )
        .reset_index()
    )
    x = np.arange(len(dataset_summary))
    axes[1].bar(
        x,
        dataset_summary["rho"],
        color="#5C8D5A",
        width=0.65,
        label="Spearman rho",
    )
    axes[1].plot(
        x,
        dataset_summary["direction_agreement"],
        color="#A23B3B",
        marker="o",
        linewidth=2,
        label="Direction agreement",
    )
    axes[1].set_ylim(0, 1)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(
        dataset_summary["dataset"],
        rotation=30,
        ha="right",
    )
    axes[1].set_title("IRF5 exact-variant eQTL calibration")
    axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(
        FIGURE / "ra_alphagenome_calibration.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)


def main() -> None:
    calibration = l2g_topk_calibration()
    calibration.to_csv(
        TABLE / "ra_alphagenome_l2g_topk_calibration.csv",
        index=False,
    )
    irf5 = irf5_eqtl_direction_check()
    irf5.to_csv(
        TABLE / "ra_alphagenome_irf5_eqtl_direction_check.csv",
        index=False,
    )
    multidataset = irf5_multidataset_calibration()
    multidataset.to_csv(
        TABLE / "ra_alphagenome_irf5_multidataset_calibration.csv",
        index=False,
    )
    dataset_summary = (
        multidataset.groupby("dataset", as_index=False)
        .agg(
            overlap_variants=("position", "nunique"),
            spearman_rho=("dataset_spearman_rho", "first"),
            spearman_p=("dataset_spearman_p", "first"),
            direction_agreement=("same_direction", "mean"),
        )
    )
    dataset_summary.to_csv(
        TABLE / "ra_alphagenome_irf5_multidataset_summary.csv",
        index=False,
    )
    calibration_summary = pd.DataFrame(
        [
            {
                "metric": "l2g_top1_match",
                "minimum": calibration["top1_match_fraction"].min(),
                "maximum": calibration["top1_match_fraction"].max(),
            },
            {
                "metric": "l2g_top3_match",
                "minimum": calibration["top3_match_fraction"].min(),
                "maximum": calibration["top3_match_fraction"].max(),
            },
            {
                "metric": "irf5_eqtl_direction_agreement",
                "minimum": dataset_summary["direction_agreement"].min(),
                "maximum": dataset_summary["direction_agreement"].max(),
            },
            {
                "metric": "irf5_eqtl_spearman_rho",
                "minimum": dataset_summary["spearman_rho"].min(),
                "maximum": dataset_summary["spearman_rho"].max(),
            },
        ]
    )
    calibration_summary.to_csv(
        TABLE / "ra_alphagenome_formal_calibration_summary.csv",
        index=False,
    )
    calibration_plot(calibration, multidataset)
    print(calibration.to_string(index=False), flush=True)
    print(irf5.to_string(index=False), flush=True)
    print(dataset_summary.to_string(index=False), flush=True)
    print(calibration_summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
