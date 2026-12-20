from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"


def minmax(series: pd.Series) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce")
    span = values.max() - values.min()
    if pd.isna(span) or span == 0:
        return values.notna().astype(float)
    return (values - values.min()) / span


def main() -> None:
    base = pd.read_csv(TABLE / "ra_gene_preliminary_evidence_summary.csv")
    sc = pd.read_csv(TABLE / "ra_alphagenome_gene_rank.csv")
    specificity = pd.read_csv(TABLE / "ra_alphagenome_specificity_gene_rank.csv")

    integrated = base.merge(
        sc[
            [
                "gene_id",
                "gene_name",
                "max_abs_active",
                "max_abs_refractory",
                "max_abs_remission",
                "max_abs_healthy",
            ]
        ],
        left_on=["target_symbol", "target_id"],
        right_on=["gene_name", "gene_id"],
        how="left",
    )
    integrated = integrated.merge(
        specificity[
            [
                "gene_name",
                "max_active_specificity",
                "max_refractory_specificity",
                "max_remission_specificity",
                "max_healthy_specificity",
                "max_active_effect",
            ]
        ],
        left_on="target_symbol",
        right_on="gene_name",
        how="left",
        suffixes=("", "_specificity"),
    )

    treatment = pd.read_csv(TABLE / "ra_candidate_treatment_response.csv")
    treatment_best = (
        treatment.sort_values("p_value")
        .drop_duplicates("gene")
        .rename(
            columns={
                "gene": "treatment_gene",
                "celltype": "treatment_celltype",
                "drug": "treatment_drug",
                "mean_after_minus_before_log2cpm": "treatment_delta",
                "p_value": "treatment_p",
                "fdr": "treatment_fdr",
            }
        )
    )
    integrated = integrated.merge(
        treatment_best[
            [
                "treatment_gene",
                "treatment_celltype",
                "treatment_drug",
                "treatment_delta",
                "treatment_p",
                "treatment_fdr",
            ]
        ],
        left_on="target_symbol",
        right_on="treatment_gene",
        how="left",
    )

    atac_map = pd.read_csv(TABLE / "ra_candidate_variant_synovial_peak_overlap.csv")
    l2g = pd.read_parquet(
        ROOT / "data" / "processed" / "open_targets_ra" / "l2g_predictions.parquet"
    )
    atac_gene = (
        atac_map.merge(l2g[["study_locus_id", "target_symbol"]], on="study_locus_id")
        .groupby("target_symbol", as_index=False)
        .agg(
            atac_exact_variants=("variant_id", "nunique"),
            atac_peaks=("peak_id", "nunique"),
        )
    )
    integrated = integrated.merge(atac_gene, on="target_symbol", how="left")
    integrated[["atac_exact_variants", "atac_peaks"]] = integrated[
        ["atac_exact_variants", "atac_peaks"]
    ].fillna(0)

    perturbation = pd.read_csv(
        TABLE / "perturbseq_gse327644_target_knockdown.csv"
    )
    perturbation = perturbation[perturbation["condition"].eq("Combined")].rename(
        columns={
            "target": "perturbseq_target",
            "mean_log2fc_vs_ntc": "perturbseq_self_log2fc",
            "p_value": "perturbseq_self_p",
            "fdr": "perturbseq_self_fdr",
        }
    )
    integrated = integrated.merge(
        perturbation[
            [
                "perturbseq_target",
                "perturbseq_self_log2fc",
                "perturbseq_self_p",
                "perturbseq_self_fdr",
            ]
        ],
        left_on="target_symbol",
        right_on="perturbseq_target",
        how="left",
    )
    perturb_de = pd.read_csv(
        TABLE / "perturbseq_gse327644_differential_summary.csv"
    )
    perturb_de = perturb_de[perturb_de["condition"].eq("Combined")].rename(
        columns={"target": "perturbseq_target"}
    )
    integrated = integrated.merge(
        perturb_de[
            [
                "perturbseq_target",
                "genes_tested",
                "fdr05_genes",
                "fdr05_abs05_genes",
            ]
        ],
        on="perturbseq_target",
        how="left",
    )
    perturb_paths = pd.read_csv(TABLE / "perturbseq_gse327644_pathway_effects.csv")
    path_count = (
        perturb_paths[perturb_paths["pathway_fdr"].lt(0.05)]
        .groupby("target", as_index=False)
        .agg(perturbseq_fdr05_pathways=("pathway", "nunique"))
        .rename(columns={"target": "perturbseq_target"})
    )
    integrated = integrated.merge(path_count, on="perturbseq_target", how="left")
    integrated[["perturbseq_fdr05_pathways", "fdr05_genes", "fdr05_abs05_genes"]] = (
        integrated[
            ["perturbseq_fdr05_pathways", "fdr05_genes", "fdr05_abs05_genes"]
        ].fillna(0)
    )

    integrated["genetics_support"] = integrated["max_l2g_score"].ge(0.80)
    alpha_threshold = integrated["max_abs_active"].quantile(0.90)
    integrated["alpha_support"] = integrated["max_abs_active"].ge(alpha_threshold)
    specificity_threshold = integrated["max_active_specificity"].quantile(0.75)
    integrated["specificity_support"] = integrated["max_active_specificity"].ge(
        specificity_threshold
    )
    integrated["state_support"] = integrated["best_state_p"].lt(0.05)
    integrated["crispr_support"] = integrated[
        ["crispr_TNF_z", "crispr_CD80_z"]
    ].abs().ge(0.50).any(axis=1)
    integrated["treatment_support"] = integrated["treatment_p"].lt(0.05)
    integrated["atac_support"] = integrated["atac_exact_variants"].gt(0)
    integrated["perturbseq_support"] = (
        integrated["perturbseq_self_log2fc"].lt(0)
        & integrated["perturbseq_self_fdr"].lt(0.10)
    )
    integrated["perturbseq_pathway_support"] = integrated[
        "perturbseq_fdr05_pathways"
    ].gt(0)

    flags = [
        "genetics_support",
        "alpha_support",
        "specificity_support",
        "state_support",
        "crispr_support",
        "treatment_support",
        "atac_support",
        "perturbseq_support",
        "perturbseq_pathway_support",
    ]
    integrated["support_layers"] = integrated[flags].sum(axis=1)

    integrated["genetics_rank_score"] = minmax(integrated["max_l2g_score"])
    integrated["alpha_rank_score"] = minmax(
        np.log1p(integrated["max_abs_active"].fillna(0) * 10_000)
    )
    integrated["specificity_rank_score"] = minmax(
        integrated["max_active_specificity"].fillna(0)
    )
    integrated["state_rank_score"] = minmax(
        -np.log10(integrated["best_state_p"].clip(lower=1e-12).fillna(1))
    )
    integrated["crispr_rank_score"] = minmax(
        integrated[["crispr_TNF_z", "crispr_CD80_z"]]
        .abs()
        .max(axis=1)
        .fillna(0)
    )
    integrated["treatment_rank_score"] = minmax(
        -np.log10(integrated["treatment_p"].clip(lower=1e-12).fillna(1))
    )
    integrated["atac_rank_score"] = integrated["atac_support"].astype(float)
    integrated["perturbseq_rank_score"] = minmax(
        -np.log10(integrated["perturbseq_self_fdr"].clip(lower=1e-12).fillna(1))
        * integrated["perturbseq_self_log2fc"].lt(0).astype(float)
    )
    integrated["perturbseq_pathway_rank_score"] = minmax(
        integrated["perturbseq_fdr05_pathways"]
    )
    score_columns = [
        "genetics_rank_score",
        "alpha_rank_score",
        "specificity_rank_score",
        "state_rank_score",
        "crispr_rank_score",
        "treatment_rank_score",
        "atac_rank_score",
        "perturbseq_rank_score",
        "perturbseq_pathway_rank_score",
    ]
    integrated["preliminary_priority_score"] = integrated[score_columns].mean(axis=1)
    integrated = integrated.sort_values(
        ["support_layers", "preliminary_priority_score", "max_l2g_score"],
        ascending=False,
    ).reset_index(drop=True)
    integrated["preliminary_rank"] = np.arange(1, len(integrated) + 1)
    integrated.to_csv(TABLE / "ra_integrated_candidate_evidence.csv", index=False)

    columns = [
        "preliminary_rank",
        "target_symbol",
        "support_layers",
        "max_l2g_score",
        "max_abs_active",
        "max_active_specificity",
        "best_state_contrast",
        "best_state_p",
        "crispr_TNF_z",
        "crispr_CD80_z",
        "treatment_drug",
        "treatment_celltype",
        "treatment_delta",
        "treatment_p",
        "atac_exact_variants",
        "perturbseq_self_log2fc",
        "perturbseq_self_fdr",
        "fdr05_genes",
        "fdr05_abs05_genes",
        "perturbseq_fdr05_pathways",
        "preliminary_priority_score",
    ]
    print(integrated[columns].head(40).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
