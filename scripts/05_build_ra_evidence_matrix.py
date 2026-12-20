from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"


def main() -> None:
    l2g = pd.read_parquet(PROCESSED / "open_targets_ra" / "l2g_predictions.parquet")
    credible = pd.read_parquet(PROCESSED / "open_targets_ra" / "credible_sets.parquet")
    state = pd.read_csv(TABLE / "ra_candidate_gene_macrophage_state_evidence.csv")
    crispr = pd.read_csv(TABLE / "ra_candidate_gene_crispr_evidence.csv")

    locus_target = (
        l2g.sort_values("l2g_score", ascending=False)
        .drop_duplicates(["study_locus_id", "target_symbol"])
        .merge(
            credible[
                [
                    "study_locus_id",
                    "study_id",
                    "chromosome",
                    "locus_start",
                    "locus_end",
                    "lead_variant_id",
                    "lead_rsid",
                    "lead_consequence",
                    "purity_mean_r2",
                    "variant_count_in_locus",
                ]
            ],
            on="study_locus_id",
            how="left",
        )
    )

    state_best = (
        state.assign(abs_delta=state["delta_log2cpm"].abs())
        .sort_values(["gene_symbol", "p_value", "abs_delta"], ascending=[True, True, False])
        .drop_duplicates("gene_symbol")
    )
    state_best = state_best[
        [
            "gene_symbol",
            "target_symbol",
            "contrast",
            "delta_log2cpm",
            "p_value",
            "fdr",
            "mean_case_log2cpm",
            "mean_control_log2cpm",
            "case_n",
            "control_n",
        ]
    ].rename(
        columns={
            "contrast": "best_state_contrast",
            "delta_log2cpm": "best_state_delta_log2cpm",
            "p_value": "best_state_p",
            "fdr": "best_state_fdr",
        }
    )

    crispr_wide = crispr.pivot_table(
        index="Gene",
        columns="endpoint",
        values=["median_log2_high_low", "z_vs_nt", "n_guides"],
        aggfunc="first",
    )
    crispr_wide.columns = [f"crispr_{endpoint}_{metric}" for metric, endpoint in crispr_wide.columns]
    crispr_wide = crispr_wide.reset_index().rename(columns={"Gene": "target_symbol"})

    evidence = (
        locus_target.merge(state_best, on="target_symbol", how="left")
        .merge(crispr_wide, on="target_symbol", how="left")
    )
    evidence["state_support"] = evidence["best_state_p"].lt(0.05)
    evidence["crispr_support"] = evidence[
        ["crispr_TNF_z_vs_nt", "crispr_CD80_z_vs_nt"]
    ].abs().ge(0.5).any(axis=1)
    evidence["l2g_support"] = evidence["l2g_score"].ge(0.50)
    evidence["preliminary_support_layers"] = (
        evidence[["l2g_support", "state_support", "crispr_support"]].sum(axis=1)
    )

    evidence.to_csv(TABLE / "ra_l2g_preliminary_evidence_matrix.csv", index=False)

    gene = (
        evidence.groupby("target_symbol", as_index=False)
        .agg(
            target_id=("target_id", "first"),
            max_l2g_score=("l2g_score", "max"),
            n_loci=("study_locus_id", "nunique"),
            best_state_p=("best_state_p", "min"),
            best_state_contrast=("best_state_contrast", "first"),
            best_state_delta_log2cpm=("best_state_delta_log2cpm", "first"),
            crispr_TNF_z=("crispr_TNF_z_vs_nt", "first"),
            crispr_CD80_z=("crispr_CD80_z_vs_nt", "first"),
        )
        .sort_values(["max_l2g_score", "n_loci"], ascending=False)
    )
    gene["state_nominal"] = gene["best_state_p"].lt(0.05)
    gene["crispr_nominal"] = gene[["crispr_TNF_z", "crispr_CD80_z"]].abs().ge(0.5).any(axis=1)
    gene["preliminary_layers"] = (
        gene["max_l2g_score"].ge(0.50).astype(int)
        + gene["state_nominal"].astype(int)
        + gene["crispr_nominal"].astype(int)
    )
    gene.to_csv(TABLE / "ra_gene_preliminary_evidence_summary.csv", index=False)

    multi_layer = gene[gene["preliminary_layers"] >= 2].copy()
    multi_layer.to_csv(TABLE / "ra_genes_for_alpha_genome_scoring.csv", index=False)
    print(
        f"variant-target rows={len(evidence)}, genes={gene['target_symbol'].nunique()}, "
        f"multi-layer genes={len(multi_layer)}",
        flush=True,
    )
    print(
        multi_layer.head(30).to_string(index=False).encode("ascii", "replace").decode(),
        flush=True,
    )


if __name__ == "__main__":
    main()
