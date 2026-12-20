from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from scipy.stats import ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
TABLE.mkdir(parents=True, exist_ok=True)


def bh_adjust(values: pd.Series) -> pd.Series:
    result = pd.Series(np.nan, index=values.index, dtype=float)
    mask = values.notna()
    if mask.any():
        result.loc[mask] = multipletests(values.loc[mask].astype(float), method="fdr_bh")[1]
    return result


def build_state_labels() -> pd.DataFrame:
    qc = pd.read_csv(TABLE / "etab8322_sample_qc.csv")
    response = qc["Characteristics[response to treatment]"].fillna("").astype(str)
    disease = qc["Characteristics[disease]"].fillna("").astype(str)
    labels = np.select(
        [
            disease.eq("normal"),
            response.str.contains("na", case=False, regex=False)
            & disease.eq("rheumatoid arthritis"),
            response.str.contains("resistant", case=False, regex=False),
            response.str.contains("remission", case=False, regex=False),
            disease.str.contains("undifferentiated", case=False, regex=False),
        ],
        [
            "healthy",
            "active",
            "refractory",
            "remission",
            "undifferentiated",
        ],
        default="other",
    )
    qc["state"] = labels
    qc.to_csv(TABLE / "etab8322_sample_qc_with_state.csv", index=False)
    return qc


def differential_expression(qc: pd.DataFrame) -> pd.DataFrame:
    expression = pd.read_parquet(
        PROCESSED / "ra_macrophage" / "etab8322_sample_pseudobulk_log2cpm.parquet"
    )
    counts = pd.read_parquet(
        PROCESSED / "ra_macrophage" / "etab8322_sample_pseudobulk_counts.parquet"
    )
    samples = qc.set_index("sample_key")
    sample_names = samples.index.tolist()
    x = expression.set_index("gene_id")[sample_names]
    raw = counts.set_index("gene_id")[sample_names]
    keep = raw.mean(axis=1) >= 10
    x = x.loc[keep]
    annotations = expression.set_index("gene_id")[["gene_symbol"]].loc[x.index]

    contrasts = {
        "active_vs_healthy": ("active", "healthy"),
        "refractory_vs_active": ("refractory", "active"),
        "remission_vs_active": ("remission", "active"),
        "refractory_vs_remission": ("refractory", "remission"),
    }
    results = []
    for contrast, (case, control) in contrasts.items():
        case_samples = samples.index[samples["state"].eq(case)].tolist()
        control_samples = samples.index[samples["state"].eq(control)].tolist()
        if not case_samples or not control_samples:
            continue
        case_values = x[case_samples]
        control_values = x[control_samples]
        stat = ttest_ind(
            case_values.to_numpy(),
            control_values.to_numpy(),
            axis=1,
            equal_var=False,
            nan_policy="omit",
        )
        frame = pd.DataFrame(
            {
                "gene_id": x.index,
                "gene_symbol": annotations["gene_symbol"].values,
                "contrast": contrast,
                "case_state": case,
                "control_state": control,
                "case_n": len(case_samples),
                "control_n": len(control_samples),
                "mean_case_log2cpm": case_values.mean(axis=1).values,
                "mean_control_log2cpm": control_values.mean(axis=1).values,
                "delta_log2cpm": (
                    case_values.mean(axis=1) - control_values.mean(axis=1)
                ).values,
                "t_statistic": stat.statistic,
                "p_value": stat.pvalue,
            }
        )
        frame["fdr"] = bh_adjust(frame["p_value"])
        results.append(frame)
    out = pd.concat(results, ignore_index=True)
    out.to_csv(TABLE / "etab8322_synovial_macrophage_state_de.csv", index=False)
    return out


def merge_l2g_state_evidence(de: pd.DataFrame) -> pd.DataFrame:
    l2g = pd.read_parquet(PROCESSED / "open_targets_ra" / "l2g_predictions.parquet")
    candidate = (
        l2g.groupby("target_symbol", as_index=False)
        .agg(
            max_l2g_score=("l2g_score", "max"),
            n_l2g_loci=("study_locus_id", "nunique"),
            target_id=("target_id", "first"),
        )
        .query("max_l2g_score >= 0.50")
    )
    state = de[de["gene_symbol"].isin(candidate["target_symbol"])].merge(
        candidate, left_on="gene_symbol", right_on="target_symbol", how="left"
    )
    state.to_csv(TABLE / "ra_candidate_gene_macrophage_state_evidence.csv", index=False)
    return state


def crispr_endpoint(path: Path, endpoint: str) -> pd.DataFrame:
    with gzip.open(path, "rt") as handle:
        frame = pd.read_csv(handle, sep="\t")
    high = [x for x in frame.columns if x.lower().endswith("_high")]
    low = [x for x in frame.columns if x.lower().endswith("_low")]
    if len(high) != len(low) or not high:
        raise RuntimeError(f"{path.name}: cannot pair high/low columns")
    donor_effects = []
    for hi, lo in zip(high, low):
        donor_effects.append(np.log2((frame[hi] + 1) / (frame[lo] + 1)))
    effect = pd.concat(donor_effects, axis=1).mean(axis=1)
    frame = frame[["sgRNA", "Gene"]].copy()
    frame["guide_effect"] = effect
    control = frame.loc[frame["Gene"].eq("Non-Targeting Control"), "guide_effect"]
    control_center = float(control.median()) if len(control) else 0.0
    control_sd = float(control.std(ddof=1)) if len(control) > 1 else np.nan
    gene = (
        frame.groupby("Gene", as_index=False)
        .agg(
            n_guides=("sgRNA", "nunique"),
            median_log2_high_low=("guide_effect", "median"),
            mean_log2_high_low=("guide_effect", "mean"),
        )
    )
    gene["effect_vs_nt_median"] = gene["median_log2_high_low"] - control_center
    gene["z_vs_nt"] = gene["effect_vs_nt_median"] / control_sd if control_sd else np.nan
    gene["endpoint"] = endpoint
    return gene


def build_crispr_evidence() -> pd.DataFrame:
    tnf = crispr_endpoint(RAW / "GSE327124" / "GSE327124_TNF.count.txt.gz", "TNF")
    cd80 = crispr_endpoint(
        RAW / "GSE327124" / "GSE327124_CD80_TF_all_donors.count.txt.gz", "CD80"
    )
    combined = pd.concat([tnf, cd80], ignore_index=True)
    combined.to_csv(TABLE / "gse327124_gene_level_crispr_effects.csv", index=False)
    l2g = pd.read_parquet(PROCESSED / "open_targets_ra" / "l2g_predictions.parquet")
    candidate_symbols = l2g.loc[l2g["l2g_score"] >= 0.50, "target_symbol"].unique()
    candidate = combined[combined["Gene"].isin(candidate_symbols)].copy()
    candidate.to_csv(TABLE / "ra_candidate_gene_crispr_evidence.csv", index=False)
    return combined


def summarize_gse243917_states() -> pd.DataFrame:
    matrix = pd.read_parquet(
        PROCESSED / "ra_macrophage" / "gse243917_myeloid_state_mean_expression.parquet"
    )
    mean_by_subtype = matrix.groupby("ct_subtype").mean(numeric_only=True)
    mean_by_subtype.to_csv(TABLE / "gse243917_state_mean_by_subtype.csv")

    markers = ["MERTK", "TREM2", "LYVE1", "SPP1", "CD68", "C1QA", "IL1B", "SELENOP", "FCN1"]
    present = [x for x in markers if x in mean_by_subtype.columns]
    marker_summary = mean_by_subtype[present].copy()
    marker_summary.to_csv(TABLE / "gse243917_marker_mean_by_subtype.csv")
    return marker_summary


def main() -> None:
    qc = build_state_labels()
    de = differential_expression(qc)
    state_evidence = merge_l2g_state_evidence(de)
    crispr = build_crispr_evidence()
    marker_summary = summarize_gse243917_states()

    summary_rows = []
    for state, frame in qc.groupby("state"):
        summary_rows.append(
            {
                "state": state,
                "samples": frame["sample_key"].nunique(),
                "cells": int(frame["cells"].sum()),
                "total_umi": int(frame["total_umi"].sum()),
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(TABLE / "ra_macrophage_state_summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)
    print(
        f"DE rows={len(de)}, candidate state rows={len(state_evidence)}, "
        f"CRISPR genes={crispr['Gene'].nunique()}, marker subtypes={len(marker_summary)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
