from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr
from scipy.stats import spearmanr, ttest_1samp, ttest_rel, wilcoxon


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "3dst_spatial"
TABLE = ROOT / "results" / "tables"
GENES = ["IRF5", "NFKBIE"]
MACROPHAGE_GENES = [
    "CD68",
    "C1QA",
    "C1QB",
    "C1QC",
    "MERTK",
    "CD163",
    "CSF1R",
    "FCGR3A",
    "LYZ",
    "SPP1",
    "APOE",
    "TREM2",
]


def spot_key(value: str) -> str | None:
    match = re.search(r"(\d+)[_-](\d+)$", str(value))
    return f"{match.group(1)}_{match.group(2)}" if match else None


def section_rows() -> list[tuple[str, int]]:
    rows = []
    for path in RAW.glob("*_norm.exp.values.*"):
        match = re.fullmatch(r"(RA\d+)_norm\.exp\.values\.(\d+)", path.name)
        if match:
            rows.append((match.group(1), int(match.group(2))))
    return sorted(rows)


def zscore(values: pd.Series) -> pd.Series:
    std = values.std(ddof=0)
    if not std or np.isnan(std):
        return pd.Series(0.0, index=values.index)
    return (values - values.mean()) / std


def main() -> None:
    section_stats = []
    spot_tables = []
    for sample, index in section_rows():
        matrix_path = RAW / f"{sample}_norm.exp.values.{index}"
        annotation_path = RAW / f"{sample}_{index}_annotations.txt"
        parsed = pyreadr.read_r(matrix_path)
        matrix = next(iter(parsed.values()))
        matrix.index = matrix.index.astype(str)
        available_markers = [gene for gene in MACROPHAGE_GENES if gene in matrix.index]
        if len(available_markers) < 3:
            continue
        marker_zscores = pd.concat(
            [zscore(matrix.loc[gene].astype(float)) for gene in available_markers],
            axis=1,
        )
        macrophage_score = marker_zscores.mean(axis=1)
        spots = pd.DataFrame(
            {
                "sample": sample,
                "section": index,
                "spot": [spot_key(value) for value in matrix.columns],
                "macrophage_score": macrophage_score.values,
            }
        )
        for gene in GENES:
            spots[gene] = matrix.loc[gene].astype(float).values if gene in matrix.index else np.nan

        annotations = pd.read_csv(annotation_path, sep="\t")
        annotations["spot"] = annotations["x_y"].map(spot_key)
        annotations["is_infiltrate"] = annotations["value"].astype(str).str.contains(
            "Infiltrate", case=False, na=False
        )
        annotations["is_stroma"] = annotations["value"].astype(str).str.contains(
            "Synovial stroma", case=False, na=False
        )
        spots = spots.merge(
            annotations[
                [
                    column
                    for column in [
                        "spot",
                        "value",
                        "is_infiltrate",
                        "is_stroma",
                        "x",
                        "y",
                    ]
                    if column in annotations.columns
                ]
            ],
            on="spot",
            how="left",
        )
        spots = spots.dropna(subset=["spot"])
        spots["is_infiltrate"] = spots["is_infiltrate"].fillna(False).astype(bool)
        spots["is_stroma"] = spots["is_stroma"].fillna(False).astype(bool)
        spot_tables.append(spots)

        high_cut = spots["macrophage_score"].quantile(0.75)
        low_cut = spots["macrophage_score"].quantile(0.25)
        high = spots["macrophage_score"].ge(high_cut)
        low = spots["macrophage_score"].le(low_cut)
        for gene in GENES:
            if gene not in spots or spots[gene].notna().sum() < 20:
                continue
            rho = spearmanr(
                spots[gene], spots["macrophage_score"], nan_policy="omit"
            ).statistic
            high_values = spots.loc[high, gene].dropna()
            low_values = spots.loc[low, gene].dropna()
            high_mean = high_values.mean() if len(high_values) else np.nan
            low_mean = low_values.mean() if len(low_values) else np.nan
            infiltrate_values = spots.loc[spots["is_infiltrate"], gene].dropna()
            other_values = spots.loc[~spots["is_infiltrate"], gene].dropna()
            section_stats.append(
                {
                    "sample": sample,
                    "section": index,
                    "gene": gene,
                    "spots": int(spots[gene].notna().sum()),
                    "macrophage_spearman": rho,
                    "high_macrophage_mean": high_mean,
                    "low_macrophage_mean": low_mean,
                    "high_minus_low": high_mean - low_mean,
                    "infiltrate_mean": infiltrate_values.mean(),
                    "other_mean": other_values.mean(),
                    "infiltrate_minus_other": infiltrate_values.mean()
                    - other_values.mean(),
                }
            )

    section_frame = pd.DataFrame(section_stats)
    section_frame.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_spatial_section_stats.csv", index=False
    )
    all_spots = pd.concat(spot_tables, ignore_index=True)
    all_spots.to_parquet(
        ROOT / "data" / "processed" / "ra_3dst_spatial_irf5_nfkbie_spots.parquet",
        index=False,
    )

    donor_frame = (
        section_frame.groupby(["sample", "gene"], as_index=False)
        .agg(
            sections=("section", "nunique"),
            macrophage_spearman=("macrophage_spearman", "mean"),
            high_minus_low=("high_minus_low", "mean"),
            infiltrate_minus_other=("infiltrate_minus_other", "mean"),
        )
    )
    donor_frame.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_spatial_by_donor.csv", index=False
    )

    summary = []
    for gene, frame in donor_frame.groupby("gene"):
        row = {
            "gene": gene,
            "donors": len(frame),
            "positive_macrophage_correlation_donors": int(
                frame["macrophage_spearman"].gt(0).sum()
            ),
            "mean_macrophage_spearman": frame["macrophage_spearman"].mean(),
            "macrophage_spearman_p": ttest_1samp(
                frame["macrophage_spearman"], 0
            ).pvalue
            if len(frame) >= 2
            else np.nan,
            "mean_high_minus_low": frame["high_minus_low"].mean(),
            "high_minus_low_p": ttest_1samp(frame["high_minus_low"], 0).pvalue
            if len(frame) >= 2
            else np.nan,
            "positive_infiltrate_donors": int(
                frame["infiltrate_minus_other"].gt(0).sum()
            ),
            "mean_infiltrate_minus_other": frame[
                "infiltrate_minus_other"
            ].mean(),
            "infiltrate_minus_other_p": ttest_1samp(
                frame["infiltrate_minus_other"], 0
            ).pvalue
            if len(frame) >= 2
            else np.nan,
        }
        summary.append(row)
    summary_frame = pd.DataFrame(summary)
    summary_frame.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_spatial_donor_summary.csv", index=False
    )

    summary = []
    for gene, frame in section_frame.groupby("gene"):
        frame = frame.dropna(subset=["high_minus_low", "macrophage_spearman"])
        row = {
            "gene": gene,
            "sections": len(frame),
            "positive_macrophage_correlation": int(
                frame["macrophage_spearman"].gt(0).sum()
            ),
            "median_macrophage_spearman": frame["macrophage_spearman"].median(),
            "mean_high_minus_low": frame["high_minus_low"].mean(),
            "high_minus_low_p": ttest_rel(
                frame["high_macrophage_mean"], frame["low_macrophage_mean"]
            ).pvalue
            if len(frame) >= 2
            else np.nan,
        }
        valid_inf = frame.dropna(subset=["infiltrate_minus_other"])
        row["mean_infiltrate_minus_other"] = valid_inf[
            "infiltrate_minus_other"
        ].mean()
        row["infiltrate_positive_sections"] = int(
            valid_inf["infiltrate_minus_other"].gt(0).sum()
        )
        row["infiltrate_negative_sections"] = int(
            valid_inf["infiltrate_minus_other"].lt(0).sum()
        )
        summary.append(row)
    summary_frame = pd.DataFrame(summary)
    summary_frame.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_spatial_summary.csv", index=False
    )
    print(summary_frame.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
