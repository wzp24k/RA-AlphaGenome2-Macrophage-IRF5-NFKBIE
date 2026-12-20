from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import mannwhitneyu, rankdata, spearmanr
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE89408"
TABLE = ROOT / "results" / "tables"
PROCESSED = ROOT / "data" / "processed" / "independent_synovial"
CANDIDATES = ["IRF5", "NFKBIE", "TYK2", "TNFAIP3"]
MACROPHAGE_GENES = [
    "CD68",
    "C1QA",
    "C1QB",
    "C1QC",
    "CSF1R",
    "MRC1",
    "MS4A4A",
    "LYZ",
    "TYROBP",
    "AIF1",
    "ITGAM",
    "FCGR3A",
]


def parse_series_metadata() -> pd.DataFrame:
    path = RAW / "GSE89408_series_matrix.txt.gz"
    titles: list[str] | None = None
    accessions: list[str] | None = None
    characteristics: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!Sample_title"):
                titles = [value.strip('"') for value in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                accessions = [
                    value.strip('"') for value in line.rstrip().split("\t")[1:]
                ]
            elif line.startswith("!Sample_characteristics_ch1"):
                values = [
                    value.strip('"') for value in line.rstrip().split("\t")[1:]
                ]
                key = values[0].split(":", 1)[0].strip()
                characteristics[key] = [
                    value.split(":", 1)[1].strip()
                    if ":" in value
                    else value
                    for value in values
                ]
    if titles is None or accessions is None or len(titles) != len(accessions):
        raise RuntimeError("Could not parse GSE89408 sample metadata.")
    metadata = pd.DataFrame({"sample_title": titles, "gsm": accessions})
    for key, values in characteristics.items():
        if len(values) == len(metadata):
            metadata[key] = values
    return metadata


def disease_group(value: str) -> str:
    normalized = str(value).strip().lower()
    if "rheumatoid" in normalized:
        return "RA"
    if "osteoarthritis" in normalized:
        return "OA"
    if normalized in {"normal", "healthy", "control"}:
        return "Normal"
    return "Other"


def expected_matrix_name(title: str) -> str:
    normalized = str(title).strip().lower()
    if normalized.startswith("healthy tissue"):
        prefix = "normal"
    elif normalized.startswith("osteoarthritis tissue"):
        prefix = "OA"
    elif normalized.startswith("rheumatoid arthritis tissue"):
        prefix = "RA"
    elif normalized.startswith("undifferentiated arthritis tissue"):
        prefix = "undiff"
    elif normalized.startswith("arthralgia tissue"):
        prefix = "AG"
    else:
        raise ValueError(f"Unrecognized GSE89408 sample title: {title}")
    index = normalized.rsplit(" ", 1)[-1]
    return f"{prefix}_tissue_{index}"


def load_expression() -> pd.DataFrame:
    path = RAW / "GSE89408_GEO_count_matrix_rename.txt.gz"
    matrix = pd.read_csv(path, sep="\t", index_col=0)
    matrix.index = matrix.index.astype(str)
    matrix = matrix.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    matrix = matrix.groupby(matrix.index.str.split(":").str[0]).sum()
    library = matrix.sum(axis=0)
    cpm = matrix.div(library, axis=1) * 1_000_000
    return np.log2(cpm + 1)


def zscore(values: pd.Series) -> pd.Series:
    std = values.std(ddof=0)
    return (values - values.mean()) / std if std > 0 else values * 0


def adjusted_model(
    data: pd.DataFrame,
    gene: str,
    comparison: str,
    control_groups: list[str],
) -> dict[str, float | int | str]:
    subset = data[data["group"].isin(["RA", *control_groups])].copy()
    subset["is_ra"] = subset["group"].eq("RA").astype(int)
    columns = ["gene_value", "is_ra", "age", "male", "macrophage_score"]
    subset["gene_value"] = subset[gene]
    subset = subset[columns].dropna()
    design = sm.add_constant(subset[["is_ra", "age", "male", "macrophage_score"]])
    fit = sm.OLS(subset["gene_value"], design).fit(cov_type="HC3")
    ra_values = subset.loc[subset["is_ra"].eq(1), "gene_value"]
    control_values = subset.loc[subset["is_ra"].eq(0), "gene_value"]
    mann_whitney = mannwhitneyu(
        ra_values, control_values, alternative="two-sided"
    )
    return {
        "gene": gene,
        "comparison": comparison,
        "n_ra": int(subset["is_ra"].sum()),
        "n_control": int((1 - subset["is_ra"]).sum()),
        "adjusted_ra_beta_log2cpm": float(fit.params["is_ra"]),
        "adjusted_ra_se": float(fit.bse["is_ra"]),
        "adjusted_ra_p": float(fit.pvalues["is_ra"]),
        "macrophage_score_beta": float(fit.params["macrophage_score"]),
        "macrophage_score_p": float(fit.pvalues["macrophage_score"]),
        "unadjusted_median_difference": float(
            ra_values.median() - control_values.median()
        ),
        "unadjusted_mannwhitney_p": float(mann_whitney.pvalue),
    }


def ra_subgroup_model(
    data: pd.DataFrame,
    gene: str,
    subgroup_name: str,
    indicator_name: str,
) -> dict[str, float | int | str]:
    subset = data[data["group"].eq("RA")].copy()
    subset["gene_value"] = subset[gene]
    columns = ["gene_value", indicator_name, "age", "male", "macrophage_score"]
    subset = subset[columns].dropna()
    design = sm.add_constant(
        subset[[indicator_name, "age", "male", "macrophage_score"]]
    )
    fit = sm.OLS(subset["gene_value"], design).fit(cov_type="HC3")
    return {
        "gene": gene,
        "subgroup_model": subgroup_name,
        "n_ra": len(subset),
        "beta": float(fit.params[indicator_name]),
        "se": float(fit.bse[indicator_name]),
        "p_value": float(fit.pvalues[indicator_name]),
    }


def main() -> None:
    TABLE.mkdir(parents=True, exist_ok=True)
    PROCESSED.mkdir(parents=True, exist_ok=True)
    metadata = parse_series_metadata()
    expression = load_expression()
    if expression.shape[1] != len(metadata):
        raise RuntimeError(
            f"GSE89408 matrix has {expression.shape[1]} samples but metadata "
            f"has {len(metadata)}."
        )
    expected_names = metadata["sample_title"].map(expected_matrix_name).tolist()
    if expected_names != expression.columns.tolist():
        raise RuntimeError("GSE89408 metadata and matrix sample order differ.")
    metadata["matrix_sample"] = expression.columns
    metadata["group"] = metadata["disease"].map(disease_group)
    metadata["age"] = pd.to_numeric(metadata["age"], errors="coerce")
    metadata["male"] = metadata["Sex"].map(
        {"M": 1.0, "F": 0.0}
    )
    metadata["established_ra"] = metadata["disease"].eq(
        "Rheumatoid arthritis (established)"
    ).astype(float)
    metadata["acpa_positive"] = metadata["acpa positivity"].eq(
        "Positive"
    ).astype(float)

    markers = [gene for gene in MACROPHAGE_GENES if gene in expression.index]
    marker_scores = pd.concat(
        [zscore(expression.loc[gene]) for gene in markers], axis=1
    )
    metadata["macrophage_score"] = marker_scores.mean(axis=1).reindex(
        metadata["matrix_sample"]
    ).to_numpy()
    for gene in CANDIDATES:
        if gene not in expression.index:
            raise RuntimeError(f"{gene} is not present in GSE89408.")
        metadata[gene] = (
            expression.loc[gene].reindex(metadata["matrix_sample"]).to_numpy()
        )

    metadata.to_csv(
        TABLE / "gse89408_independent_synovial_sample_metadata.csv",
        index=False,
    )
    expression.loc[CANDIDATES + markers].reset_index().rename(
        columns={"index": "gene_symbol"}
    ).to_csv(
        TABLE / "gse89408_candidate_macrophage_expression.csv",
        index=False,
    )
    metadata[["matrix_sample", "group", *CANDIDATES, "macrophage_score"]].to_parquet(
        PROCESSED / "gse89408_candidate_macrophage_expression.parquet",
        index=False,
    )

    group_rows = []
    for group, frame in metadata.groupby("group"):
        for gene in CANDIDATES:
            values = frame[gene].dropna()
            group_rows.append(
                {
                    "group": group,
                    "gene": gene,
                    "samples": len(values),
                    "mean_log2cpm": values.mean(),
                    "median_log2cpm": values.median(),
                }
            )
    pd.DataFrame(group_rows).to_csv(
        TABLE / "gse89408_candidate_expression_by_group.csv",
        index=False,
    )

    model_rows = []
    for gene in CANDIDATES:
        for comparison, controls in [
            ("RA_vs_Normal", ["Normal"]),
            ("RA_vs_OA", ["OA"]),
            ("RA_vs_NonRA_controls", ["Normal", "OA"]),
        ]:
            model_rows.append(
                adjusted_model(
                    data=metadata,
                    gene=gene,
                    comparison=comparison,
                    control_groups=controls,
                )
            )
    models = pd.DataFrame(model_rows)
    models["adjusted_ra_fdr"] = multipletests(
        models["adjusted_ra_p"], method="fdr_bh"
    )[1]
    models.to_csv(
        TABLE / "gse89408_ra_vs_control_adjusted_models.csv",
        index=False,
    )

    correlation_rows = []
    for gene in CANDIDATES:
        for label, frame in [
            ("All_samples", metadata),
            ("RA_only", metadata[metadata["group"].eq("RA")]),
        ]:
            subset = frame[[gene, "macrophage_score"]].dropna()
            rho = spearmanr(
                subset[gene], subset["macrophage_score"], nan_policy="omit"
            )
            correlation_rows.append(
                {
                    "gene": gene,
                    "subset": label,
                    "samples": len(subset),
                    "spearman_rho_with_macrophage_score": float(rho.statistic),
                    "spearman_p": float(rho.pvalue),
                }
            )
    correlations = pd.DataFrame(correlation_rows)
    correlations["fdr"] = multipletests(
        correlations["spearman_p"], method="fdr_bh"
    )[1]
    correlations.to_csv(
        TABLE / "gse89408_candidate_macrophage_correlations.csv",
        index=False,
    )

    ra = metadata[metadata["group"].eq("RA")]
    subgroup_correlations = []
    for subgroup, frame in [
        ("Early_RA", ra[ra["disease"].eq("Rheumatoid arthritis (early)")]),
        (
            "Established_RA",
            ra[ra["disease"].eq("Rheumatoid arthritis (established)")],
        ),
        ("ACPA_positive_RA", ra[ra["acpa positivity"].eq("Positive")]),
        ("ACPA_negative_RA", ra[ra["acpa positivity"].eq("Negative")]),
    ]:
        for gene in CANDIDATES:
            subset = frame[[gene, "macrophage_score"]].dropna()
            rho = spearmanr(
                subset[gene], subset["macrophage_score"], nan_policy="omit"
            )
            subgroup_correlations.append(
                {
                    "subgroup": subgroup,
                    "gene": gene,
                    "samples": len(subset),
                    "spearman_rho_with_macrophage_score": float(rho.statistic),
                    "spearman_p": float(rho.pvalue),
                }
            )
    subgroup_correlations = pd.DataFrame(subgroup_correlations)
    subgroup_correlations["fdr"] = multipletests(
        subgroup_correlations["spearman_p"], method="fdr_bh"
    )[1]
    subgroup_correlations.to_csv(
        TABLE / "gse89408_ra_subgroup_macrophage_correlations.csv",
        index=False,
    )

    subgroup_models = pd.DataFrame(
        [
            ra_subgroup_model(
                metadata,
                gene,
                subgroup_name,
                indicator_name,
            )
            for gene in CANDIDATES
            for subgroup_name, indicator_name in [
                ("Established_vs_early_RA", "established_ra"),
                ("ACPA_positive_vs_negative_RA", "acpa_positive"),
            ]
        ]
    )
    subgroup_models["fdr"] = multipletests(
        subgroup_models["p_value"], method="fdr_bh"
    )[1]
    subgroup_models.to_csv(
        TABLE / "gse89408_ra_stage_acpa_models.csv",
        index=False,
    )

    print(metadata["group"].value_counts().to_string(), flush=True)
    print(models.to_string(index=False), flush=True)
    print(correlations.to_string(index=False), flush=True)
    print(subgroup_correlations.to_string(index=False), flush=True)
    print(subgroup_models.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
