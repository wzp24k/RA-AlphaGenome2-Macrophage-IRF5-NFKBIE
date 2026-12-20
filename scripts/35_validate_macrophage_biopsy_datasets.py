from __future__ import annotations

import gzip
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, wilcoxon
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLE = ROOT / "results" / "tables"
PROCESSED = ROOT / "data" / "processed" / "independent_synovial"
CANDIDATES = ["IRF5", "NFKBIE", "TYK2", "TNFAIP3"]
MARKERS = ["CD68", "MRC1", "CD163", "C1QA", "SPP1", "IL1B"]


def parse_series_metadata(path: Path) -> pd.DataFrame:
    titles: list[str] = []
    accessions: list[str] = []
    characteristics: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!Sample_title"):
                titles = [
                    value.strip('"') for value in line.rstrip().split("\t")[1:]
                ]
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
                    value.split(":", 1)[1].strip() if ":" in value else value
                    for value in values
                ]
    if not titles or len(titles) != len(accessions):
        raise RuntimeError(f"Could not parse metadata from {path}.")
    metadata = pd.DataFrame({"title": titles, "gsm": accessions})
    for key, values in characteristics.items():
        if len(values) == len(metadata):
            metadata[key] = values
    return metadata


def gene_mapping() -> pd.Series:
    path = (
        RAW
        / "GSE314080"
        / "GSE314080_RA_SynovialBiopsy_MACS_RNAseq_Rerun2021_"
        "final_count_GEO.txt.gz"
    )
    mapping = pd.read_csv(
        path,
        sep="\t",
        index_col=0,
        usecols=[0, 1],
    )["Gene_Symbol"].astype(str)
    return mapping


def normalize_counts(
    matrix: pd.DataFrame,
    mapping: pd.Series,
) -> pd.DataFrame:
    numeric = matrix.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    fallback = pd.Series(numeric.index.astype(str), index=numeric.index)
    symbols = mapping.reindex(numeric.index)
    symbols = symbols.fillna(fallback).astype(str)
    numeric = numeric.groupby(symbols).sum()
    cpm = numeric.div(numeric.sum(axis=0), axis=1) * 1_000_000
    return np.log2(cpm + 1)


def load_gse314078(mapping: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    path = RAW / "GSE314078" / "GSE314078_WT.htseq.counts_GEO.txt.gz"
    matrix = pd.read_csv(path, sep="\t", index_col=0)
    expression = normalize_counts(matrix.iloc[:, 5:], mapping)
    metadata = parse_series_metadata(
        RAW / "GSE314078" / "GSE314078_series_matrix.txt.gz"
    )
    if expression.shape[1] != len(metadata):
        raise RuntimeError("GSE314078 metadata and matrix sample counts differ.")
    metadata["matrix_sample"] = expression.columns
    metadata["dataset"] = "GSE314078_whole_tissue"
    metadata["patient"] = metadata["title"].str.extract(r"Patient (\d+)")[0]
    metadata["is_ra"] = metadata["sample group"].eq("RA").astype(int)
    return expression, metadata


def load_gse314080(mapping: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    path = (
        RAW
        / "GSE314080"
        / "GSE314080_RA_SynovialBiopsy_MACS_RNAseq_Rerun2021_"
        "final_count_GEO.txt.gz"
    )
    matrix = pd.read_csv(path, sep="\t", index_col=0)
    expression = normalize_counts(matrix.iloc[:, 1:], mapping)
    metadata = parse_series_metadata(
        RAW / "GSE314080" / "GSE314080_series_matrix.txt.gz"
    )
    if expression.shape[1] != len(metadata):
        raise RuntimeError("GSE314080 metadata and matrix sample counts differ.")
    metadata["matrix_sample"] = expression.columns
    metadata["dataset"] = "GSE314080_sorted_macrophage"
    metadata["patient"] = metadata["title"].str.extract(r"Patient (\d+)")[0]
    metadata["is_ra"] = metadata["sample group"].eq("RA").astype(int)
    return expression, metadata


def add_expression_columns(
    metadata: pd.DataFrame,
    expression: pd.DataFrame,
) -> pd.DataFrame:
    output = metadata.copy()
    order = output["matrix_sample"].tolist()
    for gene in [*CANDIDATES, *MARKERS]:
        if gene in expression.index:
            output[gene] = expression.loc[gene].reindex(order).to_numpy()
    return output


def disease_model(
    metadata: pd.DataFrame,
    gene: str,
    formula_suffix: str,
) -> dict[str, object]:
    data = metadata[["is_ra", "batch", gene]].dropna().rename(
        columns={gene: "expression"}
    )
    formula = f"expression ~ is_ra{formula_suffix}"
    fit = smf.ols(formula, data=data).fit(cov_type="HC3")
    ra = data.loc[data["is_ra"].eq(1), "expression"]
    oa = data.loc[data["is_ra"].eq(0), "expression"]
    return {
        "gene": gene,
        "n_ra": len(ra),
        "n_oa": len(oa),
        "ra_mean_log2cpm": ra.mean(),
        "oa_mean_log2cpm": oa.mean(),
        "ra_minus_oa": ra.mean() - oa.mean(),
        "adjusted_ra_beta": fit.params["is_ra"],
        "adjusted_ra_se": fit.bse["is_ra"],
        "adjusted_ra_p": fit.pvalues["is_ra"],
    }


def paired_enrichment(
    whole_expression: pd.DataFrame,
    whole_metadata: pd.DataFrame,
    sorted_expression: pd.DataFrame,
    sorted_metadata: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for gene in [*CANDIDATES, *MARKERS]:
        if gene not in whole_expression.index or gene not in sorted_expression.index:
            continue
        differences = []
        patients = []
        for whole_index, row in whole_metadata.iterrows():
            match = sorted_metadata[
                sorted_metadata["patient"].eq(row["patient"])
                & sorted_metadata["sample group"].eq(row["sample group"])
            ]
            if len(match) != 1:
                continue
            sorted_index = match.index[0]
            differences.append(
                sorted_expression.iloc[:, sorted_index].loc[gene]
                - whole_expression.iloc[:, whole_index].loc[gene]
            )
            patients.append(f"{row['sample group']}{row['patient']}")
        differences = np.asarray(differences, dtype=float)
        rows.append(
            {
                "gene": gene,
                "pairs": len(differences),
                "patients": ",".join(patients),
                "mean_sorted_minus_whole_log2cpm": differences.mean(),
                "median_sorted_minus_whole_log2cpm": np.median(differences),
                "positive_pairs": int((differences > 0).sum()),
                "wilcoxon_p": wilcoxon(differences).pvalue,
            }
        )
    result = pd.DataFrame(rows)
    result["fdr"] = multipletests(result["wilcoxon_p"], method="fdr_bh")[1]
    return result


def load_gse246421(mapping: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    archive = RAW / "GSE246421" / "GSE246421_RAW.tar"
    metadata = parse_series_metadata(
        RAW / "GSE246421" / "GSE246421_series_matrix.txt.gz"
    )
    counts = {}
    with tarfile.open(archive) as handle:
        for member in handle.getmembers():
            if not member.isfile():
                continue
            gsm = member.name.split("_")[0]
            with gzip.GzipFile(fileobj=handle.extractfile(member)) as compressed:
                frame = pd.read_csv(
                    compressed,
                    sep="\t",
                    header=None,
                    index_col=0,
                )
            counts[gsm] = frame.sum(axis=1)
    matrix = pd.DataFrame(counts).reindex(columns=metadata["gsm"])
    expression = normalize_counts(matrix, mapping)
    metadata["matrix_sample"] = expression.columns
    metadata["patient"] = metadata["title"].str.extract(r"^(RA\d+)")[0]
    metadata["source"] = np.where(
        metadata["title"].str.contains("SFMC", regex=False),
        "synovial_fluid",
        "synovial_tissue",
    )
    metadata["subset"] = np.where(
        metadata["title"].str.contains(r"\+\+", regex=True),
        "CD206_positive_CD163_positive",
        "CD206_negative_CD163_negative",
    )
    return expression, metadata


def subset_paired_effects(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for gene in [*CANDIDATES, *MARKERS]:
        if gene not in expression.index:
            continue
        differences = []
        pairs = []
        for (patient, source), frame in metadata.groupby(["patient", "source"]):
            positive = frame[
                frame["subset"].eq("CD206_positive_CD163_positive")
            ]
            negative = frame[
                frame["subset"].eq("CD206_negative_CD163_negative")
            ]
            if len(positive) != 1 or len(negative) != 1:
                continue
            pos_index = positive.index[0]
            neg_index = negative.index[0]
            differences.append(
                expression.iloc[:, pos_index].loc[gene]
                - expression.iloc[:, neg_index].loc[gene]
            )
            pairs.append(f"{patient}:{source}")
        differences = np.asarray(differences, dtype=float)
        rows.append(
            {
                "gene": gene,
                "pairs": len(differences),
                "pairs_detail": ",".join(pairs),
                "mean_positive_minus_negative_log2cpm": differences.mean(),
                "positive_pairs": int((differences > 0).sum()),
                "wilcoxon_p": wilcoxon(differences).pvalue,
            }
        )
    result = pd.DataFrame(rows)
    result["fdr"] = multipletests(result["wilcoxon_p"], method="fdr_bh")[1]
    return result


def marker_correlations(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for candidate in CANDIDATES:
        if candidate not in expression.index:
            continue
        for marker in MARKERS:
            if marker not in expression.index:
                continue
            result = spearmanr(
                expression.loc[candidate],
                expression.loc[marker],
                nan_policy="omit",
            )
            rows.append(
                {
                    "candidate": candidate,
                    "marker": marker,
                    "samples": len(metadata),
                    "spearman_rho": result.statistic,
                    "p_value": result.pvalue,
                }
            )
    output = pd.DataFrame(rows)
    output["fdr"] = multipletests(output["p_value"], method="fdr_bh")[1]
    return output


def main() -> None:
    TABLE.mkdir(parents=True, exist_ok=True)
    PROCESSED.mkdir(parents=True, exist_ok=True)
    mapping = gene_mapping()

    whole_expression, whole_metadata = load_gse314078(mapping)
    sorted_expression, sorted_metadata = load_gse314080(mapping)
    whole_metadata = add_expression_columns(whole_metadata, whole_expression)
    sorted_metadata = add_expression_columns(sorted_metadata, sorted_expression)
    combined = pd.concat(
        [whole_metadata, sorted_metadata], ignore_index=True
    )
    combined.to_csv(
        TABLE / "gse314078_080_macrophage_biopsy_sample_expression.csv",
        index=False,
    )
    combined[
        [
            "dataset",
            "matrix_sample",
            "patient",
            "sample group",
            "batch",
            *CANDIDATES,
        ]
    ].to_parquet(
        PROCESSED / "gse314078_080_candidate_expression.parquet",
        index=False,
    )

    whole_models = pd.DataFrame(
        [
            disease_model(whole_metadata, gene, "")
            for gene in [*CANDIDATES, *MARKERS]
            if gene in whole_metadata
        ]
    )
    whole_models["fdr"] = multipletests(
        whole_models["adjusted_ra_p"], method="fdr_bh"
    )[1]
    whole_models.to_csv(
        TABLE / "gse314078_whole_tissue_ra_vs_oa.csv",
        index=False,
    )

    sorted_models = pd.DataFrame(
        [
            disease_model(sorted_metadata, gene, " + C(batch)")
            for gene in [*CANDIDATES, *MARKERS]
            if gene in sorted_metadata
        ]
    )
    sorted_models["fdr"] = multipletests(
        sorted_models["adjusted_ra_p"], method="fdr_bh"
    )[1]
    sorted_models.to_csv(
        TABLE / "gse314080_sorted_macrophage_ra_vs_oa.csv",
        index=False,
    )

    enrichment = paired_enrichment(
        whole_expression,
        whole_metadata,
        sorted_expression,
        sorted_metadata,
    )
    enrichment.to_csv(
        TABLE / "gse314078_080_sorted_vs_whole_paired_enrichment.csv",
        index=False,
    )

    correlations = marker_correlations(
        sorted_expression,
        sorted_metadata,
    )
    correlations.to_csv(
        TABLE / "gse314080_sorted_macrophage_marker_correlations.csv",
        index=False,
    )

    subset_expression, subset_metadata = load_gse246421(mapping)
    subset_effects = subset_paired_effects(
        subset_expression,
        subset_metadata,
    )
    subset_effects.to_csv(
        TABLE / "gse246421_macrophage_subset_paired_effects.csv",
        index=False,
    )

    print("GSE314078 whole tissue:", flush=True)
    print(whole_models.to_string(index=False), flush=True)
    print("GSE314080 sorted macrophages:", flush=True)
    print(sorted_models.to_string(index=False), flush=True)
    print("Sorted macrophage enrichment:", flush=True)
    print(enrichment.to_string(index=False), flush=True)
    print("GSE246421 macrophage subsets:", flush=True)
    print(subset_effects.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
