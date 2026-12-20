from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_rel
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed" / "ra_treatment"
TABLE = ROOT / "results" / "tables"


def cpm_log2(counts: pd.DataFrame) -> pd.DataFrame:
    totals = counts.sum(axis=0)
    cpm = counts.divide(totals, axis=1) * 1_000_000
    return np.log2(cpm + 1)


def paired_response(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    celltype: str,
    drug: str,
) -> pd.DataFrame:
    selected = metadata[
        metadata["celltype"].eq(celltype) & metadata["drug"].eq(drug)
    ].copy()
    before = selected[selected["treatment"].eq("BT")].set_index("patient")
    after = selected[selected["treatment"].eq("AT")].set_index("patient")
    patients = sorted(set(before.index) & set(after.index))
    if not patients:
        return pd.DataFrame()
    before_cols = before.loc[patients, "sample_group"].tolist()
    after_cols = after.loc[patients, "sample_group"].tolist()
    delta = expression[after_cols].sub(expression[before_cols].to_numpy(), axis=0)
    result = pd.DataFrame(
        {
            "gene": expression.index,
            "celltype": celltype,
            "drug": drug,
            "n_pairs": len(patients),
            "mean_after_minus_before_log2cpm": delta.mean(axis=1).to_numpy(),
            "t_statistic": ttest_rel(delta, np.zeros_like(delta), axis=1).statistic,
            "p_value": ttest_rel(delta, np.zeros_like(delta), axis=1).pvalue,
        }
    )
    mask = result["p_value"].notna()
    result.loc[mask, "fdr"] = multipletests(result.loc[mask, "p_value"], method="fdr_bh")[1]
    return result


def main() -> None:
    counts = pd.read_csv(PROCESSED / "gse296117_pseudobulk_counts.csv.gz").set_index("gene")
    metadata = pd.read_csv(TABLE / "gse296117_sample_groups.csv")
    metadata["sample_group"] = metadata["sample_group"].str.replace(
        "_", "-", regex=False
    )
    expression = cpm_log2(counts)

    results = []
    for celltype in ("Macrophage", "T cell"):
        for drug in ("Adalimumab", "Tofacitinib"):
            response = paired_response(expression, metadata, celltype, drug)
            if not response.empty:
                results.append(response)
    all_results = pd.concat(results, ignore_index=True)
    all_results.to_csv(TABLE / "gse296117_paired_treatment_response.csv", index=False)

    l2g = pd.read_parquet(
        ROOT
        / "data"
        / "processed"
        / "open_targets_ra"
        / "l2g_predictions.parquet"
    )
    candidate_symbols = set(l2g.loc[l2g["l2g_score"].ge(0.50), "target_symbol"])
    candidate = all_results[all_results["gene"].isin(candidate_symbols)].copy()
    candidate.to_csv(TABLE / "ra_candidate_treatment_response.csv", index=False)
    print(
        f"Treatment response rows={len(all_results)}, candidate rows={len(candidate)}",
        flush=True,
    )
    print(
        candidate.reindex(
            candidate["p_value"].abs().sort_values().index
        ).head(30).to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
