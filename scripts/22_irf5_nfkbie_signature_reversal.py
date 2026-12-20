from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, rankdata


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"
RNG = np.random.default_rng(20261129)


def disease_signature() -> pd.Series:
    expression = pd.read_parquet(
        PROCESSED / "ra_macrophage" / "etab8322_sample_pseudobulk_log2cpm.parquet"
    )
    qc = pd.read_csv(TABLE / "etab8322_sample_qc_with_state.csv").set_index("sample_key")
    active = qc.index[qc["state"].eq("active")].tolist()
    healthy = qc.index[qc["state"].eq("healthy")].tolist()
    values = (
        expression.set_index("gene_symbol")[active + healthy]
        .groupby(level=0)
        .mean()
    )
    return values[active].mean(axis=1) - values[healthy].mean(axis=1)


def permutation_correlation(x: np.ndarray, y: np.ndarray, permutations: int = 10_000) -> tuple[float, float]:
    x_rank = rankdata(x)
    y_rank = rankdata(y)
    observed = float(np.corrcoef(x_rank, y_rank)[0, 1])
    null = np.empty(permutations)
    for index in range(permutations):
        null[index] = np.corrcoef(x_rank, RNG.permutation(y_rank))[0, 1]
    p_value = (1 + np.sum(np.abs(null) >= abs(observed))) / (1 + permutations)
    return observed, float(p_value)


def top_overlap(
    disease: pd.Series, knockdown: pd.Series, quantile: float = 0.05
) -> dict[str, float]:
    genes = disease.index.intersection(knockdown.index)
    disease = disease.loc[genes]
    knockdown = knockdown.loc[genes]
    disease_up = set(disease.nlargest(max(1, int(len(genes) * quantile))).index)
    disease_down = set(disease.nsmallest(max(1, int(len(genes) * quantile))).index)
    kd_down = set(knockdown.nsmallest(max(1, int(len(genes) * quantile))).index)
    kd_up = set(knockdown.nlargest(max(1, int(len(genes) * quantile))).index)

    def fisher(a: set[str], b: set[str]) -> tuple[float, float]:
        all_genes = set(genes)
        n11 = len(a & b)
        n10 = len(a - b)
        n01 = len(b - a)
        n00 = len(all_genes - a - b)
        odds, p_value = fisher_exact([[n11, n10], [n01, n00]], alternative="greater")
        return float(odds), float(p_value)

    reverse_down, p_down = fisher(disease_up, kd_down)
    reverse_up, p_up = fisher(disease_down, kd_up)
    return {
        "shared_genes": len(genes),
        "disease_up_kd_down_overlap": len(disease_up & kd_down),
        "disease_up_kd_down_odds_ratio": reverse_down,
        "disease_up_kd_down_p": p_down,
        "disease_down_kd_up_overlap": len(disease_down & kd_up),
        "disease_down_kd_up_odds_ratio": reverse_up,
        "disease_down_kd_up_p": p_up,
    }


def main() -> None:
    disease = disease_signature()
    differential = pd.read_csv(
        TABLE / "perturbseq_gse327644_differential_effects.csv.gz"
    )
    rows = []
    for target in ("IRF5", "NFKBIE"):
        for condition in ("Ctrl", "LPS"):
            frame = differential[
                differential["target"].eq(target)
                & differential["condition"].eq(condition)
            ][["response_gene", "mean_log2fc_vs_ntc"]]
            knockdown = (
                frame.groupby("response_gene")["mean_log2fc_vs_ntc"]
                .mean()
                .drop(index=target, errors="ignore")
            )
            shared = disease.index.intersection(knockdown.index)
            rho, perm_p = permutation_correlation(
                disease.loc[shared].to_numpy(),
                knockdown.loc[shared].to_numpy(),
                permutations=10_000,
            )
            rows.append(
                {
                    "target": target,
                    "condition": condition,
                    "shared_genes": len(shared),
                    "spearman_disease_vs_knockdown": rho,
                    "reversal_score": -rho,
                    "permutation_p": perm_p,
                    **top_overlap(disease, knockdown),
                }
            )
    result = pd.DataFrame(rows)
    result.to_csv(TABLE / "ra_irf5_nfkbie_signature_reversal.csv", index=False)
    print(result.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
