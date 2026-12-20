from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
THRESHOLDS = [0.2, 0.3, 0.5]


def covariance_matrix(
    standard_error: np.ndarray,
    correlation: np.ndarray,
) -> np.ndarray:
    return np.diag(standard_error) @ correlation @ np.diag(standard_error)


def correlated_ivw(
    beta_exposure: np.ndarray,
    beta_outcome: np.ndarray,
    se_outcome: np.ndarray,
    correlation: np.ndarray,
) -> dict[str, float]:
    omega = covariance_matrix(se_outcome, correlation)
    weights = np.linalg.inv(omega)
    denominator = beta_exposure @ weights @ beta_exposure
    beta = float((beta_exposure @ weights @ beta_outcome) / denominator)
    se = float(np.sqrt(1 / denominator))
    residual = beta_outcome - beta * beta_exposure
    q_value = float(residual @ weights @ residual)
    q_p = float(chi2.sf(q_value, max(1, len(beta_exposure) - 1)))
    return {
        "mr_beta": beta,
        "mr_se": se,
        "mr_ci_low": beta - 1.96 * se,
        "mr_ci_high": beta + 1.96 * se,
        "mr_p": float(2 * norm.sf(abs(beta / se))),
        "heterogeneity_q": q_value,
        "heterogeneity_p": q_p,
    }


def correlated_egger(
    beta_exposure: np.ndarray,
    beta_outcome: np.ndarray,
    se_outcome: np.ndarray,
    correlation: np.ndarray,
) -> dict[str, float]:
    design = np.column_stack(
        [np.ones(len(beta_exposure)), beta_exposure]
    )
    omega = covariance_matrix(se_outcome, correlation)
    weights = np.linalg.inv(omega)
    covariance = np.linalg.inv(design.T @ weights @ design)
    coefficients = covariance @ design.T @ weights @ beta_outcome
    standard_errors = np.sqrt(np.diag(covariance))
    slope = float(coefficients[1])
    intercept = float(coefficients[0])
    return {
        "egger_slope": slope,
        "egger_slope_p": float(
            2 * norm.sf(abs(slope / standard_errors[1]))
        ),
        "egger_intercept": intercept,
        "egger_intercept_p": float(
            2 * norm.sf(abs(intercept / standard_errors[0]))
        ),
    }


def main() -> None:
    instruments = pd.read_csv(
        TABLE / "ra_irf5_ld_clumped_instruments_by_threshold.csv"
    )
    ld = pd.read_csv(TABLE / "ra_irf5_all_matched_ld_matrix.csv").set_index(
        "rsid"
    )
    all_variants = pd.read_csv(
        TABLE / "ra_irf5_all_matched_eqtl_variants.csv"
    )

    rows = []
    single_lead = instruments[instruments["ld_r2_threshold"].eq(0.1)].iloc[0]
    lead_beta = single_lead["beta_ra_aligned"] / single_lead["beta_eqtl"]
    lead_se = np.sqrt(
        single_lead["se_ra"] ** 2 / single_lead["beta_eqtl"] ** 2
        + single_lead["beta_ra_aligned"] ** 2
        * single_lead["se_eqtl"] ** 2
        / single_lead["beta_eqtl"] ** 4
    )
    rows.append(
        {
            "method": "single_instrument_wald",
            "ld_r2_threshold": 0.1,
            "instruments": 1,
            "mr_beta": lead_beta,
            "mr_se": lead_se,
            "mr_ci_low": lead_beta - 1.96 * lead_se,
            "mr_ci_high": lead_beta + 1.96 * lead_se,
            "mr_p": float(2 * norm.sf(abs(lead_beta / lead_se))),
        }
    )

    for threshold in THRESHOLDS:
        frame = instruments[
            instruments["ld_r2_threshold"].eq(threshold)
        ].copy()
        frame = frame.sort_values("instrument_order_within_threshold")
        correlation = ld.loc[frame["rsid"], frame["rsid"]].to_numpy()
        beta_exposure = frame["beta_eqtl"].to_numpy(dtype=float)
        beta_outcome = frame["beta_ra_aligned"].to_numpy(dtype=float)
        se_outcome = frame["se_ra"].to_numpy(dtype=float)
        ivw = correlated_ivw(
            beta_exposure,
            beta_outcome,
            se_outcome,
            correlation,
        )
        rows.append(
            {
                "method": "correlated_ivw",
                "ld_r2_threshold": threshold,
                "instruments": len(frame),
                **ivw,
            }
        )
        if len(frame) >= 3:
            egger = correlated_egger(
                beta_exposure,
                beta_outcome,
                se_outcome,
                correlation,
            )
            rows.append(
                {
                    "method": "correlated_mr_egger",
                    "ld_r2_threshold": threshold,
                    "instruments": len(frame),
                    **egger,
                }
            )

    result = pd.DataFrame(rows)
    result.to_csv(
        TABLE / "ra_irf5_multi_instrument_mr_sensitivity.csv",
        index=False,
    )

    ratio = all_variants["wald_ratio"].dropna()
    summary = pd.DataFrame(
        [
            {
                "matched_variants": len(ratio),
                "median_wald_ratio": ratio.median(),
                "q05_wald_ratio": ratio.quantile(0.05),
                "q25_wald_ratio": ratio.quantile(0.25),
                "q75_wald_ratio": ratio.quantile(0.75),
                "q95_wald_ratio": ratio.quantile(0.95),
                "fraction_positive": (ratio > 0).mean(),
            }
        ]
    )
    summary.to_csv(
        TABLE / "ra_irf5_variant_ratio_sensitivity.csv",
        index=False,
    )
    print(result.to_string(index=False), flush=True)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
