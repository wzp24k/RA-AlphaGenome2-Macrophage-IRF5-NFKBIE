from __future__ import annotations

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
PROCESSED = ROOT / "data" / "processed"
GENES = ["IRF5", "NFKBIE"]
RNG = np.random.default_rng(20261129)


def mixed_model(data: pd.DataFrame, gene: str) -> dict[str, object]:
    frame = data[
        [
            "sample",
            "section",
            "section_id",
            "macrophage_score",
            "is_infiltrate",
            gene,
        ]
    ].dropna()
    frame = frame.rename(columns={gene: "expression"})
    frame["infiltrate"] = frame["is_infiltrate"].astype(float)
    model_type = "mixedlm_donor_random_intercept"
    random_variance = 0.0
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = smf.mixedlm(
                "expression ~ macrophage_score + infiltrate",
                data=frame,
                groups=frame["sample"],
            )
            fit = model.fit(reml=True, method="lbfgs", maxiter=500)
        random_variance = float(fit.cov_re.iloc[0, 0])
        if (
            not fit.converged
            or not np.isfinite(random_variance)
            or random_variance <= 1e-8
        ):
            raise ValueError("Singular mixed model")
        params = fit.params
        bse = fit.bse
        pvalues = fit.pvalues
    except Exception:
        model_type = "donor_fixed_effects_section_clustered"
        fallback = smf.ols(
            "expression ~ macrophage_score + infiltrate + C(sample)",
            data=frame,
        ).fit(
            cov_type="cluster",
            cov_kwds={"groups": frame["section_id"]},
        )
        params = fallback.params
        bse = fallback.bse
        pvalues = fallback.pvalues
        random_variance = 0.0
    return {
        "gene": gene,
        "spots": len(frame),
        "donors": frame["sample"].nunique(),
        "sections": frame["section_id"].nunique(),
        "macrophage_score_beta": params["macrophage_score"],
        "macrophage_score_se": bse["macrophage_score"],
        "macrophage_score_p": pvalues["macrophage_score"],
        "infiltrate_beta": params["infiltrate"],
        "infiltrate_se": bse["infiltrate"],
        "infiltrate_p": pvalues["infiltrate"],
        "model_type": model_type,
        "donor_random_variance": random_variance,
    }


def moran_i(values: np.ndarray, coordinates: np.ndarray) -> float:
    centered = values - values.mean()
    distances = np.sqrt(
        ((coordinates[:, None, :] - coordinates[None, :, :]) ** 2).sum(axis=2)
    )
    weights = (distances > 0) & (distances <= 1.5)
    row_sums = weights.sum(axis=1)
    valid = row_sums > 0
    if valid.sum() < 10:
        return np.nan
    weights = weights[valid][:, valid].astype(float)
    centered = centered[valid]
    weights = weights / weights.sum(axis=1, keepdims=True)
    numerator = centered @ weights @ centered
    denominator = np.sum(centered**2)
    return float(
        (len(centered) / weights.sum()) * numerator / denominator
    )


def moran_summary(spots: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (sample, section), frame in spots.groupby(["sample", "section"]):
        coordinates = frame[["x", "y"]].to_numpy(dtype=float)
        row = {
            "sample": sample,
            "section": section,
            "spots": len(frame),
            "macrophage_score_moran_i": moran_i(
                frame["macrophage_score"].to_numpy(dtype=float),
                coordinates,
            ),
        }
        for gene in GENES:
            row[f"{gene}_moran_i"] = moran_i(
                frame[gene].to_numpy(dtype=float),
                coordinates,
            )
        rows.append(row)
    return pd.DataFrame(rows)


def section_objects(spots: pd.DataFrame) -> list[dict[str, object]]:
    objects = []
    for (sample, section), frame in spots.groupby(["sample", "section"]):
        frame = frame.dropna(
            subset=["x", "y", "macrophage_score", *GENES]
        ).copy()
        if len(frame) < 30:
            continue
        coordinates = frame[["x", "y"]].to_numpy(dtype=float)
        objects.append(
            {
                "sample": sample,
                "section": section,
                "coordinates": coordinates,
                "tree": cKDTree(coordinates),
                "x_min": coordinates[:, 0].min(),
                "x_max": coordinates[:, 0].max(),
                "y_min": coordinates[:, 1].min(),
                "y_max": coordinates[:, 1].max(),
                "macrophage_score": frame[
                    "macrophage_score"
                ].to_numpy(dtype=float),
                **{
                    gene: frame[gene].to_numpy(dtype=float)
                    for gene in GENES
                },
            }
        )
    return objects


def shifted_values(
    section: dict[str, object],
    values: np.ndarray,
    delta_x: float,
    delta_y: float,
) -> np.ndarray:
    coordinates = section["coordinates"]
    x_range = section["x_max"] - section["x_min"] + 1
    y_range = section["y_max"] - section["y_min"] + 1
    target_x = section["x_min"] + (
        (coordinates[:, 0] - section["x_min"] + delta_x) % x_range
    )
    target_y = section["y_min"] + (
        (coordinates[:, 1] - section["y_min"] + delta_y) % y_range
    )
    targets = np.column_stack([target_x, target_y])
    _, indices = section["tree"].query(targets)
    return values[indices]


def observed_donor_means(sections: list[dict[str, object]], gene: str) -> float:
    rows = []
    for section in sections:
        rho = spearmanr(
            section[gene],
            section["macrophage_score"],
        ).statistic
        rows.append({"sample": section["sample"], "rho": rho})
    return pd.DataFrame(rows).groupby("sample")["rho"].mean().mean()


def spatial_permutation(
    sections: list[dict[str, object]],
    gene: str,
    iterations: int = 1000,
) -> dict[str, float | int | str]:
    observed = observed_donor_means(sections, gene)
    null = np.empty(iterations)
    for iteration in range(iterations):
        donor_rows = []
        for section in sections:
            delta_x = RNG.integers(-60, 61)
            delta_y = RNG.integers(-60, 61)
            shuffled = shifted_values(
                section,
                section[gene],
                float(delta_x),
                float(delta_y),
            )
            rho = spearmanr(
                shuffled,
                section["macrophage_score"],
            ).statistic
            donor_rows.append(
                {"sample": section["sample"], "rho": rho}
            )
        null[iteration] = (
            pd.DataFrame(donor_rows).groupby("sample")["rho"].mean().mean()
        )
    p_value = (
        1 + np.sum(np.abs(null) >= abs(observed))
    ) / (1 + iterations)
    return {
        "gene": gene,
        "iterations": iterations,
        "observed_mean_donor_rho": observed,
        "null_mean": float(null.mean()),
        "null_ci_low": float(np.quantile(null, 0.025)),
        "null_ci_high": float(np.quantile(null, 0.975)),
        "spatial_permutation_p": float(p_value),
    }


def main() -> None:
    spots = pd.read_parquet(
        PROCESSED / "ra_3dst_spatial_irf5_nfkbie_spots.parquet"
    )
    spots["section_id"] = (
        spots["sample"].astype(str)
        + "_"
        + spots["section"].astype(str)
    )
    models = pd.DataFrame(
        [mixed_model(spots, gene) for gene in GENES]
    )
    models.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_mixed_models.csv",
        index=False,
    )

    moran = moran_summary(spots)
    moran.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_moran_by_section.csv",
        index=False,
    )
    moran_summary_table = pd.DataFrame(
        [
            {
                "metric": f"{column}",
                "sections": moran[column].notna().sum(),
                "median_moran_i": moran[column].median(),
                "q25_moran_i": moran[column].quantile(0.25),
                "q75_moran_i": moran[column].quantile(0.75),
            }
            for column in [
                "macrophage_score_moran_i",
                *[f"{gene}_moran_i" for gene in GENES],
            ]
        ]
    )
    moran_summary_table.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_moran_summary.csv",
        index=False,
    )

    sections = section_objects(spots)
    permutation = pd.DataFrame(
        [spatial_permutation(sections, gene) for gene in GENES]
    )
    permutation.to_csv(
        TABLE / "ra_irf5_nfkbie_3dst_spatial_permutation.csv",
        index=False,
    )
    print(models.to_string(index=False), flush=True)
    print(moran_summary_table.to_string(index=False), flush=True)
    print(permutation.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
