from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
PROCESSED = ROOT / "data" / "processed"
TARGETS = ("IRF5", "NFKBIE")
CONDITIONS = ("Ctrl", "LPS")
PATHWAYS = {
    "TNF/NF-kB": [
        "TNF",
        "TNFAIP3",
        "NFKB1",
        "NFKB2",
        "REL",
        "RELA",
        "RELB",
        "NFKBIE",
        "TRAF1",
        "TRAF2",
        "TRAF3",
        "TRAF5",
    ],
    "IFN": [
        "IFNAR1",
        "IFNAR2",
        "JAK1",
        "JAK2",
        "TYK2",
        "STAT1",
        "STAT2",
        "IRF1",
        "IRF5",
        "IRF8",
        "IFNGR1",
        "IFNGR2",
    ],
    "IL-6/JAK/STAT3": [
        "IL6",
        "IL6R",
        "JAK1",
        "JAK2",
        "STAT3",
        "IL10",
        "IL2RA",
        "MAP3K8",
        "PTPN11",
        "IFNGR2",
    ],
    "IL-23": ["IL23A", "IL12B", "IL23R", "JAK2", "TYK2", "STAT3", "STAT4"],
    "JAK-STAT": [
        "JAK1",
        "JAK2",
        "JAK3",
        "TYK2",
        "STAT1",
        "STAT2",
        "STAT3",
        "STAT4",
        "STAT5A",
        "STAT5B",
        "STAT6",
    ],
}
KEY_COLUMNS = ["sample", "donor", "condition", "group"]
RNG = np.random.default_rng(20261129)


def disease_signature() -> pd.Series:
    expression = pd.read_parquet(
        PROCESSED / "ra_macrophage" / "etab8322_sample_pseudobulk_log2cpm.parquet"
    )
    qc = pd.read_csv(TABLE / "etab8322_sample_qc_with_state.csv").set_index(
        "sample_key"
    )
    active = qc.index[qc["state"].eq("active")].tolist()
    healthy = qc.index[qc["state"].eq("healthy")].tolist()
    values = (
        expression.set_index("gene_symbol")[active + healthy]
        .groupby(level=0)
        .mean()
    )
    return values[active].mean(axis=1) - values[healthy].mean(axis=1)


def load_perturbseq_matrix() -> tuple[pd.DataFrame, pd.Series]:
    path = TABLE / "perturbseq_gse327644_pseudobulk.csv.gz"
    library_parts = []
    count_parts = []
    usecols = KEY_COLUMNS + ["gene_name", "count"]
    for chunk in pd.read_csv(
        path,
        usecols=usecols,
        chunksize=1_000_000,
        dtype={
            "sample": "string",
            "donor": "string",
            "condition": "category",
            "group": "string",
            "gene_name": "string",
            "count": "float64",
        },
    ):
        library_parts.append(chunk.groupby(KEY_COLUMNS)["count"].sum())
        selected = chunk["group"].eq("NTC") | chunk["group"].str.startswith(
            ("IRF5-", "NFKBIE-")
        )
        if selected.any():
            count_parts.append(
                chunk.loc[selected, KEY_COLUMNS + ["gene_name", "count"]]
            )

    library = pd.concat(library_parts).groupby(level=KEY_COLUMNS).sum()
    library.index.names = KEY_COLUMNS
    counts = (
        pd.concat(count_parts, ignore_index=True)
        .groupby(KEY_COLUMNS + ["gene_name"], observed=True)["count"]
        .sum()
    )
    wide = counts.unstack("gene_name", fill_value=0.0)
    wide.columns.name = None
    common = wide.index.intersection(library.index)
    return wide.loc[common], library.loc[common]


def guide_groups(target: str) -> list[str]:
    return [f"{target}-{index}" for index in range(1, 5)]


def aggregate_guides(
    counts: pd.DataFrame,
    library: pd.Series,
    guides: list[str],
) -> tuple[pd.DataFrame, pd.Series]:
    group = counts.index.get_level_values("group")
    selected = counts.loc[group.isin(guides)]
    selected_counts = selected.groupby(level=["sample", "donor", "condition"]).sum()
    selected_library = library[
        library.index.get_level_values("group").isin(guides)
    ].groupby(level=["sample", "donor", "condition"]).sum()
    return selected_counts, selected_library


def ntc_matrix(
    counts: pd.DataFrame,
    library: pd.Series,
) -> tuple[pd.DataFrame, pd.Series]:
    group = counts.index.get_level_values("group")
    return (
        counts.loc[np.asarray(group) == "NTC"].droplevel("group"),
        library[
            np.asarray(library.index.get_level_values("group")) == "NTC"
        ].droplevel("group"),
    )


def log2_cpm(counts: pd.DataFrame, library: pd.Series) -> pd.DataFrame:
    return np.log2(counts.div(library, axis=0) * 1_000_000 + 1)


def normalized_difference(
    counts: pd.DataFrame,
    library: pd.Series,
    ntc_counts: pd.DataFrame,
    ntc_library: pd.Series,
    guides: list[str],
) -> pd.DataFrame:
    selected_counts, selected_library = aggregate_guides(
        counts, library, guides
    )
    selected_log = log2_cpm(selected_counts, selected_library)
    ntc_log = log2_cpm(ntc_counts, ntc_library)
    return selected_log.sub(ntc_log, axis=0)


def metric_values(difference: pd.DataFrame, target: str) -> dict[str, float]:
    metrics = {"self": float(difference[target].mean())}
    for pathway, genes in PATHWAYS.items():
        present = [gene for gene in genes if gene in difference.columns]
        metrics[pathway] = (
            float(difference[present].mean(axis=1).mean()) if present else np.nan
        )
    return metrics


def effect_frame(
    counts: pd.DataFrame,
    library: pd.Series,
    ntc_counts: pd.DataFrame,
    ntc_library: pd.Series,
) -> pd.DataFrame:
    rows = []
    for target in TARGETS:
        for guide in ["ALL", *guide_groups(target)]:
            guides = guide_groups(target) if guide == "ALL" else [guide]
            difference = normalized_difference(
                counts, library, ntc_counts, ntc_library, guides
            )
            for donor, donor_frame in difference.groupby(level="donor"):
                for condition in CONDITIONS:
                    state = donor_frame[
                        np.asarray(donor_frame.index.get_level_values("condition"))
                        == condition
                    ]
                    if state.empty:
                        continue
                    for metric, value in metric_values(difference=state, target=target).items():
                        rows.append(
                            {
                                "target": target,
                                "guide": guide,
                                "donor": donor,
                                "condition": condition,
                                "metric": metric,
                                "value": value,
                            }
                        )
    return pd.DataFrame(rows)


def selected_effect(
    effects: pd.DataFrame,
    target: str,
    condition: str,
    metric: str,
    guides: list[str] | None = None,
    donors: list[str] | None = None,
) -> pd.Series:
    frame = effects[
        effects["target"].eq(target)
        & effects["metric"].eq(metric)
        & effects["guide"].eq("ALL")
    ]
    if guides is not None:
        frame = effects[
            effects["target"].eq(target)
            & effects["metric"].eq(metric)
            & effects["guide"].isin(guides)
        ]
    if condition != "Combined":
        frame = frame[frame["condition"].eq(condition)]
    if donors is not None:
        frame = frame[frame["donor"].isin(donors)]
    return frame["value"]


def guide_robustness(effects: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for target in TARGETS:
        for condition in ["Ctrl", "LPS", "Combined"]:
            for metric in ["self", *PATHWAYS]:
                frame = effects[
                    effects["target"].eq(target)
                    & effects["metric"].eq(metric)
                    & effects["guide"].isin(guide_groups(target))
                ]
                if condition != "Combined":
                    frame = frame[frame["condition"].eq(condition)]
                if frame.empty:
                    continue
                full = effects[
                    effects["target"].eq(target)
                    & effects["metric"].eq(metric)
                    & effects["guide"].eq("ALL")
                ]
                if condition != "Combined":
                    full = full[full["condition"].eq(condition)]
                full = full["value"].mean()
                by_guide = frame.groupby("guide")["value"].mean()
                same = np.sign(by_guide) == np.sign(full)
                rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "metric": metric,
                        "guides": len(by_guide),
                        "aggregate_effect": full,
                        "guides_same_direction": int(same.sum()),
                        "guides_negative": int(by_guide.lt(0).sum()),
                        "guides_positive": int(by_guide.gt(0).sum()),
                        "guide_min": by_guide.min(),
                        "guide_max": by_guide.max(),
                    }
                )
    return pd.DataFrame(rows)


def leave_one_out(effects: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    guide_rows = []
    donor_rows = []
    donors = sorted(effects["donor"].unique())
    for target in TARGETS:
        guides = guide_groups(target)
        for condition in ["Ctrl", "LPS", "Combined"]:
            for metric in ["self", *PATHWAYS]:
                full = selected_effect(
                    effects, target, condition, metric, guides=["ALL"]
                ).mean()
                for omitted in guides:
                    kept = [guide for guide in guides if guide != omitted]
                    value = selected_effect(
                        effects, target, condition, metric, guides=kept
                    ).mean()
                    guide_rows.append(
                        {
                            "target": target,
                            "condition": condition,
                            "metric": metric,
                            "omitted_guide": omitted,
                            "full_effect": full,
                            "leave_one_out_effect": value,
                            "same_direction": bool(
                                np.sign(value) == np.sign(full)
                            ),
                        }
                    )
                for omitted in donors:
                    kept = [donor for donor in donors if donor != omitted]
                    value = selected_effect(
                        effects,
                        target,
                        condition,
                        metric,
                        guides=["ALL"],
                        donors=kept,
                    ).mean()
                    donor_rows.append(
                        {
                            "target": target,
                            "condition": condition,
                            "metric": metric,
                            "omitted_donor": omitted,
                            "full_effect": full,
                            "leave_one_out_effect": value,
                            "same_direction": bool(
                                np.sign(value) == np.sign(full)
                            ),
                        }
                    )
    return pd.DataFrame(guide_rows), pd.DataFrame(donor_rows)


def donor_bootstrap(effects: pd.DataFrame, iterations: int = 5_000) -> pd.DataFrame:
    rows = []
    donors = np.array(sorted(effects["donor"].unique()))
    sampled = RNG.integers(
        0, len(donors), size=(iterations, len(donors))
    )
    for target in TARGETS:
        for condition in ["Ctrl", "LPS", "Combined"]:
            for metric in ["self", *PATHWAYS]:
                frame = selected_effect(
                    effects, target, condition, metric, guides=["ALL"]
                )
                if frame.empty:
                    continue
                observed = float(frame.mean())
                frame = effects[
                    effects["target"].eq(target)
                    & effects["metric"].eq(metric)
                    & effects["guide"].eq("ALL")
                ]
                if condition != "Combined":
                    frame = frame[frame["condition"].eq(condition)]
                donor_means = (
                    frame.groupby("donor")["value"].mean().reindex(donors)
                )
                boot = donor_means.to_numpy()[sampled].mean(axis=1)
                same_direction = boot > 0 if observed >= 0 else boot < 0
                rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "metric": metric,
                        "observed": observed,
                        "bootstrap_mean": float(boot.mean()),
                        "bootstrap_ci_low": float(np.quantile(boot, 0.025)),
                        "bootstrap_ci_high": float(np.quantile(boot, 0.975)),
                        "direction_stability": float(same_direction.mean()),
                        "iterations": iterations,
                    }
                )
    return pd.DataFrame(rows)


def rank_correlation(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])


def bootstrap_rank_correlation_values(
    donor_matrix: pd.DataFrame,
    disease: pd.Series,
    shared: pd.Index,
    iterations: int,
) -> np.ndarray:
    matrix = donor_matrix.loc[shared].to_numpy(dtype=float)
    disease_rank = rankdata(disease.loc[shared].to_numpy())
    disease_centered = disease_rank - disease_rank.mean()
    disease_norm = np.sqrt(np.sum(disease_centered**2))
    results = []
    chunk_size = 250
    n_donors = matrix.shape[1]
    for start in range(0, iterations, chunk_size):
        size = min(chunk_size, iterations - start)
        sampled = RNG.integers(0, n_donors, size=(size, n_donors))
        profiles = matrix[:, sampled].mean(axis=2)
        profile_rank = rankdata(profiles, axis=0)
        profile_centered = profile_rank - profile_rank.mean(axis=0)
        profile_norm = np.sqrt(np.sum(profile_centered**2, axis=0))
        correlations = (
            disease_centered @ profile_centered / (disease_norm * profile_norm)
        )
        results.append(correlations)
    return np.concatenate(results)


def signature_difference(
    counts: pd.DataFrame,
    library: pd.Series,
    ntc_counts: pd.DataFrame,
    ntc_library: pd.Series,
    target: str,
    guides: list[str],
) -> pd.DataFrame:
    return normalized_difference(
        counts, library, ntc_counts, ntc_library, guides
    )


def signature_robustness(
    counts: pd.DataFrame,
    library: pd.Series,
    ntc_counts: pd.DataFrame,
    ntc_library: pd.Series,
    disease: pd.Series,
    iterations: int = 4_000,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    guide_rows = []
    leave_guide_rows = []
    leave_donor_rows = []
    bootstrap_rows = []
    donors = sorted(counts.index.get_level_values("donor").unique())
    for target in TARGETS:
        guides = guide_groups(target)
        for condition in CONDITIONS:
            donor_profiles = {}
            guide_profiles = {}
            for guide in guides:
                difference = signature_difference(
                    counts,
                    library,
                    ntc_counts,
                    ntc_library,
                    target,
                    [guide],
                )
                for donor in donors:
                    state = difference[
                        (
                            np.asarray(
                                difference.index.get_level_values("donor")
                            )
                            == donor
                        )
                        & (
                            np.asarray(
                                difference.index.get_level_values("condition")
                            )
                            == condition
                        )
                    ]
                    profile = state.mean(axis=0).drop(labels=[target], errors="ignore")
                    if guide == guides[0]:
                        donor_profiles[donor] = profile
                    guide_profiles[(guide, donor)] = profile
                    shared = disease.index.intersection(profile.index)
                    rho = rank_correlation(
                        disease.loc[shared].to_numpy(),
                        profile.loc[shared].to_numpy(),
                    )
                    guide_rows.append(
                        {
                            "target": target,
                            "condition": condition,
                            "guide": guide,
                            "donor": donor,
                            "shared_genes": len(shared),
                            "disease_vs_knockdown_rho": rho,
                            "reversal_score": -rho,
                        }
                    )

            all_profile = signature_difference(
                counts, library, ntc_counts, ntc_library, target, guides
            )
            donor_full = {}
            for donor in donors:
                state = all_profile[
                    (
                        np.asarray(
                            all_profile.index.get_level_values("donor")
                        )
                        == donor
                    )
                    & (
                        np.asarray(
                            all_profile.index.get_level_values("condition")
                        )
                        == condition
                    )
                ]
                donor_full[donor] = state.mean(axis=0).drop(
                    labels=[target], errors="ignore"
                )
            shared = disease.index.intersection(
                pd.concat(donor_full.values(), axis=1).index
            )

            for omitted in guides:
                kept = [guide for guide in guides if guide != omitted]
                profile_parts = []
                for donor in donors:
                    part = pd.concat(
                        [
                            guide_profiles[(guide, donor)] for guide in kept
                        ],
                        axis=1,
                    ).mean(axis=1)
                    profile_parts.append(part.rename(donor))
                profile = pd.concat(profile_parts, axis=1).mean(axis=1)
                leave_guide_rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "omitted_guide": omitted,
                        "shared_genes": len(shared),
                        "disease_vs_knockdown_rho": rank_correlation(
                            disease.loc[shared].to_numpy(),
                            profile.loc[shared].to_numpy(),
                        ),
                    }
                )

            full_profile = pd.concat(
                [donor_full[donor].rename(donor) for donor in donors], axis=1
            ).mean(axis=1)
            for omitted in donors:
                kept = [donor for donor in donors if donor != omitted]
                profile = pd.concat(
                    [donor_full[donor].rename(donor) for donor in kept], axis=1
                ).mean(axis=1)
                leave_donor_rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "omitted_donor": omitted,
                        "shared_genes": len(shared),
                        "disease_vs_knockdown_rho": rank_correlation(
                            disease.loc[shared].to_numpy(),
                            profile.loc[shared].to_numpy(),
                        ),
                    }
                )

            donor_matrix = pd.concat(
                [donor_full[donor].rename(donor) for donor in donors], axis=1
            )
            boot = bootstrap_rank_correlation_values(
                donor_matrix=donor_matrix,
                disease=disease,
                shared=shared,
                iterations=iterations,
            )
            observed = rank_correlation(
                disease.loc[shared].to_numpy(),
                full_profile.loc[shared].to_numpy(),
            )
            bootstrap_rows.append(
                {
                    "target": target,
                    "condition": condition,
                    "observed_rho": observed,
                    "bootstrap_mean_rho": float(boot.mean()),
                    "bootstrap_ci_low": float(np.quantile(boot, 0.025)),
                    "bootstrap_ci_high": float(np.quantile(boot, 0.975)),
                    "reversal_direction_stability": float((boot < 0).mean()),
                    "iterations": iterations,
                }
            )
    return (
        pd.DataFrame(guide_rows),
        pd.DataFrame(leave_guide_rows),
        pd.DataFrame(leave_donor_rows),
        pd.DataFrame(bootstrap_rows),
    )


def main() -> None:
    counts, library = load_perturbseq_matrix()
    print("Loaded guide-level pseudobulk matrix.", flush=True)
    ntc_counts, ntc_library = ntc_matrix(counts, library)
    effects = effect_frame(counts, library, ntc_counts, ntc_library)
    effects.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_guide_donor_effects.csv",
        index=False,
    )
    guide_summary = guide_robustness(effects)
    guide_summary.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_guide_robustness.csv",
        index=False,
    )
    guide_out, donor_out = leave_one_out(effects)
    guide_out.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_leave_one_guide_out.csv",
        index=False,
    )
    donor_out.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_leave_one_donor_out.csv",
        index=False,
    )
    bootstrap = donor_bootstrap(effects)
    bootstrap.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_donor_bootstrap.csv",
        index=False,
    )
    print("Completed guide, leave-one-out and donor bootstrap analyses.", flush=True)

    disease = disease_signature()
    signature_guides, signature_guide_out, signature_donor_out, signature_boot = (
        signature_robustness(
            counts, library, ntc_counts, ntc_library, disease
        )
    )
    print("Completed disease-signature robustness analyses.", flush=True)
    signature_guides.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_signature_guide_donor_rho.csv",
        index=False,
    )
    signature_guide_out.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_signature_leave_one_guide_out.csv",
        index=False,
    )
    signature_donor_out.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_signature_leave_one_donor_out.csv",
        index=False,
    )
    signature_boot.to_csv(
        TABLE / "perturbseq_irf5_nfkbie_signature_donor_bootstrap.csv",
        index=False,
    )

    print(
        guide_summary[
            guide_summary["metric"].isin(["self", "IL-23"])
        ].to_string(index=False),
        flush=True,
    )
    print(signature_boot.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
