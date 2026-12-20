from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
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
PRIMARY_PAIRS = [
    ("IRF5", "Ctrl", "Tofacitinib"),
    ("NFKBIE", "Ctrl", "Adalimumab"),
]


def load_robustness_module():
    path = ROOT / "scripts" / "31_perturbseq_irf5_nfkbie_robustness.py"
    spec = importlib.util.spec_from_file_location("ra_robustness", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load Perturb-seq robustness helpers.")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def treatment_signatures() -> pd.DataFrame:
    response = pd.read_csv(TABLE / "gse296117_paired_treatment_response.csv")
    response = response[response["celltype"].eq("Macrophage")]
    return response[["gene", "drug", "mean_after_minus_before_log2cpm"]]


def connectivity_table(
    differential: pd.DataFrame,
    treatment: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for (target, condition), frame in differential.groupby(
        ["target", "condition"]
    ):
        profile = (
            frame.drop_duplicates("response_gene")
            .set_index("response_gene")["mean_log2fc_vs_ntc"]
            .drop(index=target, errors="ignore")
            .dropna()
        )
        for drug, drug_frame in treatment.groupby("drug"):
            drug_profile = (
                drug_frame.drop_duplicates("gene")
                .set_index("gene")["mean_after_minus_before_log2cpm"]
                .dropna()
            )
            shared = profile.index.intersection(drug_profile.index)
            result = spearmanr(
                profile.loc[shared],
                drug_profile.loc[shared],
            )
            rows.append(
                {
                    "target": target,
                    "perturbation_condition": condition,
                    "drug": drug,
                    "shared_genes": len(shared),
                    "spearman_rho": float(result.statistic),
                    "gene_level_p": float(result.pvalue),
                }
            )
    output = pd.DataFrame(rows)
    output["rank_within_condition_drug"] = output.groupby(
        ["perturbation_condition", "drug"]
    )["spearman_rho"].rank(method="min", ascending=True)
    output["targets_in_comparison"] = output.groupby(
        ["perturbation_condition", "drug"]
    )["target"].transform("nunique")
    output["negative_direction_percentile"] = output.groupby(
        ["perturbation_condition", "drug"]
    )["spearman_rho"].rank(method="average", ascending=True, pct=True)
    return output.sort_values(
        ["perturbation_condition", "drug", "spearman_rho"]
    )


def guide_donor_connectivity(
    robustness,
    treatment: pd.DataFrame,
) -> pd.DataFrame:
    counts, library = robustness.load_perturbseq_matrix()
    ntc_counts, ntc_library = robustness.ntc_matrix(counts, library)
    donors = sorted(counts.index.get_level_values("donor").unique())
    rows = []
    for target, condition, drug in PRIMARY_PAIRS:
        drug_profile = (
            treatment[
                treatment["drug"].eq(drug)
            ]
            .drop_duplicates("gene")
            .set_index("gene")["mean_after_minus_before_log2cpm"]
            .dropna()
        )
        for guide in ["ALL", *robustness.guide_groups(target)]:
            guides = (
                robustness.guide_groups(target)
                if guide == "ALL"
                else [guide]
            )
            difference = robustness.normalized_difference(
                counts,
                library,
                ntc_counts,
                ntc_library,
                guides,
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
                profile = state.mean(axis=0).dropna()
                shared = profile.index.intersection(drug_profile.index)
                result = spearmanr(
                    profile.loc[shared],
                    drug_profile.loc[shared],
                )
                rows.append(
                    {
                        "target": target,
                        "perturbation_condition": condition,
                        "drug": drug,
                        "guide": guide,
                        "donor": donor,
                        "shared_genes": len(shared),
                        "spearman_rho": float(result.statistic),
                    }
                )
    return pd.DataFrame(rows)


def guide_donor_summary(profiles: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (target, condition, drug, guide), frame in profiles.groupby(
        ["target", "perturbation_condition", "drug", "guide"]
    ):
        rows.append(
            {
                "target": target,
                "perturbation_condition": condition,
                "drug": drug,
                "guide": guide,
                "donors": len(frame),
                "mean_spearman_rho": frame["spearman_rho"].mean(),
                "min_spearman_rho": frame["spearman_rho"].min(),
                "max_spearman_rho": frame["spearman_rho"].max(),
                "negative_donors": int(frame["spearman_rho"].lt(0).sum()),
            }
        )
    return pd.DataFrame(rows)


def module_concordance(
    treatment: pd.DataFrame,
) -> pd.DataFrame:
    candidate_pathways = pd.read_csv(
        TABLE / "perturbseq_gse327644_pathway_effects.csv"
    )
    rows = []
    for target, condition, drug in PRIMARY_PAIRS:
        candidate = candidate_pathways[
            candidate_pathways["target"].eq(target)
            & candidate_pathways["condition"].eq(condition)
        ].set_index("pathway")["mean_log2fc"]
        drug_profile = (
            treatment[treatment["drug"].eq(drug)]
            .drop_duplicates("gene")
            .set_index("gene")["mean_after_minus_before_log2cpm"]
        )
        for pathway, genes in PATHWAYS.items():
            present = [gene for gene in genes if gene in drug_profile.index]
            if pathway not in candidate.index or not present:
                continue
            candidate_effect = float(candidate.loc[pathway])
            drug_effect = float(drug_profile.loc[present].mean())
            rows.append(
                {
                    "target": target,
                    "perturbation_condition": condition,
                    "drug": drug,
                    "pathway": pathway,
                    "candidate_perturbation_effect": candidate_effect,
                    "drug_response_effect": drug_effect,
                    "same_direction": bool(
                        np.sign(candidate_effect) == np.sign(drug_effect)
                    ),
                }
            )
    output = pd.DataFrame(rows)
    summary = (
        output.groupby(
            ["target", "perturbation_condition", "drug"],
            as_index=False,
        )
        .agg(
            pathways=("pathway", "nunique"),
            same_direction_pathways=("same_direction", "sum"),
        )
    )
    summary["same_direction_fraction"] = (
        summary["same_direction_pathways"] / summary["pathways"]
    )
    return output, summary


def main() -> None:
    differential = pd.read_csv(
        TABLE / "perturbseq_gse327644_differential_effects.csv.gz"
    )
    treatment = treatment_signatures()
    connectivity = connectivity_table(differential, treatment)
    connectivity.to_csv(
        TABLE / "drug_candidate_perturbation_connectivity.csv",
        index=False,
    )

    primary = connectivity.merge(
        pd.DataFrame(
            PRIMARY_PAIRS,
            columns=["target", "perturbation_condition", "drug"],
        ),
        on=["target", "perturbation_condition", "drug"],
        how="inner",
    )
    primary.to_csv(
        TABLE / "drug_primary_axis_connectivity.csv",
        index=False,
    )

    robustness = load_robustness_module()
    profiles = guide_donor_connectivity(robustness, treatment)
    profiles.to_csv(
        TABLE / "drug_primary_guide_donor_connectivity_profiles.csv",
        index=False,
    )
    guide_summary = guide_donor_summary(profiles)
    guide_summary.to_csv(
        TABLE / "drug_primary_guide_donor_connectivity_summary.csv",
        index=False,
    )

    pathway, pathway_summary = module_concordance(treatment)
    pathway.to_csv(
        TABLE / "drug_primary_pathway_concordance.csv",
        index=False,
    )
    pathway_summary.to_csv(
        TABLE / "drug_primary_pathway_concordance_summary.csv",
        index=False,
    )

    print(primary.to_string(index=False), flush=True)
    print(guide_summary.to_string(index=False), flush=True)
    print(pathway_summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
