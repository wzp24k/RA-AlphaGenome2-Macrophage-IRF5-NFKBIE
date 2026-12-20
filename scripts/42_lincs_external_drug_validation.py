from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
GMT = (
    ROOT
    / "data"
    / "raw"
    / "lincs_enrichr_chem_pert.gmt"
)
RNG = np.random.default_rng(20261129)
TARGETS = ["IRF5", "NFKBIE"]
CONDITIONS = ["Ctrl", "LPS"]
RA_DRUGS = [
    "Tofacitinib",
    "Baricitinib",
    "Ruxolitinib",
    "BAY-11-7082",
    "BMS-345541",
    "IKK-16",
    "TPCA-1",
    "Parthenolide",
]
DRUG_CLASSES = {
    "JAK_inhibitor": ["Tofacitinib", "Baricitinib", "Ruxolitinib"],
    "NF-kB_inhibitor": [
        "BAY-11-7082",
        "BMS-345541",
        "IKK-16",
        "TPCA-1",
        "Parthenolide",
    ],
}


def load_gmt() -> tuple[dict[str, set[str]], list[str]]:
    signatures = {}
    compounds = set()
    with GMT.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            name = fields[0]
            genes = {gene for gene in fields[2:] if gene}
            signatures[name] = genes
            match = re.match(r"(.+) (Up|Down)$", name)
            if match:
                compounds.add(match.group(1))
    return signatures, sorted(compounds)


def reversal_score(
    profile: pd.Series,
    profile_genes: set[str],
    drug_up: set[str],
    drug_down: set[str],
) -> float | None:
    up = sorted(drug_up & profile_genes)
    down = sorted(drug_down & profile_genes)
    if len(up) < 20 or len(down) < 20:
        return None
    return float(profile.loc[down].mean() - profile.loc[up].mean())


def permutation_p(
    profile: pd.Series,
    drug_up: set[str],
    drug_down: set[str],
    iterations: int = 5000,
) -> float:
    genes = profile.index.to_numpy()
    values = profile.to_numpy(dtype=float)
    n_up = len(drug_up & set(genes))
    n_down = len(drug_down & set(genes))
    observed = float(
        profile.loc[sorted(drug_down & set(genes))].mean()
        - profile.loc[sorted(drug_up & set(genes))].mean()
    )
    null = np.empty(iterations)
    for index in range(iterations):
        selected = RNG.choice(len(values), size=n_up + n_down, replace=False)
        up_values = values[selected[:n_up]]
        down_values = values[selected[n_up:]]
        null[index] = down_values.mean() - up_values.mean()
    return float((1 + np.sum(null >= observed)) / (1 + iterations))


def class_permutation_p(
    profile: pd.Series,
    signatures: dict[str, set[str]],
    class_compounds: list[str],
    iterations: int = 3000,
) -> float:
    genes = profile.index.to_numpy()
    values = profile.to_numpy(dtype=float)
    up_sizes = []
    down_sizes = []
    observed_scores = []
    for compound in class_compounds:
        up = signatures.get(f"{compound} Up", set()) & set(genes)
        down = signatures.get(f"{compound} Down", set()) & set(genes)
        if len(up) < 20 or len(down) < 20:
            continue
        up_sizes.append(len(up))
        down_sizes.append(len(down))
        observed_scores.append(
            float(
                profile.loc[sorted(down)].mean()
                - profile.loc[sorted(up)].mean()
            )
        )
    observed = float(np.mean(observed_scores))
    null = np.empty(iterations)
    for iteration in range(iterations):
        scores = []
        for n_up, n_down in zip(up_sizes, down_sizes):
            selected = RNG.choice(
                len(values),
                size=n_up + n_down,
                replace=False,
            )
            scores.append(
                values[selected[n_up:]].mean()
                - values[selected[:n_up]].mean()
            )
        null[iteration] = np.mean(scores)
    return float((1 + np.sum(null >= observed)) / (1 + iterations))


def main() -> None:
    signatures, compounds = load_gmt()
    differential = pd.read_csv(
        TABLE / "perturbseq_gse327644_differential_effects.csv.gz"
    )
    ranking_rows = []
    selected_rows = []
    class_rows = []
    for target in TARGETS:
        for condition in CONDITIONS:
            frame = differential[
                differential["target"].eq(target)
                & differential["condition"].eq(condition)
            ]
            profile = (
                frame.drop_duplicates("response_gene")
                .set_index("response_gene")["mean_log2fc_vs_ntc"]
                .drop(index=target, errors="ignore")
                .dropna()
            )
            profile_genes = set(profile.index)
            rows = []
            for compound in compounds:
                score = reversal_score(
                    profile,
                    profile_genes,
                    signatures.get(f"{compound} Up", set()),
                    signatures.get(f"{compound} Down", set()),
                )
                if score is not None:
                    rows.append(
                        {
                            "target": target,
                            "condition": condition,
                            "compound": compound,
                            "reversal_score": score,
                        }
                    )
            ranking = pd.DataFrame(rows).sort_values(
                "reversal_score", ascending=False
            )
            ranking["rank"] = np.arange(1, len(ranking) + 1)
            ranking["percentile"] = ranking["rank"] / len(ranking)
            ranking_rows.append(ranking)
            for class_name, class_compounds in DRUG_CLASSES.items():
                scores = ranking[
                    ranking["compound"].isin(class_compounds)
                ]["reversal_score"]
                class_rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "compound_class": class_name,
                        "compounds": len(scores),
                        "mean_reversal_score": scores.mean(),
                        "median_reversal_score": scores.median(),
                        "class_permutation_p": class_permutation_p(
                            profile,
                            signatures,
                            class_compounds,
                        ),
                    }
                )
            for compound in RA_DRUGS:
                match = ranking[ranking["compound"].eq(compound)]
                if match.empty:
                    continue
                row = match.iloc[0]
                p_value = permutation_p(
                    profile,
                    signatures.get(f"{compound} Up", set()),
                    signatures.get(f"{compound} Down", set()),
                )
                selected_rows.append(
                    {
                        "target": target,
                        "condition": condition,
                        "compound": compound,
                        "compound_class": (
                            "JAK_inhibitor"
                            if compound
                            in {"Tofacitinib", "Baricitinib", "Ruxolitinib"}
                            else "NF-kB_inhibitor"
                        ),
                        "reversal_score": row["reversal_score"],
                        "rank": int(row["rank"]),
                        "compounds_tested": len(ranking),
                        "percentile": row["percentile"],
                        "permutation_p": p_value,
                    }
                )

    rankings = pd.concat(ranking_rows, ignore_index=True)
    rankings.to_csv(
        TABLE / "lincs_all_compound_reversal_rankings.csv",
        index=False,
    )
    selected = pd.DataFrame(selected_rows)
    selected["fdr"] = multipletests(
        selected["permutation_p"], method="fdr_bh"
    )[1]
    selected.to_csv(
        TABLE / "lincs_ra_drug_class_validation.csv",
        index=False,
    )
    class_validation = pd.DataFrame(class_rows)
    class_validation["fdr"] = multipletests(
        class_validation["class_permutation_p"],
        method="fdr_bh",
    )[1]
    class_validation.to_csv(
        TABLE / "lincs_class_level_validation.csv",
        index=False,
    )
    print(
        selected.sort_values(
            ["target", "condition", "percentile"]
        ).to_string(index=False),
        flush=True,
    )
    print(class_validation.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
