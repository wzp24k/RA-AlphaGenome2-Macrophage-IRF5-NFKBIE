from __future__ import annotations

from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "tables"
API = "https://gtexportal.org/api/v2/association/singleTissueEqtl"

REGIONS = {
    "IRF5": {
        "gencode_id": "ENSG00000128604.19",
        "gene_id": "ENSG00000128604",
    },
    "NFKBIE": {
        "gencode_id": "ENSG00000146232.15",
        "gene_id": "ENSG00000146232",
    },
}
TISSUES = [
    "Whole_Blood",
    "Spleen",
    "Cells_EBV-transformed_lymphocytes",
]


def main() -> None:
    candidate = pd.read_csv(TABLE / "ra_alphagenome_specificity_l2g.csv")
    rows = []
    for gene, region in REGIONS.items():
        candidate_rsids = set(
            candidate.loc[candidate["gene_name"].eq(gene), "rsid"]
            .dropna()
            .astype(str)
        )
        response = requests.get(
            API,
            params=[
                ("gencodeId", region["gencode_id"]),
                ("datasetId", "gtex_v8"),
                ("itemsPerPage", 100000),
            ],
            timeout=180,
        )
        response.raise_for_status()
        data = response.json().get("data", [])
        for row in data:
            if row.get("geneSymbol") != gene:
                continue
            if row.get("snpId") not in candidate_rsids:
                continue
            if row.get("tissueSiteDetailId") not in TISSUES:
                continue
            rows.append(
                {
                    "gene": gene,
                    "target_gene_id": region["gene_id"],
                    "tissue": row.get("tissueSiteDetailId"),
                    "dataset": "gtex_v8",
                    "snp_id": row.get("snpId"),
                    "variant_id": row.get("variantId"),
                    "chromosome": row.get("chromosome"),
                    "position_grch38": row.get("pos"),
                    "p_value": row.get("pValue"),
                    "normalized_effect_size": row.get("nes"),
                }
            )
    exact = pd.DataFrame(rows).drop_duplicates()
    exact.to_csv(TABLE / "ra_irf5_nfkbie_exact_gtex_eqtl.csv", index=False)
    print(f"Exact GTEx v8 eQTL rows: {len(exact)}", flush=True)
    if len(exact):
        print(exact.sort_values("p_value").to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
