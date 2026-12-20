from __future__ import annotations

import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE243917_ATAC" / "GSE243917_ATAC_ALL_CT_processed.h5ad"
PROCESSED = ROOT / "data" / "processed"
TABLE = ROOT / "results" / "tables"


def main() -> None:
    adata = ad.read_h5ad(RAW, backed="r")
    peak_ids = adata.var_names.astype(str)
    parsed = peak_ids.to_series().str.extract(
        r"^(chr[^:]+):(\d+)-(\d+)$", expand=True
    )
    parsed.columns = ["chromosome", "start", "end"]
    parsed["peak_id"] = np.asarray(peak_ids, dtype=str)
    parsed["start"] = pd.to_numeric(parsed["start"], errors="coerce")
    parsed["end"] = pd.to_numeric(parsed["end"], errors="coerce")
    valid = parsed.dropna().copy()
    valid["chromosome"] = valid["chromosome"].astype(str)
    valid = valid.sort_values(["chromosome", "start", "end"]).reset_index(drop=True)

    variants = pd.read_parquet(
        PROCESSED / "open_targets_ra" / "ra_primary_noncoding_variants.parquet"
    ).drop_duplicates("variant_id")
    variants["chromosome"] = "chr" + variants["chromosome"].astype(str)
    matches = []
    for row in variants.itertuples():
        chromosome_peaks = valid[valid["chromosome"].eq(row.chromosome)]
        hit = chromosome_peaks[
            chromosome_peaks["start"].le(row.position)
            & chromosome_peaks["end"].ge(row.position)
        ]
        for peak in hit.itertuples():
            matches.append(
                {
                    "variant_id": row.variant_id,
                    "rsid": row.rsid,
                    "study_locus_id": row.study_locus_id,
                    "chromosome": row.chromosome,
                    "position": row.position,
                    "peak_id": peak.peak_id,
                    "peak_start": int(peak.start),
                    "peak_end": int(peak.end),
                }
            )
    mapping = pd.DataFrame(matches).drop_duplicates()
    mapping.to_csv(TABLE / "ra_candidate_variant_synovial_peak_overlap.csv", index=False)

    if mapping.empty:
        print("No candidate variants overlapped synovial peaks.", flush=True)
        return
    peak_index = pd.Index(peak_ids)
    indices = peak_index.get_indexer(mapping["peak_id"].unique())
    if np.any(indices < 0):
        raise RuntimeError("Peak index lookup failed.")
    subset = adata[:, indices].to_memory()
    values = subset.X.toarray() if hasattr(subset.X, "toarray") else np.asarray(subset.X)
    peak_frame = pd.DataFrame(
        values,
        index=subset.obs_names.astype(str),
        columns=subset.var_names.astype(str),
    )
    obs = subset.obs.copy()
    obs["donor"] = [name.split("_", 1)[0] for name in obs.index]
    means = peak_frame.groupby(obs["ct_subtype"].astype(str)).mean()
    means.to_csv(TABLE / "ra_candidate_peak_mean_accessibility_by_state.csv")
    donor_means = peak_frame.groupby([obs["donor"], obs["ct_subtype"].astype(str)]).mean()
    donor_means.to_csv(TABLE / "ra_candidate_peak_donor_state_accessibility.csv")
    print(
        f"Candidate variants overlapping synovial peaks={mapping['variant_id'].nunique()}, "
        f"peaks={mapping['peak_id'].nunique()}",
        flush=True,
    )


if __name__ == "__main__":
    main()
