"""Check matched Wu epithelial coverage for the four original HOX genes."""

from pathlib import Path

import numpy as np
import pandas as pd

from analyze_wu_hoxb7_depth_sensitivity import (
    MALIGNANT_LABEL,
    MINIMUM_CELLS_PER_ARM,
    _eligible_donors,
    _paired_sorted_indices,
)
from hox_detectability import _load_wu
from run_wu_hoxb7_paired_pseudobulk_de import CALIPER_LOG2_UMI


ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "data" / "analysis"
OUTPUT = ANALYSIS / "four_gene_epithelial_comparison" / "matching_feasibility"
GENES = ("HOXB7", "HOXB9", "HOXB13", "HOXD3")
PAIR_COLUMNS = [
    "gene", "donor_id", "epithelial_state", "detected_cell_id",
    "undetected_cell_id", "log2_non_predictor_umi_difference",
]


def malignant_cells():
    matrix, genes, metadata = _load_wu()
    if len(genes) != len(set(genes)) or not metadata.index.is_unique:
        raise ValueError("Wu gene symbols and cell identifiers must be unique.")
    positions = np.flatnonzero(metadata["celltype_major"].eq(MALIGNANT_LABEL))
    malignant = metadata.iloc[positions]
    if malignant.empty or malignant[["orig.ident", "celltype_subset"]].isna().any().any():
        raise ValueError("Wu malignant cells require donor and epithelial-state labels.")
    cells = pd.DataFrame({
        "cell_id": malignant.index.astype(str),
        "donor_id": malignant["orig.ident"].astype(str).to_numpy(),
        "subtype": malignant["subtype"].fillna("unknown").astype(str).to_numpy(),
        "epithelial_state": malignant["celltype_subset"].astype(str).to_numpy(),
    })
    depths = np.asarray(matrix[:, positions].sum(axis=0)).ravel()
    features = matrix[[genes.index(gene) for gene in GENES], :][:, positions].toarray()
    return cells, depths, features


def match_gene(gene, cells, depths, counts):
    non_predictor_umis = depths - counts
    if (non_predictor_umis <= 0).any() or (counts < 0).any() or not np.equal(counts, np.floor(counts)).all():
        raise ValueError(f"Invalid raw counts or matching depth for {gene}.")
    cells = cells.assign(
        status=np.where(counts > 0, "Detected", "Undetected"),
        # The existing matching helper expects this column name.
        log2_non_hoxb7_umis=np.log2(non_predictor_umis),
    )
    donor_sizes = _eligible_donors(cells)
    eligible = donor_sizes.loc[donor_sizes["eligible_at_20_per_arm"], "donor_id"]
    records = []
    for (donor, state), stratum in cells.loc[cells["donor_id"].isin(eligible)].groupby(
        ["donor_id", "epithelial_state"], sort=True
    ):
        detected = stratum.loc[stratum["status"].eq("Detected")]
        undetected = stratum.loc[stratum["status"].eq("Undetected")]
        matches = _paired_sorted_indices(detected, undetected, CALIPER_LOG2_UMI)
        records.extend(
            (gene, donor, state, cells.at[det, "cell_id"], cells.at[undet, "cell_id"], difference)
            for det, undet, difference in matches
        )
    pairs = pd.DataFrame(records, columns=PAIR_COLUMNS)
    all_ids = pd.concat([pairs["detected_cell_id"], pairs["undetected_cell_id"]])
    if all_ids.duplicated().any() or pairs["log2_non_predictor_umi_difference"].abs().gt(CALIPER_LOG2_UMI).any():
        raise ValueError(f"Matching reused a cell or exceeded the depth caliper for {gene}.")
    donor_sizes.insert(0, "gene", gene)
    donor_sizes["matched_pairs"] = donor_sizes["donor_id"].map(pairs.groupby("donor_id").size()).fillna(0).astype(int)
    return pairs, donor_sizes


def verify_hoxb7(pairs):
    saved_path = ANALYSIS / "wu_hox_programs" / "wu_hoxb7_donor_state_matching_matched_cells.csv"
    saved = pd.read_csv(saved_path)
    columns = ["donor_id", "epithelial_state", "detected_cell_id", "undetected_cell_id"]
    expected = saved.loc[saved["caliper_log2_non_hoxb7_umis"].eq(CALIPER_LOG2_UMI), columns].reset_index(drop=True)
    pd.testing.assert_frame_equal(pairs[columns], expected)


def main():
    cells, depths, features = malignant_cells()
    all_pairs, all_donors, summaries = [], [], []
    for gene, counts in zip(GENES, features):
        pairs, donors = match_gene(gene, cells, depths, counts)
        if gene == "HOXB7":
            verify_hoxb7(pairs)
        all_pairs.append(pairs)
        all_donors.append(donors)
        summaries.append({
            "gene": gene,
            "caliper_log2_non_predictor_umis": CALIPER_LOG2_UMI,
            "donors_with_20_cells_per_arm_before_matching": int(donors["eligible_at_20_per_arm"].sum()),
            "donors_with_any_matched_pairs": int(donors["matched_pairs"].gt(0).sum()),
            "donors_with_at_least_20_matched_pairs": int(donors["matched_pairs"].ge(MINIMUM_CELLS_PER_ARM).sum()),
            "matched_cell_pairs": len(pairs),
            "median_pairs_among_matched_donors": donors.loc[donors["matched_pairs"].gt(0), "matched_pairs"].median(),
        })
    summary = pd.DataFrame(summaries)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUTPUT / "matching_summary.csv", index=False)
    pd.concat(all_donors, ignore_index=True).to_csv(OUTPUT / "matching_by_donor.csv", index=False)
    pd.concat(all_pairs, ignore_index=True).to_csv(OUTPUT / "matched_cell_pairs.csv", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
