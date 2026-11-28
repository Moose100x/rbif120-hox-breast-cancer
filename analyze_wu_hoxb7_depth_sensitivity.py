"""Audit HOXB7 detected/undetected matching on depth excluding HOXB7."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hox_detectability import _load_wu


ROOT = Path(__file__).parent
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
MALIGNANT_LABEL = "Cancer Epithelial"
MINIMUM_CELLS_PER_ARM = 20
CALIPERS_LOG2_UMI = (0.05, 0.1, 0.25, 0.5, 1.0)
HOXB7 = "HOXB7"


def _cell_metrics() -> pd.DataFrame:
    matrix, genes, metadata = _load_wu()
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique.")
    if HOXB7 not in genes:
        raise RuntimeError(f"{HOXB7} is missing from the Wu count matrix.")
    required = {"celltype_major", "orig.ident", "subtype"}
    missing = required - set(metadata.columns)
    if missing:
        raise RuntimeError(f"Wu metadata lacks required columns: {sorted(missing)}")

    malignant = metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    cells = metadata.loc[malignant]
    if cells.empty or cells["orig.ident"].isna().any():
        raise RuntimeError("Wu malignant epithelial cells are empty or missing donor IDs.")
    positions = metadata.index.get_indexer(cells.index)
    if np.any(positions < 0):
        raise RuntimeError("Could not align malignant epithelial cells to the count matrix.")

    selected = matrix[:, positions]
    total_umis = np.asarray(selected.sum(axis=0)).ravel().astype(np.int64)
    detected_genes = np.asarray((selected > 0).sum(axis=0)).ravel().astype(np.int64)
    hoxb7_index = genes.index(HOXB7)
    hoxb7_counts = np.asarray(matrix[hoxb7_index, positions].toarray()).ravel()
    hoxb7_detected = hoxb7_counts > 0
    non_hoxb7_umis = total_umis - hoxb7_counts.astype(np.int64)
    non_hoxb7_detected_genes = detected_genes - hoxb7_detected.astype(np.int64)
    if np.any(total_umis <= 0):
        raise RuntimeError("A malignant epithelial cell has zero total UMIs.")
    if np.any(non_hoxb7_umis <= 0):
        raise RuntimeError("A malignant epithelial cell has zero UMIs outside HOXB7.")
    if np.any(hoxb7_counts < 0) or not np.equal(hoxb7_counts, np.floor(hoxb7_counts)).all():
        raise RuntimeError("HOXB7 matrix values are not non-negative integer raw counts.")

    return pd.DataFrame(
        {
            "cell_id": cells.index.astype(str),
            "donor_id": cells["orig.ident"].astype(str).to_numpy(),
            "subtype": cells["subtype"].fillna("unknown").astype(str).to_numpy(),
            "status": np.where(hoxb7_detected, "Detected", "Undetected"),
            "total_umis": total_umis,
            "non_hoxb7_umis": non_hoxb7_umis,
            "log2_non_hoxb7_umis": np.log2(non_hoxb7_umis),
            "detected_genes": detected_genes,
            "non_hoxb7_detected_genes": non_hoxb7_detected_genes,
        }
    )


def _eligible_donors(cells: pd.DataFrame) -> pd.DataFrame:
    donor = (
        cells.groupby(["donor_id", "subtype", "status"], sort=True)
        .size()
        .unstack("status", fill_value=0)
        .reset_index()
    )
    for status in ("Detected", "Undetected"):
        if status not in donor:
            donor[status] = 0
    donor = donor.rename(columns={"Detected": "detected_cells", "Undetected": "undetected_cells"})
    donor["eligible_at_20_per_arm"] = (
        donor["detected_cells"].ge(MINIMUM_CELLS_PER_ARM)
        & donor["undetected_cells"].ge(MINIMUM_CELLS_PER_ARM)
    )
    return donor


def _paired_sorted_indices(
    detected: pd.DataFrame, undetected: pd.DataFrame, caliper: float
) -> list[tuple[int, int, float]]:
    """Maximum-cardinality one-to-one matching on log2 non-HOXB7 UMIs."""
    det = detected.sort_values(["log2_non_hoxb7_umis", "cell_id"]).reset_index()
    undet = undetected.sort_values(["log2_non_hoxb7_umis", "cell_id"]).reset_index()
    i = 0
    j = 0
    matches: list[tuple[int, int, float]] = []
    while i < len(det) and j < len(undet):
        det_index = int(det.loc[i, "index"])
        undet_index = int(undet.loc[j, "index"])
        det_depth = float(det.loc[i, "log2_non_hoxb7_umis"])
        undet_depth = float(undet.loc[j, "log2_non_hoxb7_umis"])
        difference = det_depth - undet_depth
        if abs(difference) <= caliper:
            matches.append((det_index, undet_index, difference))
            i += 1
            j += 1
        elif det_depth < undet_depth:
            i += 1
        else:
            j += 1
    return matches


def _run_analysis(output_dir: Path) -> None:
    cells = _cell_metrics()
    donor_sizes = _eligible_donors(cells)
    eligible_ids = set(
        donor_sizes.loc[donor_sizes["eligible_at_20_per_arm"], "donor_id"].astype(str)
    )
    eligible_cells = cells.loc[cells["donor_id"].isin(eligible_ids)].copy()
    if donor_sizes["donor_id"].nunique() != 20 or len(eligible_ids) != 12:
        raise RuntimeError(
            "Unexpected HOXB7 donor feasibility: expected 20 donors and 12 "
            "eligible at 20 cells per arm."
        )
    eligible_detected_cell_count = int(eligible_cells["status"].eq("Detected").sum())
    eligible_undetected_cell_count = int(eligible_cells["status"].eq("Undetected").sum())

    baseline = (
        eligible_cells.groupby(["donor_id", "subtype", "status"], sort=True)
        .agg(
            cells=("cell_id", "size"),
            median_total_umis=("total_umis", "median"),
            median_non_hoxb7_umis=("non_hoxb7_umis", "median"),
            median_detected_genes=("detected_genes", "median"),
            median_non_hoxb7_detected_genes=("non_hoxb7_detected_genes", "median"),
        )
        .reset_index()
    )
    baseline_wide = baseline.pivot(index=["donor_id", "subtype"], columns="status")
    baseline_rows: list[dict[str, object]] = []
    for (donor_id, subtype), row in baseline_wide.iterrows():
        det_log = float(np.log2(row[("median_non_hoxb7_umis", "Detected")]))
        undet_log = float(np.log2(row[("median_non_hoxb7_umis", "Undetected")]))
        baseline_rows.append(
            {
                "donor_id": donor_id,
                "subtype": subtype,
                "detected_cells": int(row[("cells", "Detected")]),
                "undetected_cells": int(row[("cells", "Undetected")]),
                "detected_median_umis": float(row[("median_total_umis", "Detected")]),
                "undetected_median_umis": float(row[("median_total_umis", "Undetected")]),
                "detected_median_non_hoxb7_umis": float(
                    row[("median_non_hoxb7_umis", "Detected")]
                ),
                "undetected_median_non_hoxb7_umis": float(
                    row[("median_non_hoxb7_umis", "Undetected")]
                ),
                "baseline_log2_non_hoxb7_umi_difference": det_log - undet_log,
                "detected_median_genes": float(row[("median_detected_genes", "Detected")]),
                "undetected_median_genes": float(row[("median_detected_genes", "Undetected")]),
                "detected_median_non_hoxb7_genes": float(
                    row[("median_non_hoxb7_detected_genes", "Detected")]
                ),
                "undetected_median_non_hoxb7_genes": float(
                    row[("median_non_hoxb7_detected_genes", "Undetected")]
                ),
            }
        )
    baseline_donor = pd.DataFrame(baseline_rows)

    all_match_rows: list[dict[str, object]] = []
    donor_caliper_rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []
    for caliper in CALIPERS_LOG2_UMI:
        for donor_id in sorted(eligible_ids):
            donor_cells = eligible_cells.loc[eligible_cells["donor_id"].eq(donor_id)]
            detected = donor_cells.loc[donor_cells["status"].eq("Detected")]
            undetected = donor_cells.loc[donor_cells["status"].eq("Undetected")]
            matches = _paired_sorted_indices(detected, undetected, caliper)
            donor_match_rows: list[dict[str, object]] = []
            for detected_index, undetected_index, log2_difference in matches:
                det_row = cells.loc[detected_index]
                undet_row = cells.loc[undetected_index]
                if det_row["donor_id"] != donor_id or undet_row["donor_id"] != donor_id:
                    raise RuntimeError("Depth match crossed donor boundaries.")
                match_row: dict[str, object] = {
                    "caliper_log2_umis": caliper,
                    "donor_id": donor_id,
                    "subtype": str(det_row["subtype"]),
                    "detected_cell_id": str(det_row["cell_id"]),
                    "undetected_cell_id": str(undet_row["cell_id"]),
                    "detected_non_hoxb7_umis": int(det_row["non_hoxb7_umis"]),
                    "undetected_non_hoxb7_umis": int(undet_row["non_hoxb7_umis"]),
                    "detected_total_umis": int(det_row["total_umis"]),
                    "undetected_total_umis": int(undet_row["total_umis"]),
                    "log2_non_hoxb7_umi_difference_detected_minus_undetected": log2_difference,
                    "non_hoxb7_umi_difference_detected_minus_undetected": int(
                        det_row["non_hoxb7_umis"] - undet_row["non_hoxb7_umis"]
                    ),
                    "total_umi_difference_detected_minus_undetected": int(
                        det_row["total_umis"] - undet_row["total_umis"]
                    ),
                    "non_hoxb7_detected_genes_difference_detected_minus_undetected": int(
                        det_row["non_hoxb7_detected_genes"]
                        - undet_row["non_hoxb7_detected_genes"]
                    ),
                    "detected_genes_difference_detected_minus_undetected": int(
                        det_row["detected_genes"] - undet_row["detected_genes"]
                    ),
                }
                donor_match_rows.append(match_row)
                all_match_rows.append(match_row)

            if donor_match_rows:
                match_frame = pd.DataFrame(donor_match_rows)
                donor_caliper_rows.append(
                    {
                        "caliper_log2_umis": caliper,
                        "donor_id": donor_id,
                        "subtype": str(donor_cells["subtype"].iloc[0]),
                        "matched_cell_pairs": int(len(match_frame)),
                        "median_log2_umi_difference": float(
                            match_frame[
                                "log2_non_hoxb7_umi_difference_detected_minus_undetected"
                            ].median()
                        ),
                        "median_absolute_log2_umi_difference": float(
                            match_frame[
                                "log2_non_hoxb7_umi_difference_detected_minus_undetected"
                            ].abs().median()
                        ),
                        "median_total_umi_difference": float(
                            match_frame[
                                "total_umi_difference_detected_minus_undetected"
                            ].median()
                        ),
                        "median_absolute_total_umi_difference": float(
                            match_frame[
                                "total_umi_difference_detected_minus_undetected"
                            ].abs().median()
                        ),
                        "median_non_hoxb7_umi_difference": float(
                            match_frame[
                                "non_hoxb7_umi_difference_detected_minus_undetected"
                            ].median()
                        ),
                        "median_absolute_non_hoxb7_umi_difference": float(
                            match_frame[
                                "non_hoxb7_umi_difference_detected_minus_undetected"
                            ].abs().median()
                        ),
                        "median_non_hoxb7_detected_genes_difference": float(
                            match_frame[
                                "non_hoxb7_detected_genes_difference_detected_minus_undetected"
                            ].median()
                        ),
                        "median_absolute_non_hoxb7_detected_genes_difference": float(
                            match_frame[
                                "non_hoxb7_detected_genes_difference_detected_minus_undetected"
                            ].abs().median()
                        ),
                        "median_detected_genes_difference": float(
                            match_frame[
                                "detected_genes_difference_detected_minus_undetected"
                            ].median()
                        ),
                        "median_absolute_detected_genes_difference": float(
                            match_frame[
                                "detected_genes_difference_detected_minus_undetected"
                            ].abs().median()
                        ),
                    }
                )

        per_donor = pd.DataFrame(
            [row for row in donor_caliper_rows if row["caliper_log2_umis"] == caliper]
        )
        donor_level = per_donor.loc[per_donor["matched_cell_pairs"].ge(1)]
        if donor_level.empty:
            raise RuntimeError(f"No matched pairs produced at caliper {caliper}.")
        matched_per_donor = donor_level["matched_cell_pairs"]
        matched_total = int(matched_per_donor.sum())
        used_cell_ids: set[str] = set()
        for row in all_match_rows:
            if row["caliper_log2_umis"] == caliper:
                used_cell_ids.add(str(row["detected_cell_id"]))
                used_cell_ids.add(str(row["undetected_cell_id"]))
        summary_rows.append(
            {
                "caliper_log2_umis": caliper,
                "maximum_umi_ratio_within_pair": float(2**caliper),
                "donors_with_any_matched_pairs": int(len(donor_level)),
                "donors_with_at_least_20_matched_pairs": int(
                    matched_per_donor.ge(20).sum()
                ),
                "median_retained_detected_cells_per_donor": float(matched_per_donor.median()),
                "minimum_retained_detected_cells_per_donor": int(matched_per_donor.min()),
                "median_retained_undetected_cells_per_donor": float(matched_per_donor.median()),
                "minimum_retained_undetected_cells_per_donor": int(matched_per_donor.min()),
                "matched_cell_pairs_total": matched_total,
                "eligible_detected_cells": eligible_detected_cell_count,
                "eligible_undetected_cells": eligible_undetected_cell_count,
                "detected_cell_retention_percent": float(
                    100 * matched_total / eligible_detected_cell_count
                ),
                "undetected_cell_retention_percent": float(
                    100 * matched_total / eligible_undetected_cell_count
                ),
                "median_pairs_per_donor": float(donor_level["matched_cell_pairs"].median()),
                "cells_reused_within_tolerance": False,
                "unique_cells_used_within_tolerance": int(len(used_cell_ids)),
                "median_absolute_log2_umi_difference": float(
                    donor_level["median_absolute_log2_umi_difference"].median()
                ),
                "median_log2_umi_difference_detected_minus_undetected": float(
                    donor_level["median_log2_umi_difference"].median()
                ),
                "median_donor_median_total_umi_difference": float(
                    donor_level["median_total_umi_difference"].median()
                ),
                "minimum_donor_median_total_umi_difference": float(
                    donor_level["median_total_umi_difference"].min()
                ),
                "median_donor_median_abs_total_umi_difference": float(
                    donor_level["median_absolute_total_umi_difference"].median()
                ),
                "median_donor_median_non_hoxb7_umi_difference": float(
                    donor_level["median_non_hoxb7_umi_difference"].median()
                ),
                "median_donor_median_abs_non_hoxb7_umi_difference": float(
                    donor_level["median_absolute_non_hoxb7_umi_difference"].median()
                ),
                "median_donor_median_non_hoxb7_detected_genes_difference": float(
                    donor_level["median_non_hoxb7_detected_genes_difference"].median()
                ),
                "minimum_donor_median_non_hoxb7_detected_genes_difference": float(
                    donor_level["median_non_hoxb7_detected_genes_difference"].min()
                ),
                "median_donor_median_abs_non_hoxb7_detected_genes_difference": float(
                    donor_level[
                        "median_absolute_non_hoxb7_detected_genes_difference"
                    ].median()
                ),
                "median_detected_genes_difference_detected_minus_undetected": float(
                    donor_level["median_detected_genes_difference"].median()
                ),
                "median_donor_median_abs_detected_genes_difference": float(
                    donor_level["median_absolute_detected_genes_difference"].median()
                ),
            }
        )

    sensitivity_summary = pd.DataFrame(summary_rows)
    all_matches = pd.DataFrame(all_match_rows)
    cell_tolerance_counts = pd.concat(
        [
            all_matches[["caliper_log2_umis", "detected_cell_id"]].rename(
                columns={"detected_cell_id": "cell_id"}
            ),
            all_matches[["caliper_log2_umis", "undetected_cell_id"]].rename(
                columns={"undetected_cell_id": "cell_id"}
            ),
        ],
        ignore_index=True,
    )
    tolerances_per_cell = cell_tolerance_counts.groupby("cell_id")[
        "caliper_log2_umis"
    ].nunique()
    reused_across_tolerances = set(
        tolerances_per_cell.loc[tolerances_per_cell.gt(1)].index.astype(str)
    )
    reuse_by_tolerance: list[dict[str, object]] = []
    for caliper in CALIPERS_LOG2_UMI:
        used = set(
            cell_tolerance_counts.loc[
                cell_tolerance_counts["caliper_log2_umis"].eq(caliper), "cell_id"
            ].astype(str)
        )
        reuse_by_tolerance.append(
            {
                "caliper_log2_umis": caliper,
                "cells_reused_across_tolerances": bool(used & reused_across_tolerances),
                "count_cells_reused_across_tolerances": len(used & reused_across_tolerances),
            }
        )
    sensitivity_summary = sensitivity_summary.merge(
        pd.DataFrame(reuse_by_tolerance), on="caliper_log2_umis", validate="one_to_one"
    )
    donor_caliper = pd.DataFrame(donor_caliper_rows)
    subtype_rows: list[dict[str, object]] = []
    for caliper in CALIPERS_LOG2_UMI:
        rows = donor_caliper.loc[
            donor_caliper["caliper_log2_umis"].eq(caliper)
            & donor_caliper["matched_cell_pairs"].ge(20)
        ]
        for subtype in ("ER+", "HER2+", "TNBC"):
            subtype_rows.append(
                {
                    "caliper_log2_umis": caliper,
                    "subtype": subtype,
                    "eligible_donors_with_at_least_20_matched_pairs": int(
                        rows["subtype"].eq(subtype).sum()
                    ),
                }
            )
    subtype_summary = pd.DataFrame(subtype_rows)

    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = "wu_hoxb7_depth_sensitivity_excluding_HOXB7"
    cells.to_csv(output_dir / f"{prefix}_cell_metrics.csv", index=False)
    donor_sizes.to_csv(output_dir / f"{prefix}_donor_sizes.csv", index=False)
    baseline_donor.to_csv(
        output_dir / f"{prefix}_baseline_by_donor.csv", index=False
    )
    donor_caliper.to_csv(
        output_dir / f"{prefix}_by_donor.csv", index=False
    )
    sensitivity_summary.to_csv(
        output_dir / f"{prefix}_summary.csv", index=False
    )
    subtype_summary.to_csv(
        output_dir / f"{prefix}_subtype_summary.csv", index=False
    )
    all_matches.to_csv(output_dir / f"{prefix}_matched_cells.csv", index=False)
    audit_columns = [
        "caliper_log2_umis",
        "maximum_umi_ratio_within_pair",
        "donors_with_at_least_20_matched_pairs",
        "median_retained_detected_cells_per_donor",
        "minimum_retained_detected_cells_per_donor",
        "median_retained_undetected_cells_per_donor",
        "minimum_retained_undetected_cells_per_donor",
        "detected_cell_retention_percent",
        "undetected_cell_retention_percent",
        "cells_reused_within_tolerance",
        "cells_reused_across_tolerances",
        "median_donor_median_total_umi_difference",
        "median_donor_median_abs_total_umi_difference",
        "median_detected_genes_difference_detected_minus_undetected",
        "median_donor_median_abs_detected_genes_difference",
        "median_donor_median_non_hoxb7_detected_genes_difference",
        "median_donor_median_abs_non_hoxb7_detected_genes_difference",
    ]
    sensitivity_summary.to_csv(
        output_dir / f"{prefix}_compact_audit.csv",
        columns=audit_columns,
        index=False,
    )
    _plot_sensitivity(
        baseline_donor,
        sensitivity_summary,
        donor_caliper,
        output_dir,
        prefix,
    )

    print(
        "HOXB7 depth sensitivity completed; matching used total UMIs excluding "
        "HOXB7. No DE performed."
    )
    print(
        "Eligible donors at 20 cells per arm:",
        donor_sizes.loc[donor_sizes["eligible_at_20_per_arm"]]
        .groupby("subtype")["donor_id"]
        .nunique()
        .to_dict(),
    )
    print(sensitivity_summary.loc[:, audit_columns].to_string(index=False))
    print("\nSubtype composition among donors with at least 20 matched pairs:")
    print(subtype_summary.to_string(index=False))


def _plot_sensitivity(
    baseline: pd.DataFrame,
    summary: pd.DataFrame,
    donor_caliper: pd.DataFrame,
    output_dir: Path,
    prefix: str,
) -> None:
    calipers = [None, *CALIPERS_LOG2_UMI]
    labels = ["Unmatched", *[f"±{caliper:g}" for caliper in CALIPERS_LOG2_UMI]]
    colors = {"ER+": "#0072B2", "HER2+": "#D55E00", "TNBC": "#009E73"}
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.7), constrained_layout=True)

    for subtype, color in colors.items():
        values: list[list[float]] = []
        for caliper in calipers:
            if caliper is None:
                values.append(
                    baseline.loc[
                        baseline["subtype"].eq(subtype),
                        "baseline_log2_non_hoxb7_umi_difference",
                    ]
                    .astype(float)
                    .tolist()
                )
            else:
                values.append(
                    donor_caliper.loc[
                        donor_caliper["subtype"].eq(subtype)
                        & donor_caliper["caliper_log2_umis"].eq(caliper),
                        "median_log2_umi_difference",
                    ]
                    .astype(float)
                    .tolist()
                )
        positions = np.arange(len(calipers)) + ({"ER+": -0.18, "HER2+": 0, "TNBC": 0.18}[subtype])
        for position, group in zip(positions, values):
            if group:
                axes[0].scatter(
                    np.full(len(group), position),
                    group,
                    color=color,
                    s=24,
                    alpha=0.8,
                    label=subtype if position == positions[0] else None,
                )

    axes[0].axhline(0, color="black", linewidth=1, linestyle="--")
    axes[0].set_xticks(range(len(labels)), labels)
    axes[0].set_ylabel("Donor median log2 non-HOXB7 UMIs: detected − undetected")
    axes[0].set_title("Matching metric imbalance")
    axes[0].legend(title="Subtype", frameon=False, fontsize=8)
    axes[0].grid(axis="y", alpha=0.2)

    x = np.arange(len(summary))
    bars = axes[1].bar(
        x,
        summary["donors_with_at_least_20_matched_pairs"],
        color="#4C78A8",
        alpha=0.9,
    )
    axes[1].set_xticks(
        x,
        [
            f"±{row.caliper_log2_umis:g}\n(≤{row.maximum_umi_ratio_within_pair:.2f}×)"
            for row in summary.itertuples()
        ],
    )
    axes[1].set_ylabel("Donors with ≥20 matched pairs (of 12)")
    axes[1].set_title("Donor coverage after depth matching")
    axes[1].set_ylim(0, 13)
    axes[1].grid(axis="y", alpha=0.2)
    axes[1].bar_label(bars, padding=2)
    fig.suptitle("HOXB7-excluded depth matching sensitivity (no DE performed)")
    fig.savefig(
        output_dir / f"{prefix}.png",
        dpi=220,
        bbox_inches="tight",
    )
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    _run_analysis(args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
