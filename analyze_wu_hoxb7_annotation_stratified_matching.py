"""Sensitivity analysis matching HOXB7 groups within donor and epithelial state."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyze_wu_hoxb7_depth_sensitivity import (
    CALIPERS_LOG2_UMI,
    HOXB7,
    MALIGNANT_LABEL,
    _eligible_donors,
    _paired_sorted_indices,
)
from hox_detectability import _load_wu


ROOT = Path(__file__).parent
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
MINIMUM_CELLS_PER_ARM = 20


def _load_cell_metrics() -> pd.DataFrame:
    matrix, genes, metadata = _load_wu()
    required = {
        "orig.ident",
        "celltype_major",
        "subtype",
        "celltype_subset",
    }
    missing = required - set(metadata.columns)
    if missing:
        raise RuntimeError(f"Wu metadata lacks required columns: {sorted(missing)}")
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique.")
    if HOXB7 not in genes:
        raise RuntimeError(f"{HOXB7} is missing from Wu gene symbols.")
    if not metadata.index.is_unique:
        raise RuntimeError("Wu metadata cell IDs are not unique.")

    malignant = metadata.loc[
        metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    ].copy()
    if malignant.empty or malignant["orig.ident"].isna().any():
        raise RuntimeError("Wu malignant epithelial cells are empty or lack donor IDs.")
    if malignant["celltype_subset"].isna().any():
        raise RuntimeError("Malignant epithelial cells have missing celltype_subset labels.")

    positions = metadata.index.get_indexer(malignant.index)
    if np.any(positions < 0):
        raise RuntimeError("Could not align malignant cells to the expression matrix.")
    selected = matrix[:, positions]
    hoxb7_index = genes.index(HOXB7)
    hoxb7_counts = np.asarray(matrix[hoxb7_index, positions].toarray()).ravel()
    total_umis = np.asarray(selected.sum(axis=0)).ravel().astype(np.int64)
    detected_genes = np.asarray((selected > 0).sum(axis=0)).ravel().astype(np.int64)
    non_hoxb7_umis = total_umis - hoxb7_counts.astype(np.int64)

    mito_indices = [i for i, gene in enumerate(genes) if gene.upper().startswith("MT-")]
    if not mito_indices:
        raise RuntimeError("No mitochondrial genes with MT- symbols were found.")
    mitochondrial_umis = np.asarray(selected[mito_indices, :].sum(axis=0)).ravel()
    if np.any(total_umis <= 0) or np.any(non_hoxb7_umis <= 0):
        raise RuntimeError("Encountered a malignant cell with zero total or non-HOXB7 UMIs.")
    if np.any(hoxb7_counts < 0) or not np.equal(
        hoxb7_counts, np.floor(hoxb7_counts)
    ).all():
        raise RuntimeError("HOXB7 values are not non-negative integer raw counts.")

    return pd.DataFrame(
        {
            "cell_id": malignant.index.astype(str),
            "donor_id": malignant["orig.ident"].astype(str).to_numpy(),
            "subtype": malignant["subtype"].fillna("unknown").astype(str).to_numpy(),
            "epithelial_state": malignant["celltype_subset"].astype(str).to_numpy(),
            "status": np.where(hoxb7_counts > 0, "Detected", "Undetected"),
            "total_umis": total_umis,
            "non_hoxb7_umis": non_hoxb7_umis,
            "log2_non_hoxb7_umis": np.log2(non_hoxb7_umis),
            "detected_genes": detected_genes,
            "mitochondrial_fraction_percent": mitochondrial_umis / total_umis * 100,
        }
    )


def _match_within_donor_state(cells: pd.DataFrame) -> pd.DataFrame:
    donor_sizes = _eligible_donors(cells)
    eligible_donors = set(
        donor_sizes.loc[donor_sizes["eligible_at_20_per_arm"], "donor_id"].astype(str)
    )
    if len(eligible_donors) != 12:
        raise RuntimeError("Expected 12 donors with at least 20 HOXB7 cells per arm.")
    eligible_cells = cells.loc[cells["donor_id"].isin(eligible_donors)].copy()

    result: list[dict[str, object]] = []
    for tolerance in CALIPERS_LOG2_UMI:
        for (donor_id, state), stratum in eligible_cells.groupby(
            ["donor_id", "epithelial_state"], sort=True
        ):
            detected = stratum.loc[stratum["status"].eq("Detected")]
            undetected = stratum.loc[stratum["status"].eq("Undetected")]
            matches = _paired_sorted_indices(detected, undetected, tolerance)
            for detected_index, undetected_index, log2_difference in matches:
                det = cells.loc[detected_index]
                undet = cells.loc[undetected_index]
                if det["donor_id"] != donor_id or undet["donor_id"] != donor_id:
                    raise RuntimeError("A pair crossed donor boundaries.")
                if (
                    det["epithelial_state"] != state
                    or undet["epithelial_state"] != state
                ):
                    raise RuntimeError("A pair crossed epithelial-state boundaries.")
                result.append(
                    {
                        "caliper_log2_non_hoxb7_umis": tolerance,
                        "donor_id": str(donor_id),
                        "subtype": str(det["subtype"]),
                        "epithelial_state": str(state),
                        "detected_cell_id": str(det["cell_id"]),
                        "undetected_cell_id": str(undet["cell_id"]),
                        "detected_non_hoxb7_umis": int(det["non_hoxb7_umis"]),
                        "undetected_non_hoxb7_umis": int(undet["non_hoxb7_umis"]),
                        "log2_non_hoxb7_umi_difference": float(log2_difference),
                        "total_umi_difference_detected_minus_undetected": int(
                            det["total_umis"] - undet["total_umis"]
                        ),
                        "detected_gene_difference_detected_minus_undetected": int(
                            det["detected_genes"] - undet["detected_genes"]
                        ),
                        "mitochondrial_fraction_difference_pp_detected_minus_undetected": float(
                            det["mitochondrial_fraction_percent"]
                            - undet["mitochondrial_fraction_percent"]
                        ),
                    }
                )
    matches = pd.DataFrame(result)
    if matches.empty:
        raise RuntimeError("No matched pairs produced under donor-state matching.")
    return matches


def _summarize(
    cells: pd.DataFrame, matches: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    donor_state_sizes = (
        cells.groupby(["donor_id", "subtype", "epithelial_state", "status"], sort=True)
        .size()
        .unstack("status", fill_value=0)
        .reset_index()
    )
    for status in ("Detected", "Undetected"):
        if status not in donor_state_sizes:
            donor_state_sizes[status] = 0
    donor_state_sizes = donor_state_sizes.rename(
        columns={"Detected": "detected_cells", "Undetected": "undetected_cells"}
    )
    eligible_donors = set(
        _eligible_donors(cells)
        .query("eligible_at_20_per_arm")["donor_id"]
        .astype(str)
    )
    donor_state_sizes = donor_state_sizes.loc[
        donor_state_sizes["donor_id"].isin(eligible_donors)
    ].copy()
    donor_state_sizes["both_arms_present"] = (
        donor_state_sizes["detected_cells"].gt(0)
        & donor_state_sizes["undetected_cells"].gt(0)
    )

    donor_state_pair_counts = (
        matches.groupby(
            ["caliper_log2_non_hoxb7_umis", "donor_id", "subtype", "epithelial_state"],
            sort=True,
        )
        .size()
        .rename("matched_pairs")
        .reset_index()
    )
    donor_pair_counts = (
        donor_state_pair_counts.groupby(
            ["caliper_log2_non_hoxb7_umis", "donor_id", "subtype"], sort=True
        )["matched_pairs"]
        .sum()
        .reset_index()
    )

    all_arm_cells = donor_state_sizes["detected_cells"].sum()
    all_undetected_cells = donor_state_sizes["undetected_cells"].sum()
    eligible_stratum_count = int(donor_state_sizes["both_arms_present"].sum())
    summary_rows: list[dict[str, object]] = []
    for tolerance in CALIPERS_LOG2_UMI:
        selected = matches.loc[matches["caliper_log2_non_hoxb7_umis"].eq(tolerance)]
        state_counts = donor_state_pair_counts.loc[
            donor_state_pair_counts["caliper_log2_non_hoxb7_umis"].eq(tolerance)
        ]
        donor_counts = donor_pair_counts.loc[
            donor_pair_counts["caliper_log2_non_hoxb7_umis"].eq(tolerance)
        ]
        used_detected = selected["detected_cell_id"].nunique()
        used_undetected = selected["undetected_cell_id"].nunique()
        donor_medians = (
            selected.groupby("donor_id", sort=True)
            .agg(
                total_umi_difference=(
                    "total_umi_difference_detected_minus_undetected",
                    "median",
                ),
                detected_gene_difference=(
                    "detected_gene_difference_detected_minus_undetected",
                    "median",
                ),
                mito_difference_pp=(
                    "mitochondrial_fraction_difference_pp_detected_minus_undetected",
                    "median",
                ),
            )
            .reset_index()
        )
        summary_rows.append(
            {
                "caliper_log2_non_hoxb7_umis": tolerance,
                "maximum_non_hoxb7_umi_ratio": float(2**tolerance),
                "matched_pairs": int(len(selected)),
                "donors_with_matched_pairs": int(selected["donor_id"].nunique()),
                "donors_with_at_least_20_pairs": int(
                    donor_counts["matched_pairs"].ge(MINIMUM_CELLS_PER_ARM).sum()
                ),
                "eligible_donor_state_strata": eligible_stratum_count,
                "donor_state_strata_with_pairs": int(len(state_counts)),
                "donor_state_strata_with_at_least_20_pairs": int(
                    state_counts["matched_pairs"].ge(MINIMUM_CELLS_PER_ARM).sum()
                ),
                "median_matched_cells_per_donor": float(
                    donor_counts["matched_pairs"].median()
                ),
                "minimum_matched_cells_per_donor": int(
                    donor_counts["matched_pairs"].min()
                ),
                "detected_cells_retained_percent": 100 * used_detected / all_arm_cells,
                "undetected_cells_retained_percent": (
                    100 * used_undetected / all_undetected_cells
                ),
                "annotation_concordance_percent": 100.0,
                "cells_reused_within_tolerance": bool(
                    selected["detected_cell_id"].duplicated().any()
                    or selected["undetected_cell_id"].duplicated().any()
                ),
                "median_donor_median_total_umi_difference": float(
                    donor_medians["total_umi_difference"].median()
                ),
                "median_absolute_donor_median_total_umi_difference": float(
                    donor_medians["total_umi_difference"].abs().median()
                ),
                "median_donor_median_detected_gene_difference": float(
                    donor_medians["detected_gene_difference"].median()
                ),
                "median_absolute_donor_median_detected_gene_difference": float(
                    donor_medians["detected_gene_difference"].abs().median()
                ),
                "median_donor_median_mito_difference_pp": float(
                    donor_medians["mito_difference_pp"].median()
                ),
                "median_absolute_donor_median_mito_difference_pp": float(
                    donor_medians["mito_difference_pp"].abs().median()
                ),
            }
        )
    summary = pd.DataFrame(summary_rows)

    state_summary = (
        donor_state_pair_counts.groupby(
            ["caliper_log2_non_hoxb7_umis", "epithelial_state"], sort=True
        )
        .agg(
            donor_state_strata=("donor_id", "size"),
            matched_pairs=("matched_pairs", "sum"),
            donors=("donor_id", "nunique"),
            minimum_pairs_per_stratum=("matched_pairs", "min"),
            median_pairs_per_stratum=("matched_pairs", "median"),
            strata_with_at_least_20_pairs=(
                "matched_pairs",
                lambda values: int(values.ge(MINIMUM_CELLS_PER_ARM).sum()),
            ),
        )
        .reset_index()
    )
    return summary, donor_state_sizes, donor_state_pair_counts, state_summary


def _plot_summary(summary: pd.DataFrame, output_path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    x = np.arange(len(summary))
    axes[0, 0].plot(
        x,
        summary["detected_cells_retained_percent"],
        marker="o",
        linewidth=2,
        label="Detected retained",
        color="#0072B2",
    )
    axes[0, 0].plot(
        x,
        summary["undetected_cells_retained_percent"],
        marker="o",
        linewidth=2,
        label="Undetected retained",
        color="#D55E00",
    )
    axes[0, 0].set_xticks(
        x, [f"±{value:g}" for value in summary["caliper_log2_non_hoxb7_umis"]]
    )
    axes[0, 0].set_xlabel("Log₂ non-HOXB7 UMI caliper")
    axes[0, 0].set_ylabel("Eligible cells retained (%)")
    axes[0, 0].set_ylim(0, 100)
    axes[0, 0].set_title("Cell retention")
    axes[0, 0].legend(frameon=False)
    axes[0, 0].grid(axis="y", alpha=0.2)

    axes[0, 1].plot(
        x,
        summary["median_absolute_donor_median_total_umi_difference"],
        marker="o",
        linewidth=2,
        color="#E69F00",
    )
    axes[0, 1].set_xticks(
        x, [f"±{value:g}" for value in summary["caliper_log2_non_hoxb7_umis"]]
    )
    axes[0, 1].set_xlabel("Log₂ non-HOXB7 UMI caliper")
    axes[0, 1].set_ylabel("Median absolute donor-level residual UMIs")
    axes[0, 1].set_title("Total UMI residual")
    axes[0, 1].grid(axis="y", alpha=0.2)

    axes[1, 0].plot(
        x,
        summary["median_absolute_donor_median_detected_gene_difference"],
        marker="o",
        linewidth=2,
        label="Detected genes",
        color="#009E73",
    )
    axes[1, 0].set_xticks(
        x, [f"±{value:g}" for value in summary["caliper_log2_non_hoxb7_umis"]]
    )
    axes[1, 0].set_xlabel("Log₂ non-HOXB7 UMI caliper")
    axes[1, 0].set_ylabel("Median absolute donor-level residual genes")
    axes[1, 0].set_title("Detected-gene residual")
    axes[1, 0].grid(axis="y", alpha=0.2)

    axes[1, 1].plot(
        x,
        summary["median_absolute_donor_median_mito_difference_pp"],
        marker="s",
        linewidth=2,
        label="Mito fraction (pp)",
        color="#CC79A7",
    )
    axes[1, 1].set_xticks(
        x, [f"±{value:g}" for value in summary["caliper_log2_non_hoxb7_umis"]]
    )
    axes[1, 1].set_xlabel("Log₂ non-HOXB7 UMI caliper")
    axes[1, 1].set_ylabel("Median absolute donor-level difference (pp)")
    axes[1, 1].set_title("Mitochondrial-fraction residual")
    axes[1, 1].grid(axis="y", alpha=0.2)
    fig.suptitle("HOXB7 matching within donor and epithelial state")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _write_compact_table(summary: pd.DataFrame, output_path: Path) -> None:
    rows = []
    for row in summary.itertuples():
        rows.append(
            [
                f"±{row.caliper_log2_non_hoxb7_umis:g} ({row.maximum_non_hoxb7_umi_ratio:.2f}×)",
                f"{row.matched_pairs:,}",
                f"{row.donors_with_at_least_20_pairs}/12",
                f"{row.donor_state_strata_with_at_least_20_pairs}/"
                f"{row.eligible_donor_state_strata}",
                f"{row.detected_cells_retained_percent:.1f}% / "
                f"{row.undetected_cells_retained_percent:.1f}%",
                f"{row.median_absolute_donor_median_total_umi_difference:.1f}",
                f"{row.median_absolute_donor_median_detected_gene_difference:.1f}",
                f"{row.median_absolute_donor_median_mito_difference_pp:.3f} pp",
            ]
        )
    columns = [
        "Caliper\n(max ratio)",
        "Pairs",
        "Donors",
        "State strata\n≥20 / eligible",
        "Retained\nD / U",
        "Residual\nUMIs*",
        "Residual\ngenes*",
        "Residual\nmito*",
    ]
    fig, ax = plt.subplots(figsize=(14, 3.0))
    ax.axis("off")
    table = ax.table(
        cellText=rows,
        colLabels=columns,
        cellLoc="center",
        colLoc="center",
        loc="center",
        colWidths=[0.13, 0.09, 0.09, 0.16, 0.14, 0.13, 0.13, 0.12],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1, 1.65)
    for (row, _column), cell in table.get_celld().items():
        if row == 0:
            cell.set_facecolor("#243746")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor("#F1F4F7" if row % 2 else "white")
            cell.set_edgecolor("#D5DCE2")
    fig.suptitle(
        "HOXB7 matched within donor and epithelial annotation",
        fontsize=14,
        weight="bold",
        y=0.97,
    )
    fig.text(
        0.02,
        0.04,
        "*Median absolute donor-level median paired difference. Matching uses "
        "log₂ total UMIs excluding HOXB7; no DE performed. Epithelial labels match by construction. "
        "D / U = detected / undetected.",
        fontsize=8,
        color="#444444",
    )
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _run(output_dir: Path) -> None:
    cells = _load_cell_metrics()
    matches = _match_within_donor_state(cells)
    summary, donor_state_sizes, donor_state_pairs, state_summary = _summarize(
        cells, matches
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = "wu_hoxb7_donor_state_matching"
    matches.to_csv(output_dir / f"{prefix}_matched_cells.csv", index=False)
    summary.to_csv(output_dir / f"{prefix}_summary.csv", index=False)
    donor_state_sizes.to_csv(output_dir / f"{prefix}_eligible_stratum_sizes.csv", index=False)
    donor_state_pairs.to_csv(
        output_dir / f"{prefix}_donor_state_pair_counts.csv", index=False
    )
    state_summary.to_csv(output_dir / f"{prefix}_state_summary.csv", index=False)
    _plot_summary(summary, output_dir / f"{prefix}_summary.png")
    _write_compact_table(summary, output_dir / f"{prefix}_audit.png")
    print("Donor + epithelial-state matching completed; no DE performed.")
    print(summary.to_string(index=False))
    print("\nMatched strata by epithelial state:")
    print(state_summary.to_string(index=False))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    _run(args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
