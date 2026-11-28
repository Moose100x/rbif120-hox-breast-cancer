"""Summarize within-donor HOX-detected versus undetected cell feasibility."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import wilcoxon

from hox_detectability import _load_wu


ROOT = Path(__file__).parent
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
PRIORITY_HOX_GENES = ("HOXB7", "HOXB9", "HOXB13", "HOXD3")
MINIMUM_PER_ARM_THRESHOLDS = (5, 10, 20, 50, 100)
MALIGNANT_LABEL = "Cancer Epithelial"


def _summarize_feasibility() -> tuple[
    pd.DataFrame, pd.DataFrame, sparse.csr_matrix, list[str], pd.DataFrame
]:
    matrix, genes, metadata = _load_wu()
    if "subtype" not in metadata:
        raise RuntimeError("Wu metadata lacks the subtype annotation.")
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique.")

    gene_index = {gene: index for index, gene in enumerate(genes)}
    missing_genes = set(PRIORITY_HOX_GENES) - set(gene_index)
    if missing_genes:
        raise RuntimeError(f"Priority HOX genes missing from Wu matrix: {sorted(missing_genes)}")

    malignant = metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    malignant_metadata = metadata.loc[malignant]
    if malignant_metadata.empty:
        raise RuntimeError(f"No Wu cells found for cell type {MALIGNANT_LABEL!r}.")
    if malignant_metadata["orig.ident"].isna().any():
        raise RuntimeError("Wu malignant epithelial cells contain missing donor IDs.")

    donor_rows: list[dict[str, object]] = []
    for donor_id, cells in malignant_metadata.groupby("orig.ident", sort=True):
        positions = metadata.index.get_indexer(cells.index)
        if np.any(positions < 0):
            raise RuntimeError(f"Could not align metadata rows for donor {donor_id}.")

        subtypes = cells["subtype"].dropna().astype(str).value_counts()
        subtype = str(subtypes.index[0]) if len(subtypes) else "unknown"
        for gene in PRIORITY_HOX_GENES:
            gene_counts = np.asarray(matrix[gene_index[gene], positions].toarray()).ravel()
            detected_cells = int(np.count_nonzero(gene_counts > 0))
            zero_cells = int(np.count_nonzero(gene_counts == 0))
            if detected_cells + zero_cells != len(positions):
                raise RuntimeError(
                    f"Unexpected non-integer or negative count for {gene}, donor {donor_id}."
                )
            row: dict[str, object] = {
                "donor_id": str(donor_id),
                "subtype": subtype,
                "gene": gene,
                "malignant_epithelial_cells": int(len(positions)),
                "hox_detected_cells_raw_count_gt_0": detected_cells,
                "hox_zero_count_cells": zero_cells,
            }
            for threshold in MINIMUM_PER_ARM_THRESHOLDS:
                row[f"feasible_at_{threshold}_cells_per_arm"] = (
                    detected_cells >= threshold and zero_cells >= threshold
                )
            donor_rows.append(row)

    donor_frame = pd.DataFrame(donor_rows)
    donor_total = donor_frame["donor_id"].nunique()
    summary_rows: list[dict[str, object]] = []
    for gene in PRIORITY_HOX_GENES:
        gene_frame = donor_frame.loc[donor_frame["gene"].eq(gene)]
        for threshold in MINIMUM_PER_ARM_THRESHOLDS:
            feasible = gene_frame.loc[
                gene_frame[f"feasible_at_{threshold}_cells_per_arm"]
            ]
            summary_rows.append(
                {
                    "gene": gene,
                    "minimum_cells_per_arm": threshold,
                    "feasible_donors": int(len(feasible)),
                    "total_donors": int(donor_total),
                    "feasible_donor_ids": ";".join(feasible["donor_id"].astype(str)),
                }
            )
    return donor_frame, pd.DataFrame(summary_rows), matrix, genes, metadata


def _plot_feasibility(summary: pd.DataFrame, output_path: Path) -> None:
    colors = {
        "HOXB7": "#0072B2",
        "HOXB9": "#D55E00",
        "HOXB13": "#009E73",
        "HOXD3": "#CC79A7",
    }
    fig, ax = plt.subplots(figsize=(8.5, 5.2), constrained_layout=True)
    for gene in PRIORITY_HOX_GENES:
        gene_summary = summary.loc[summary["gene"].eq(gene)]
        x = gene_summary["minimum_cells_per_arm"].to_numpy()
        y = gene_summary["feasible_donors"].to_numpy()
        ax.plot(x, y, marker="o", linewidth=2, markersize=6, label=gene, color=colors[gene])
        for threshold, count in zip(x, y):
            offset = (-12, 7) if gene == "HOXD3" and count == 0 else (0, 7)
            ax.annotate(
                str(count),
                (threshold, count),
                xytext=offset,
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8,
                color=colors[gene],
            )

    ax.set(
        title="Within-donor HOX detected/undetected cell feasibility",
        xlabel="Minimum cells required in each arm",
        ylabel="Donors meeting both-arm minimum (of 20)",
        xticks=MINIMUM_PER_ARM_THRESHOLDS,
        ylim=(-0.7, 21.5),
    )
    ax.grid(axis="y", alpha=0.25)
    ax.legend(title="HOX gene", frameon=False, ncol=2, loc="upper right")
    fig.text(
        0.5,
        -0.02,
        "Detected = raw HOX count > 0; undetected = raw count = 0. Counts label each point.",
        ha="center",
        fontsize=9,
    )
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _summarize_hoxb7_depth(
    matrix: sparse.csr_matrix,
    genes: list[str],
    metadata: pd.DataFrame,
    feasibility: pd.DataFrame,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
]:
    gene_index = {gene: index for index, gene in enumerate(genes)}
    if "HOXB7" not in gene_index:
        raise RuntimeError("HOXB7 is missing from the Wu count matrix.")

    malignant = metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    cells = metadata.loc[malignant]
    positions = metadata.index.get_indexer(cells.index)
    if np.any(positions < 0):
        raise RuntimeError("Could not align malignant epithelial cells to the count matrix.")
    counts = matrix[:, positions]
    hoxb7_counts = np.asarray(matrix[gene_index["HOXB7"], positions].toarray()).ravel()
    total_umis = np.asarray(counts.sum(axis=0)).ravel().astype(np.int64)
    detected_genes = np.asarray((counts > 0).sum(axis=0)).ravel().astype(np.int64)
    if np.any(total_umis <= 0):
        raise RuntimeError("A malignant epithelial cell has zero total UMIs.")
    if len(cells) != len(hoxb7_counts) or len(cells) != len(total_umis):
        raise RuntimeError("HOXB7 detection and per-cell QC arrays have inconsistent lengths.")

    cell_metrics = pd.DataFrame(
        {
            "cell_id": cells.index.astype(str),
            "donor_id": cells["orig.ident"].astype(str).to_numpy(),
            "subtype": cells["subtype"].astype(str).to_numpy(),
            "hoxb7_detection_status": np.where(hoxb7_counts > 0, "Detected", "Undetected"),
            "total_umis": total_umis,
            "detected_genes": detected_genes,
        }
    )
    donor_sizes = feasibility.loc[feasibility["gene"].eq("HOXB7")].copy()
    donor_sizes["eligible_at_20_cells_per_arm"] = donor_sizes[
        "feasible_at_20_cells_per_arm"
    ].astype(bool)
    subtype_counts = (
        donor_sizes.groupby("subtype", sort=True)
        .agg(
            total_donors=("donor_id", "nunique"),
            eligible_donors=("eligible_at_20_cells_per_arm", "sum"),
        )
        .reset_index()
    )
    eligible_by_subtype = (
        donor_sizes.loc[donor_sizes["eligible_at_20_cells_per_arm"]]
        .groupby("subtype")["donor_id"]
        .nunique()
        .to_dict()
    )
    subtype_counts["eligible_subtype_donor_ids"] = subtype_counts["subtype"].map(
        lambda subtype: ";".join(
            donor_sizes.loc[
                donor_sizes["eligible_at_20_cells_per_arm"]
                & donor_sizes["subtype"].eq(subtype),
                "donor_id",
            ].astype(str)
        )
    )
    donor_sizes["eligible_subtype_donor_count"] = donor_sizes["subtype"].map(
        eligible_by_subtype
    ).fillna(0).astype(int)

    cell_summary = (
        cell_metrics.groupby("hoxb7_detection_status", sort=False)
        .agg(
            cells=("cell_id", "size"),
            median_total_umis=("total_umis", "median"),
            q1_total_umis=("total_umis", lambda values: values.quantile(0.25)),
            q3_total_umis=("total_umis", lambda values: values.quantile(0.75)),
            median_detected_genes=("detected_genes", "median"),
            q1_detected_genes=("detected_genes", lambda values: values.quantile(0.25)),
            q3_detected_genes=("detected_genes", lambda values: values.quantile(0.75)),
        )
        .reset_index()
    )

    donor_depth = (
        cell_metrics.groupby(["donor_id", "subtype", "hoxb7_detection_status"], sort=True)
        .agg(
            cells=("cell_id", "size"),
            median_total_umis=("total_umis", "median"),
            median_detected_genes=("detected_genes", "median"),
        )
        .reset_index()
    )
    donor_depth = donor_depth.merge(
        donor_sizes[
            [
                "donor_id",
                "hox_detected_cells_raw_count_gt_0",
                "hox_zero_count_cells",
                "eligible_at_20_cells_per_arm",
            ]
        ],
        on="donor_id",
        how="left",
        validate="many_to_one",
    )
    eligible_depth = donor_depth.loc[donor_depth["eligible_at_20_cells_per_arm"]]
    paired_rows: list[dict[str, object]] = []
    for metric in ("median_total_umis", "median_detected_genes"):
        paired = eligible_depth.pivot(
            index="donor_id", columns="hoxb7_detection_status", values=metric
        ).dropna(subset=["Detected", "Undetected"])
        if paired.empty:
            raise RuntimeError("No eligible donors have paired HOXB7 detection groups.")
        test = wilcoxon(paired["Detected"], paired["Undetected"], alternative="two-sided")
        differences = paired["Detected"] - paired["Undetected"]
        paired_rows.append(
            {
                "metric": metric,
                "eligible_donors_paired": int(len(paired)),
                "median_detected_group_donor_median": float(paired["Detected"].median()),
                "median_undetected_group_donor_median": float(paired["Undetected"].median()),
                "median_paired_difference_detected_minus_undetected": float(
                    differences.median()
                ),
                "wilcoxon_signed_rank_p_value_exploratory": float(test.pvalue),
            }
        )
    paired_summary = pd.DataFrame(paired_rows)
    return cell_metrics, cell_summary, donor_sizes, subtype_counts, donor_depth, paired_summary


def _plot_hoxb7_depth(
    cell_metrics: pd.DataFrame,
    donor_depth: pd.DataFrame,
    output_path: Path,
) -> None:
    statuses = ("Detected", "Undetected")
    colors = {"Detected": "#0072B2", "Undetected": "#999999"}
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)

    for ax, metric, ylabel in (
        (axes[0, 0], "total_umis", "Total UMIs per cell"),
        (axes[0, 1], "detected_genes", "Detected genes per cell"),
    ):
        values = [
            cell_metrics.loc[
                cell_metrics["hoxb7_detection_status"].eq(status), metric
            ].to_numpy()
            for status in statuses
        ]
        boxplot = ax.boxplot(
            values,
            tick_labels=statuses,
            showfliers=False,
            patch_artist=True,
            medianprops={"color": "black", "linewidth": 1.5},
            boxprops={"alpha": 0.8},
        )
        for patch, status in zip(boxplot["boxes"], statuses):
            patch.set_facecolor(colors[status])
        ax.set_ylabel(ylabel)
        ax.set_title("All malignant cells (pooled, descriptive)")
        ax.grid(axis="y", alpha=0.2)
    axes[0, 0].set_yscale("log")

    paired = donor_depth.loc[donor_depth["eligible_at_20_cells_per_arm"]]
    donor_order = sorted(paired["donor_id"].unique())
    for ax, metric, ylabel in (
        (axes[1, 0], "median_total_umis", "Donor median total UMIs"),
        (axes[1, 1], "median_detected_genes", "Donor median detected genes"),
    ):
        wide = paired.pivot(
            index="donor_id", columns="hoxb7_detection_status", values=metric
        ).reindex(donor_order)
        for donor_id, row in wide.iterrows():
            ax.plot(
                [0, 1],
                [row["Detected"], row["Undetected"]],
                color="#999999",
                alpha=0.55,
                linewidth=0.9,
                zorder=1,
            )
        for x, status in enumerate(statuses):
            ax.scatter(
                np.full(len(wide), x),
                wide[status],
                color=colors[status],
                s=24,
                zorder=2,
            )
        ax.set_xticks([0, 1], statuses)
        ax.set_ylabel(ylabel)
        ax.set_title("Paired donor medians (n=12 eligible donors)")
        ax.grid(axis="y", alpha=0.2)
    axes[1, 0].set_yscale("log")
    fig.suptitle("Sequencing depth by HOXB7 detection status", fontsize=14)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_hoxb7_donor_sizes(donor_sizes: pd.DataFrame, output_path: Path) -> None:
    subtype_colors = {"ER+": "#0072B2", "HER2+": "#D55E00", "TNBC": "#009E73"}
    order = {"ER+": 0, "HER2+": 1, "TNBC": 2}
    ordered = donor_sizes.assign(
        subtype_order=donor_sizes["subtype"].map(order).fillna(99)
    ).sort_values(["subtype_order", "donor_id"])
    labels = [
        f"{row.donor_id} [{row.subtype}]{' *' if row.eligible_at_20_cells_per_arm else ''}"
        for row in ordered.itertuples()
    ]
    positions = np.arange(len(ordered))
    colors = [subtype_colors.get(subtype, "#666666") for subtype in ordered["subtype"]]
    fig, axes = plt.subplots(1, 2, figsize=(11, 8), sharey=True, constrained_layout=True)
    for ax, column, title in (
        (axes[0], "hox_detected_cells_raw_count_gt_0", "Detected cells"),
        (axes[1], "hox_zero_count_cells", "Undetected cells"),
    ):
        ax.barh(positions, ordered[column], color=colors, alpha=0.85)
        ax.axvline(20, color="black", linestyle="--", linewidth=1, label="20-cell minimum")
        ax.set_title(title)
        ax.set_xlabel("Malignant epithelial cells")
        ax.grid(axis="x", alpha=0.2)
        ax.invert_yaxis()
    axes[0].set_yticks(positions, labels)
    axes[0].set_ylabel("Donor [subtype] (* = ≥20 cells in both arms)")
    axes[1].legend(frameon=False, loc="lower right")
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=color, label=subtype)
        for subtype, color in subtype_colors.items()
    ]
    axes[0].legend(handles=handles, title="Tumor subtype", frameon=False, loc="lower right")
    fig.suptitle("HOXB7-detected and undetected group sizes by donor")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()

    donor_frame, summary, matrix, genes, metadata = _summarize_feasibility()
    (
        cell_metrics,
        cell_summary,
        donor_sizes,
        subtype_counts,
        donor_depth,
        paired_summary,
    ) = _summarize_hoxb7_depth(matrix, genes, metadata, donor_frame)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    donor_output = args.output_dir / "wu_hox_within_donor_feasibility.csv"
    summary_output = args.output_dir / "wu_hox_within_donor_feasibility_summary.csv"
    figure_output = args.output_dir / "wu_hox_within_donor_feasibility.png"
    depth_cell_output = args.output_dir / "wu_hoxb7_detection_depth_cell_metrics.csv"
    depth_summary_output = args.output_dir / "wu_hoxb7_detection_depth_summary.csv"
    donor_sizes_output = args.output_dir / "wu_hoxb7_donor_group_sizes.csv"
    subtype_summary_output = args.output_dir / "wu_hoxb7_donor_subtype_summary.csv"
    donor_depth_output = args.output_dir / "wu_hoxb7_detection_depth_by_donor.csv"
    paired_summary_output = args.output_dir / "wu_hoxb7_detection_depth_paired_summary.csv"
    depth_figure_output = args.output_dir / "wu_hoxb7_depth_by_detection.png"
    donor_figure_output = args.output_dir / "wu_hoxb7_donor_group_sizes_by_subtype.png"
    donor_frame.to_csv(donor_output, index=False)
    summary.to_csv(summary_output, index=False)
    cell_metrics.to_csv(depth_cell_output, index=False)
    cell_summary.to_csv(depth_summary_output, index=False)
    donor_sizes.to_csv(donor_sizes_output, index=False)
    subtype_counts.to_csv(subtype_summary_output, index=False)
    donor_depth.to_csv(donor_depth_output, index=False)
    paired_summary.to_csv(paired_summary_output, index=False)
    _plot_feasibility(summary, figure_output)
    _plot_hoxb7_depth(cell_metrics, donor_depth, depth_figure_output)
    _plot_hoxb7_donor_sizes(donor_sizes, donor_figure_output)

    print(f"Feasibility results written to: {args.output_dir}")
    for gene in PRIORITY_HOX_GENES:
        counts = summary.loc[summary["gene"].eq(gene), "feasible_donors"].tolist()
        print(f"{gene}: {counts} donors at thresholds {MINIMUM_PER_ARM_THRESHOLDS}")
    print("\nHOXB7 cell-level sequencing-depth summary:")
    print(cell_summary.to_string(index=False))
    print("\nHOXB7 donors eligible at 20 cells per arm by subtype:")
    print(subtype_counts.to_string(index=False))
    print("\nPaired donor-median depth checks (exploratory Wilcoxon tests):")
    print(paired_summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
