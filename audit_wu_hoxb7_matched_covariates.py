"""Audit mitochondria and epithelial annotations in depth-matched HOXB7 cells."""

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
MATCH_FILE = (
    "wu_hoxb7_depth_sensitivity_excluding_HOXB7_matched_cells.csv"
)
TOLERANCES = (0.05, 0.1, 0.25, 0.5, 1.0)
MALIGNANT_LABEL = "Cancer Epithelial"


def _annotate_pairs(output_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    match_path = output_dir / MATCH_FILE
    if not match_path.is_file():
        raise FileNotFoundError(f"Corrected HOXB7-excluded match file not found: {match_path}")
    pairs = pd.read_csv(match_path)
    if not set(pairs["caliper_log2_umis"].unique()).issubset(TOLERANCES):
        raise RuntimeError("Matched-pair file contains unexpected tolerances.")

    matrix, genes, metadata = _load_wu()
    required = {
        "orig.ident",
        "celltype_major",
        "subtype",
        "percent.mito",
        "celltype_subset",
        "celltype_minor",
    }
    missing = required - set(metadata.columns)
    if missing:
        raise RuntimeError(f"Wu metadata lacks required annotation fields: {sorted(missing)}")
    if not metadata.index.is_unique:
        raise RuntimeError("Wu metadata cell IDs are not unique.")
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique.")

    mito_indices = [i for i, gene in enumerate(genes) if gene.upper().startswith("MT-")]
    if not mito_indices:
        raise RuntimeError("No mitochondrial genes with MT- symbols were found.")
    malignant = metadata.loc[
        metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    ].copy()
    if malignant.empty:
        raise RuntimeError("No malignant epithelial cells found in Wu metadata.")
    if not malignant["celltype_subset"].fillna("unknown").equals(
        malignant["celltype_minor"].fillna("unknown")
    ):
        raise RuntimeError(
            "celltype_subset and celltype_minor differ in malignant cells; "
            "both annotations require separate balance summaries."
        )

    positions = metadata.index.get_indexer(malignant.index)
    if np.any(positions < 0):
        raise RuntimeError("Could not align malignant cells to the Wu matrix.")
    malignant_counts = matrix[:, positions]
    total_umis = np.asarray(malignant_counts.sum(axis=0)).ravel()
    mito_umis = np.asarray(malignant_counts[mito_indices, :].sum(axis=0)).ravel()
    if np.any(total_umis <= 0):
        raise RuntimeError("Malignant cell with zero total UMIs encountered.")
    mitochondrial_percent = mito_umis / total_umis * 100
    stored_percent = pd.to_numeric(malignant["percent.mito"]).to_numpy()
    if not np.allclose(mitochondrial_percent, stored_percent, rtol=1e-10, atol=1e-10):
        raise RuntimeError(
            "Raw-count mitochondrial fraction does not reproduce Wu percent.mito."
        )

    cell_info = pd.DataFrame(
        {
            "cell_id": malignant.index.astype(str),
            "donor_id": malignant["orig.ident"].astype(str).to_numpy(),
            "subtype": malignant["subtype"].fillna("unknown").astype(str).to_numpy(),
            "celltype_subset": malignant["celltype_subset"].fillna("unknown").astype(str).to_numpy(),
            "celltype_minor": malignant["celltype_minor"].fillna("unknown").astype(str).to_numpy(),
            "mitochondrial_percent": mitochondrial_percent,
            "total_umis": total_umis.astype(np.int64),
            "detected_genes": np.asarray((malignant_counts > 0).sum(axis=0))
            .ravel()
            .astype(np.int64),
        }
    )
    info_by_id = cell_info.set_index("cell_id")
    for arm in ("detected", "undetected"):
        ids = pairs[f"{arm}_cell_id"].astype(str)
        if not ids.isin(info_by_id.index).all():
            raise RuntimeError(f"Some {arm} match cell IDs are absent from Wu metadata.")
        pairs[f"{arm}_donor_from_metadata"] = ids.map(info_by_id["donor_id"])
        pairs[f"{arm}_subtype"] = ids.map(info_by_id["subtype"])
        pairs[f"{arm}_celltype_subset"] = ids.map(info_by_id["celltype_subset"])
        pairs[f"{arm}_mitochondrial_percent"] = ids.map(
            info_by_id["mitochondrial_percent"]
        )
        pairs[f"{arm}_total_umis_from_matrix"] = ids.map(info_by_id["total_umis"])
        pairs[f"{arm}_detected_genes_from_matrix"] = ids.map(info_by_id["detected_genes"])

    paired_donors = pairs["donor_id"].astype(str)
    if not (
        pairs["detected_donor_from_metadata"].astype(str).eq(paired_donors).all()
        and pairs["undetected_donor_from_metadata"].astype(str).eq(paired_donors).all()
    ):
        raise RuntimeError("A matched pair does not have both cells from its recorded donor.")
    if not pairs["detected_subtype"].eq(pairs["undetected_subtype"]).all():
        raise RuntimeError("A matched pair crosses tumor subtypes.")

    pairs["mitochondrial_percent_difference_detected_minus_undetected"] = (
        pairs["detected_mitochondrial_percent"]
        - pairs["undetected_mitochondrial_percent"]
    )
    pairs["celltype_pair_concordant"] = pairs["detected_celltype_subset"].eq(
        pairs["undetected_celltype_subset"]
    )
    pairs["total_umi_difference_from_matrix"] = (
        pairs["detected_total_umis_from_matrix"]
        - pairs["undetected_total_umis_from_matrix"]
    )
    pairs["detected_gene_difference_from_matrix"] = (
        pairs["detected_detected_genes_from_matrix"]
        - pairs["undetected_detected_genes_from_matrix"]
    )
    return pairs, cell_info


def _summaries(
    pairs: pd.DataFrame, cell_info: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    donor_mito = (
        pairs.groupby(["caliper_log2_umis", "donor_id", "subtype"], sort=True)
        .agg(
            matched_pairs=("celltype_pair_concordant", "size"),
            median_mitochondrial_difference_pp=(
                "mitochondrial_percent_difference_detected_minus_undetected",
                "median",
            ),
            mean_mitochondrial_difference_pp=(
                "mitochondrial_percent_difference_detected_minus_undetected",
                "mean",
            ),
            median_total_umi_difference=("total_umi_difference_from_matrix", "median"),
            median_detected_gene_difference=("detected_gene_difference_from_matrix", "median"),
        )
        .reset_index()
    )

    summary_rows: list[dict[str, object]] = []
    for tolerance in TOLERANCES:
        selected = pairs.loc[pairs["caliper_log2_umis"].eq(tolerance)]
        donor = donor_mito.loc[donor_mito["caliper_log2_umis"].eq(tolerance)]
        differences = donor["median_mitochondrial_difference_pp"]
        summary_rows.append(
            {
                "caliper_log2_umis": tolerance,
                "matched_pairs": int(len(selected)),
                "donors": int(selected["donor_id"].nunique()),
                "donor_structure_preserved": bool(
                    selected["detected_donor_from_metadata"].eq(
                        selected["undetected_donor_from_metadata"]
                    ).all()
                ),
                "median_donor_median_mito_difference_pp": float(differences.median()),
                "median_absolute_donor_median_mito_difference_pp": float(
                    differences.abs().median()
                ),
                "donor_median_mito_difference_range_pp": (
                    f"{differences.min():.3f} to {differences.max():.3f}"
                ),
                "donors_detected_higher_mito": int(differences.gt(0).sum()),
                "donors_undetected_higher_mito": int(differences.lt(0).sum()),
                "celltype_pair_concordance_percent": float(
                    100 * selected["celltype_pair_concordant"].mean()
                ),
                "celltype_discordant_pairs": int(
                    (~selected["celltype_pair_concordant"]).sum()
                ),
            }
        )
    summary = pd.DataFrame(summary_rows)

    class_rows: list[dict[str, object]] = []
    for tolerance in TOLERANCES:
        selected = pairs.loc[pairs["caliper_log2_umis"].eq(tolerance)]
        for label in sorted(cell_info["celltype_subset"].unique()):
            per_donor_rows: list[dict[str, object]] = []
            for donor_id, donor_pairs in selected.groupby("donor_id", sort=True):
                detected_share = donor_pairs["detected_celltype_subset"].eq(label).mean()
                undetected_share = donor_pairs["undetected_celltype_subset"].eq(label).mean()
                per_donor_rows.append(
                    {
                        "donor_id": donor_id,
                        "difference_pp": 100 * (detected_share - undetected_share),
                    }
                )
            donor_shares = pd.DataFrame(per_donor_rows)["difference_pp"]
            n_detected = int(selected["detected_celltype_subset"].eq(label).sum())
            n_undetected = int(selected["undetected_celltype_subset"].eq(label).sum())
            class_rows.append(
                {
                    "caliper_log2_umis": tolerance,
                    "celltype_annotation": label,
                    "detected_matched_cells": n_detected,
                    "undetected_matched_cells": n_undetected,
                    "detected_share_percent": 100 * n_detected / len(selected),
                    "undetected_share_percent": 100 * n_undetected / len(selected),
                    "median_within_donor_share_difference_pp": float(
                        donor_shares.median()
                    ),
                    "median_absolute_within_donor_share_difference_pp": float(
                        donor_shares.abs().median()
                    ),
                    "maximum_absolute_within_donor_share_difference_pp": float(
                        donor_shares.abs().max()
                    ),
                }
            )
    annotation = pd.DataFrame(class_rows)
    pair_rows = pairs[
        [
            "caliper_log2_umis",
            "donor_id",
            "subtype",
            "detected_cell_id",
            "undetected_cell_id",
            "detected_celltype_subset",
            "undetected_celltype_subset",
            "celltype_pair_concordant",
            "detected_mitochondrial_percent",
            "undetected_mitochondrial_percent",
            "mitochondrial_percent_difference_detected_minus_undetected",
            "detected_total_umis_from_matrix",
            "undetected_total_umis_from_matrix",
            "total_umi_difference_from_matrix",
            "detected_detected_genes_from_matrix",
            "undetected_detected_genes_from_matrix",
            "detected_gene_difference_from_matrix",
        ]
    ].copy()
    return summary, annotation, donor_mito, pair_rows


def _plot_balance(
    summary: pd.DataFrame,
    annotation: pd.DataFrame,
    donor_mito: pd.DataFrame,
    output_path: Path,
) -> None:
    labels = sorted(annotation["celltype_annotation"].unique())
    pivot = annotation.pivot(
        index="celltype_annotation",
        columns="caliper_log2_umis",
        values="median_within_donor_share_difference_pp",
    ).reindex(labels)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)

    x = np.arange(len(summary))
    axes[0].bar(
        x,
        summary["median_donor_median_mito_difference_pp"],
        color="#4C78A8",
        alpha=0.85,
    )
    for position, tolerance in enumerate(summary["caliper_log2_umis"]):
        donor_values = donor_mito.loc[
            donor_mito["caliper_log2_umis"].eq(tolerance),
            "median_mitochondrial_difference_pp",
        ].to_numpy()
        jitter = np.linspace(-0.12, 0.12, len(donor_values))
        axes[0].scatter(
            np.full(len(donor_values), position) + jitter,
            donor_values,
            color="#1F2933",
            s=13,
            alpha=0.75,
            zorder=3,
        )
    axes[0].axhline(0, color="black", linewidth=1, linestyle="--")
    axes[0].set_xticks(
        x, [f"±{value:g}" for value in summary["caliper_log2_umis"]]
    )
    axes[0].set_xlabel("Log₂ non-HOXB7 UMI matching caliper")
    axes[0].set_ylabel("Median donor median Δ mitochondrial fraction (pp)")
    axes[0].set_title("Mitochondrial fraction: detected − undetected")
    axes[0].grid(axis="y", alpha=0.2)

    image = axes[1].imshow(
        pivot.to_numpy(),
        cmap="RdBu_r",
        vmin=-max(5, float(np.nanmax(np.abs(pivot.to_numpy())))),
        vmax=max(5, float(np.nanmax(np.abs(pivot.to_numpy())))),
        aspect="auto",
    )
    axes[1].set_yticks(np.arange(len(labels)), labels)
    axes[1].set_xticks(
        np.arange(len(TOLERANCES)), [f"±{value:g}" for value in TOLERANCES]
    )
    axes[1].set_xlabel("Log₂ non-HOXB7 UMI matching caliper")
    axes[1].set_title("Within-donor annotation-share difference (pp)")
    fig.colorbar(image, ax=axes[1], label="Detected − undetected percentage points")
    fig.suptitle("Matched HOXB7 groups: covariate balance")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_audit_table(summary: pd.DataFrame, output_path: Path) -> None:
    display = summary.copy()
    display["caliper_log2_umis"] = display["caliper_log2_umis"].map(lambda x: f"±{x:g}")
    display["mito_diff"] = summary.apply(
        lambda row: (
            f"{row['median_donor_median_mito_difference_pp']:+.3f} "
            f"({row['median_absolute_donor_median_mito_difference_pp']:.3f} abs)"
        ),
        axis=1,
    )
    display["annotation_concordant"] = summary[
        "celltype_pair_concordance_percent"
    ].map(lambda x: f"{x:.1f}%")
    table_data = display[
        [
            "caliper_log2_umis",
            "matched_pairs",
            "donors",
            "mito_diff",
            "donors_detected_higher_mito",
            "annotation_concordant",
            "celltype_discordant_pairs",
        ]
    ].to_numpy()
    columns = [
        "Caliper",
        "Pairs",
        "Donors",
        "Mito Δ (pp; median, abs)",
        "Donors Δ mito > 0",
        "Same epithelial label",
        "Discordant pairs",
    ]
    fig, ax = plt.subplots(figsize=(13, 3.2))
    ax.axis("off")
    table = ax.table(
        cellText=table_data,
        colLabels=columns,
        cellLoc="center",
        colLoc="center",
        loc="center",
        colWidths=[0.09, 0.07, 0.07, 0.20, 0.18, 0.16, 0.15],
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
        "HOXB7 matched-pair covariate audit",
        fontsize=14,
        weight="bold",
        y=0.97,
    )
    fig.text(
        0.02,
        0.04,
        "Mito Δ is detected minus undetected, computed from raw MT-* counts. "
        "Tumor subtype is fixed within donor; epithelial labels are celltype_subset.",
        fontsize=8,
        color="#444444",
    )
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    pairs, cell_info = _annotate_pairs(args.output_dir)
    summary, annotation, donor_mito, annotated_pairs = _summaries(pairs, cell_info)

    summary.to_csv(
        args.output_dir / "wu_hoxb7_matched_covariate_balance_summary.csv", index=False
    )
    annotation.to_csv(
        args.output_dir / "wu_hoxb7_matched_epithelial_annotation_balance.csv",
        index=False,
    )
    donor_mito.to_csv(
        args.output_dir / "wu_hoxb7_matched_covariate_balance_by_donor.csv", index=False
    )
    annotated_pairs.to_csv(
        args.output_dir / "wu_hoxb7_matched_covariate_pairs.csv", index=False
    )
    _plot_balance(
        summary,
        annotation,
        donor_mito,
        args.output_dir / "wu_hoxb7_matched_covariate_balance.png",
    )
    _plot_audit_table(
        summary,
        args.output_dir / "wu_hoxb7_matched_covariate_audit.png",
    )

    print("Matched covariate audit completed.")
    print(
        "Metadata percent.mito verified against raw mitochondrial counts; "
        "celltype_subset and celltype_minor are identical in malignant cells."
    )
    print(summary.to_string(index=False))
    print("\nEpithelial annotation composition and within-donor differences:")
    print(annotation.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
