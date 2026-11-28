"""Create a presentation table comparing paired-data CAMERA with prior GSEA."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).parent
OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
RESULTS = OUTPUT_DIR / "wu_hoxb7_paired_pseudobulk_camera_results.csv"
ESTIMATED_RESULTS = (
    OUTPUT_DIR / "wu_hoxb7_paired_pseudobulk_camera_estimated_correlation_sensitivity.csv"
)
OUTPUT = OUTPUT_DIR / "wu_hoxb7_paired_pseudobulk_camera_comparison_table.png"


def build_table() -> Path:
    if not RESULTS.is_file():
        raise FileNotFoundError(f"CAMERA results not found: {RESULTS}")
    if not ESTIMATED_RESULTS.is_file():
        raise FileNotFoundError(
            f"Estimated-correlation sensitivity not found: {ESTIMATED_RESULTS}"
        )
    results = pd.read_csv(RESULTS)
    estimated = pd.read_csv(ESTIMATED_RESULTS)
    if len(results) != 10 or results["gene_set"].nunique() != 10:
        raise RuntimeError("Expected results for the same 10 unique pathways.")
    if len(estimated) != 10 or estimated["gene_set"].nunique() != 10:
        raise RuntimeError("Expected estimated-correlation results for 10 pathways.")
    results = results.merge(
        estimated[
            ["gene_set", "Correlation", "BH_q_value"]
        ].rename(
            columns={
                "Correlation": "estimated_correlation",
                "BH_q_value": "estimated_BH_q_value",
            }
        ),
        on="gene_set",
        validate="one_to_one",
    )

    rows = []
    for _, row in results.iterrows():
        rows.append(
            [
                row.program,
                row.CAMERA_direction.replace("HOXB7-", ""),
                f"{row.BH_q_value:.3g}",
                f"{row.estimated_correlation:.3f}",
                f"{row.estimated_BH_q_value:.3g}",
                f"{row.normalized_enrichment_score:.2f}",
                f"{row.bh_fdr_q_value:.3g}",
                "Yes" if row.direction_agreement else "No",
            ]
        )

    fig, ax = plt.subplots(figsize=(13.33, 7.5))
    fig.patch.set_facecolor("white")
    ax.axis("off")
    ax.set_title(
        "Pathway robustness check | paired pseudobulk",
        loc="left",
        fontsize=20,
        fontweight="bold",
        color="#17324D",
        pad=22,
    )
    table = ax.table(
        cellText=rows,
        colLabels=[
            "Pathway",
            "CAMERA\ndirection",
            "Fixed ρ=0.01\nBH q",
            "Estimated\ncorrelation",
            "Estimated ρ\nBH q",
            "GSEA NES",
            "GSEA BH q",
            "Direction\nagrees?",
        ],
        cellLoc="center",
        colLoc="center",
        colWidths=[0.23, 0.13, 0.12, 0.13, 0.12, 0.10, 0.11, 0.12],
        bbox=[0.02, 0.20, 0.96, 0.66],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 1.65)

    for (row_index, col_index), cell in table.get_celld().items():
        cell.set_edgecolor("#D6DEE5")
        if row_index == 0:
            cell.set_facecolor("#17324D")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor("#F2F6F9" if row_index % 2 == 0 else "white")
            if col_index in (2, 4):
                cell.get_text().set_color("#A33A2B")
            if col_index == 6 and float(rows[row_index - 1][6]) < 0.05:
                cell.set_facecolor("#FFF0D6")

    camera_hits = int(results["BH_q_value"].lt(0.05).sum())
    estimated_hits = int(results["estimated_BH_q_value"].lt(0.05).sum())
    direction_matches = int(results["direction_agreement"].sum())
    ax.text(
        0.02,
        0.125,
        f"CAMERA q < 0.05: fixed ρ=0.01 {camera_hits}/10; "
        f"estimated ρ {estimated_hits}/10  |  "
        f"Direction agrees with GSEA: {direction_matches}/10",
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        color="#17324D",
    )
    ax.text(
        0.02,
        0.075,
        "CAMERA: limma-voom, donor-blocked; per-set correlations estimated with 11 residual degrees of freedom.",
        transform=ax.transAxes,
        fontsize=9,
        color="#35546F",
    )
    ax.text(
        0.02,
        0.03,
        "GSEA was exploratory and did not preserve inter-gene correlation; no gene sets were changed for this validation.",
        transform=ax.transAxes,
        fontsize=9,
        color="#5B6570",
    )
    fig.savefig(OUTPUT, dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return OUTPUT


if __name__ == "__main__":
    print(build_table())
