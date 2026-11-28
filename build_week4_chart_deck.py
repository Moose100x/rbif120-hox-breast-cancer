"""Build a presentation-sized PDF of the current Wu Week 4 analysis figures."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.backends.backend_pdf import PdfPages


ROOT = Path(__file__).parent
FIGURE_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
OUTPUT = FIGURE_DIR / "wu_week4_analysis_charts.pdf"
FIGURES = (
    ("Donor-level HOX expression by subtype", "wu_hox_donor_hox_expression_by_subtype.png"),
    ("Donor-level HOX-associated program scores", "wu_hox_program_associations.png"),
    ("Within-donor detected/undetected feasibility", "wu_hox_within_donor_feasibility.png"),
    ("HOXB7 sequencing depth by detection status", "wu_hoxb7_depth_by_detection.png"),
    ("HOXB7 group sizes and subtype composition", "wu_hoxb7_donor_group_sizes_by_subtype.png"),
    (
        "Corrected HOXB7-excluded depth-matching sensitivity",
        "wu_hoxb7_depth_sensitivity_excluding_HOXB7.png",
    ),
    (
        "Matched-pair mitochondrial and epithelial-label audit",
        "wu_hoxb7_matched_covariate_audit.png",
    ),
    (
        "Matched-pair covariate balance across tolerances",
        "wu_hoxb7_matched_covariate_balance.png",
    ),
    (
        "HOXB7 matched within donor and epithelial annotation",
        "wu_hoxb7_donor_state_matching_summary.png",
    ),
    (
        "Donor-state matching compact audit",
        "wu_hoxb7_donor_state_matching_audit.png",
    ),
    (
        "HOXB7 paired pseudobulk differential-expression volcano",
        "wu_hoxb7_paired_pseudobulk_de_volcano.png",
    ),
    (
        "HOXB7 paired pseudobulk top nominal associations",
        "wu_hoxb7_paired_pseudobulk_de_top_genes.png",
    ),
    (
        "HOXB7 paired pseudobulk prespecified pathway enrichment",
        "wu_hoxb7_paired_pseudobulk_gsea_enrichment.png",
    ),
    (
        "HOXB7 paired pseudobulk pathway results table",
        "wu_hoxb7_paired_pseudobulk_gsea_table.png",
    ),
    (
        "Paired pseudobulk pathway robustness: CAMERA vs GSEA",
        "wu_hoxb7_paired_pseudobulk_camera_comparison_table.png",
    ),
)
PAGE_SIZE = (13.333, 7.5)


def _cover(pdf: PdfPages) -> None:
    fig = plt.figure(figsize=PAGE_SIZE, facecolor="white")
    fig.text(
        0.08,
        0.72,
        "RBIF 120 | Week 4",
        fontsize=31,
        weight="bold",
        color="#17324D",
    )
    fig.text(
        0.08,
        0.59,
        "Wu breast cancer single-cell analysis",
        fontsize=23,
        color="#35546F",
    )
    fig.text(
        0.08,
        0.42,
        "Presentation figure collection",
        fontsize=17,
        color="#555555",
    )
    fig.text(
        0.08,
        0.25,
        "Preliminary analysis. The corrected HOXB7 depth-matching sensitivity "
        "excludes HOXB7 from the matching variable.\n"
        "Paired DE (12 donors): no gene-level FDR hits. Preranked GSEA was "
        "exploratory; no pathway passed CAMERA BH q < 0.05.",
        fontsize=13,
        color="#555555",
        linespacing=1.5,
    )
    pdf.savefig(fig, facecolor="white")
    plt.close(fig)


def build_deck() -> Path:
    missing = [filename for _, filename in FIGURES if not (FIGURE_DIR / filename).is_file()]
    if missing:
        raise FileNotFoundError(f"Required analysis figures are missing: {missing}")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(
        OUTPUT,
        metadata={
            "Title": "RBIF 120 Week 4 Wu analysis figures",
            "Subject": "Preliminary HOX single-cell analysis charts",
            "Author": "RBIF 120 analysis",
        },
    ) as pdf:
        _cover(pdf)
        for title, filename in FIGURES:
            image = mpimg.imread(FIGURE_DIR / filename)
            fig = plt.figure(figsize=PAGE_SIZE, facecolor="white")
            ax = fig.add_axes((0.025, 0.035, 0.95, 0.92))
            ax.imshow(image)
            ax.axis("off")
            fig.text(
                0.5,
                0.015,
                f"{title}  |  Paired DE; CAMERA correlation-aware validation",
                ha="center",
                va="bottom",
                fontsize=8,
                color="#555555",
            )
            pdf.savefig(fig, facecolor="white")
            plt.close(fig)
    return OUTPUT


if __name__ == "__main__":
    print(build_deck())
