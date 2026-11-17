"""Build the RBIF 120 QC report in Word from the reproducible QC outputs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Sequence

import pandas as pd
from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).parent
QC_DIR = ROOT / "data" / "qc"
OUTPUT = QC_DIR / "RBIF120_QC_Report.docx"


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"QC output not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _shade(cell: Any, color: str) -> None:
    properties = cell._tc.get_or_add_tcPr()
    shading = OxmlElement("w:shd")
    shading.set(qn("w:fill"), color)
    properties.append(shading)


def _set_cell(cell: Any, text: str, *, bold: bool = False, color: str | None = None) -> None:
    cell.text = str(text)
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
    for paragraph in cell.paragraphs:
        for run in paragraph.runs:
            run.font.name = "Aptos"
            run.font.size = Pt(8)
            run.bold = bold
            if color:
                run.font.color.rgb = RGBColor.from_string(color)


def _add_table(
    document: Document,
    headers: Sequence[str],
    rows: Sequence[Sequence[Any]],
) -> Any:
    table = document.add_table(rows=1, cols=len(headers))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for index, header in enumerate(headers):
        cell = table.rows[0].cells[index]
        _set_cell(cell, header, bold=True, color="FFFFFF")
        _shade(cell, "174A7E")
    for row in rows:
        cells = table.add_row().cells
        for index, value in enumerate(row):
            _set_cell(cells[index], str(value))
    document.add_paragraph()
    return table


def _add_bullet(document: Document, text: str) -> None:
    document.add_paragraph(text, style="List Bullet")


def _format_difference(value: float) -> str:
    if abs(value) < 1e-10 and value != 0:
        return f"{value:.2e}"
    return f"{value:g}"


def _add_hyperlink(paragraph: Any, text: str, url: str) -> None:
    relationship_id = paragraph.part.relate_to(
        url,
        "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink",
        is_external=True,
    )
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), relationship_id)
    run = OxmlElement("w:r")
    properties = OxmlElement("w:rPr")
    style = OxmlElement("w:rStyle")
    style.set(qn("w:val"), "Hyperlink")
    properties.append(style)
    run.append(properties)
    text_node = OxmlElement("w:t")
    text_node.text = text
    run.append(text_node)
    hyperlink.append(run)
    paragraph._p.append(hyperlink)


def build_report(output: Path = OUTPUT) -> None:
    qc = _read_json(QC_DIR / "cross_atlas_qc.json")
    reference = _read_json(QC_DIR / "reed_reference_screen.json")
    sensitivity = _read_json(QC_DIR / "hox_qc_sensitivity.json")
    population = pd.read_csv(QC_DIR / "reed_qc_population_before_after.csv")
    wu = qc["wu"]
    reed = qc["reed"]
    reference_group = reference["candidate_reference_group"]
    wu_validation = wu["published_qc_validation"]
    reed_validation = reed["published_qc_validation"]

    document = Document()
    section = document.sections[0]
    section.top_margin = Inches(0.65)
    section.bottom_margin = Inches(0.65)
    section.left_margin = Inches(0.7)
    section.right_margin = Inches(0.7)

    styles = document.styles
    styles["Normal"].font.name = "Aptos"
    styles["Normal"].font.size = Pt(9)
    styles["Title"].font.name = "Aptos Display"
    styles["Title"].font.size = Pt(23)
    styles["Heading 1"].font.name = "Aptos Display"
    styles["Heading 1"].font.size = Pt(15)
    styles["Heading 1"].font.color.rgb = RGBColor(23, 74, 126)
    styles["Heading 2"].font.name = "Aptos Display"
    styles["Heading 2"].font.size = Pt(11)
    styles["Heading 2"].font.color.rgb = RGBColor(23, 74, 126)

    title = document.add_paragraph(style="Title")
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title.add_run("Data Quality Control (QC) Report")
    subtitle = document.add_paragraph()
    subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
    subtitle.add_run(
        "RBIF 120 | HOX-associated metabolic and microenvironmental programs "
        "in breast cancer | November 15, 2026"
    ).bold = True
    document.add_paragraph(
        "Report scope: cell-level assessment of the downloaded processed Wu and "
        "Reed single-cell datasets. This report validates available QC metadata, "
        "checks reproducible published hard cutoffs, and documents a non-destructive "
        "Reed sensitivity mask. It does not claim raw-read QC or a fully reproduced "
        "upstream processing pipeline."
    )

    document.add_heading("Executive summary", level=1)
    document.add_paragraph(
        "The Wu supplied cell-level QC metrics reproduce from its downloaded count "
        "matrix, and all 100,064 cells pass the paper's numeric hard cutoffs. The "
        "Reed H5AD is a published post-QC release with 803,283 cells. Its stored "
        "metadata says all cells pass the published 600-UMI cutoff, but recalculation "
        "from the released .raw.X matrix flags 166 cells below that threshold. "
        "The cause of this discrepancy is unresolved."
    )
    document.add_paragraph(
        "The source datasets were not modified. A separate Reed exclusion manifest "
        "was used for sensitivity analysis: 51 flagged cells occur in the 22-donor "
        "reduction-mammoplasty reference, leaving 325,726 cells and all 22 donors. "
        "Donor-level HOX detectability did not change under this mask."
    )

    document.add_heading("1. Dataset description", level=1)
    _add_table(
        document,
        ["Dataset", "Available processed object", "Relevant notes"],
        [
            [
                "Wu et al. (2021), GEO GSE176078",
                "100,064 cells × 29,733 genes; 26 donors",
                "Sparse count matrix plus metadata; not FASTQ. Paper reports 130,246 scRNA-seq cells passing QC; the difference from the downloaded matrix is unexplained.",
            ],
            [
                "Reed et al. (2024), HBCA global, E-MTAB-13664",
                "803,283 cells × 33,604 features; 55 donors",
                "CELLxGENE H5AD; .X is log-normalized and .raw.X is count-like. The release is post-QC. The paper reports 801,360 cells in Results and 803,283 in Methods; the difference is unexplained.",
            ],
        ],
    )
    document.add_paragraph(
        "Computational environment: Python 3.12, Scanpy 1.12.5, AnnData 0.13.4. "
        "The Reed object's normalization annotation says “Scanpy 1.8.2 lognorm”; "
        "this project did not renormalize either dataset."
    )

    document.add_heading("2. Initial data assessment", level=1)
    _add_bullet(
        document,
        "Wu matrix dimensions match the gene and barcode files; cell barcodes are unique and match metadata order. Its supplied nCount_RNA, nFeature_RNA, and percent.mito values reproduce from the count matrix (mitochondrial differences are floating-point precision).",
    )
    _add_bullet(
        document,
        "Reed opens in backed read-only mode with 803,283 observations, 33,604 features, 55 donors, and a count-like .raw.X matrix. Feature symbols are present and unique for the inspected object.",
    )
    _add_bullet(
        document,
        "The datasets share 19,980 gene symbols (67.2% of Wu features); gene-level comparison must explicitly harmonize to shared symbols.",
    )
    _add_bullet(
        document,
        f'The candidate Reed reduction-mammoplasty reference contains {reference_group["cell_count"]:,} cells across {reference_group["donor_count"]} donors and three sample-enrichment designs. Its capture cell counts are not estimates of tissue abundance.',
    )

    document.add_heading("3. QC criteria and metric validation", level=1)
    document.add_paragraph(
        "Published cell-level criteria were checked where the available processed "
        "objects allow. The Wu paper describes EmptyDrops-based cell calling plus "
        ">200 detected genes, >250 UMIs, and <20% mitochondrial reads. Reed reports "
        "a minimum of 600 UMIs, exclusion above 15% mitochondrial reads, sample-level "
        "MAD-based outlier removal, exclusion of a poor-quality sample, and removal "
        "of spike-in cells. The Reed release is already post-QC; its raw pre-filter "
        "matrix is not part of this download."
    )
    _add_table(
        document,
        ["Metric comparison", "Median absolute difference", "Maximum absolute difference", "Cells differing >0.01"],
        [
            [
                "Wu total counts",
                _format_difference(wu["qc_metric_comparison"]["nCount_RNA"]["median_absolute_difference"]),
                _format_difference(wu["qc_metric_comparison"]["nCount_RNA"]["max_absolute_difference"]),
                wu["qc_metric_comparison"]["nCount_RNA"]["cells_differing_by_more_than_0_01"],
            ],
            [
                "Wu detected genes",
                _format_difference(wu["qc_metric_comparison"]["nFeature_RNA"]["median_absolute_difference"]),
                _format_difference(wu["qc_metric_comparison"]["nFeature_RNA"]["max_absolute_difference"]),
                wu["qc_metric_comparison"]["nFeature_RNA"]["cells_differing_by_more_than_0_01"],
            ],
            [
                "Wu mitochondrial percentage",
                _format_difference(wu["qc_metric_comparison"]["percent.mito"]["median_absolute_difference"]),
                _format_difference(wu["qc_metric_comparison"]["percent.mito"]["max_absolute_difference"]),
                wu["qc_metric_comparison"]["percent.mito"]["cells_differing_by_more_than_0_01"],
            ],
            [
                "Reed total counts",
                _format_difference(reed["qc_metric_comparison"]["n_counts"]["median_absolute_difference"]),
                _format_difference(reed["qc_metric_comparison"]["n_counts"]["max_absolute_difference"]),
                reed["qc_metric_comparison"]["n_counts"]["cells_differing_by_more_than_0_01"],
            ],
            [
                "Reed detected genes",
                _format_difference(reed["qc_metric_comparison"]["n_genes"]["median_absolute_difference"]),
                _format_difference(reed["qc_metric_comparison"]["n_genes"]["max_absolute_difference"]),
                reed["qc_metric_comparison"]["n_genes"]["cells_differing_by_more_than_0_01"],
            ],
            [
                "Reed mitochondrial fraction",
                _format_difference(reed["qc_metric_comparison"]["percent_mito"]["median_absolute_difference"]),
                _format_difference(reed["qc_metric_comparison"]["percent_mito"]["max_absolute_difference"]),
                reed["qc_metric_comparison"]["percent_mito"]["cells_differing_by_more_than_0_01"],
            ],
        ],
    )
    document.add_paragraph(
        "For Reed, mitochondrial percentage is stored as a fraction; a difference "
        "of 0.01 is one percentage point. Stored n_counts and n_genes are greater "
        "than or equal to their .raw.X recalculations for every cell. The object "
        "marks all 33,604 features as not filtered, so feature_is_filtered does "
        "not explain the discrepancy."
    )

    document.add_heading("4. QC procedures performed", level=1)
    _add_bullet(
        document,
        "Validated dimensions, barcode/metadata alignment, feature symbols, donor counts, and availability of count-like data.",
    )
    _add_bullet(
        document,
        "Recomputed cell-level counts, detected genes, and mitochondrial fractions; compared them to supplied metadata.",
    )
    _add_bullet(
        document,
        "Checked the published numeric hard cutoffs against Wu metadata and both Reed stored metadata and recomputed .raw.X metrics.",
    )
    _add_bullet(
        document,
        "Generated a separate Reed cell-ID exclusion manifest for cells failing the published hard cutoffs when recalculated from .raw.X; used it only for a HOX detectability sensitivity run.",
    )
    document.add_paragraph(
        "No filtering, normalization, integration, or batch correction was applied "
        "to either downloaded source matrix. Reed's sample-specific MAD filtering "
        "cannot be fully reproduced from the already-filtered release."
    )

    document.add_heading("5. Before/after and sensitivity summaries", level=1)
    _add_table(
        document,
        ["Check", "Before", "Flagged by published hard cutoff", "After mask", "Donors"],
        [
            [
                "Wu downloaded matrix",
                f'{wu_validation["cells_before"]:,}',
                f'{wu_validation["cells_failing_any_hard_cutoff"]:,}',
                f'{wu_validation["cells_passing_all_hard_cutoffs"]:,}',
                f'{wu["donor_count"]} → {wu["donor_count"]}',
            ],
            [
                "Reed full release, using stored metadata",
                f'{reed_validation["cells_in_release"]:,}',
                f'{reed_validation["stored_metadata"]["cells_failing_reproducible_hard_cutoffs"]:,}',
                f'{reed_validation["stored_metadata"]["cells_passing_reproducible_hard_cutoffs"]:,}',
                "55",
            ],
            [
                "Reed full release, recomputed .raw.X",
                f'{reed_validation["cells_in_release"]:,}',
                f'{reed_validation["recomputed_from_raw_matrix"]["cells_failing_reproducible_hard_cutoffs"]:,}',
                f'{reed_validation["recomputed_from_raw_matrix"]["cells_passing_reproducible_hard_cutoffs"]:,}',
                f'{reed_validation["donors_before_raw_count_mask"]} → {reed_validation["donors_after_raw_count_mask"]}',
            ],
            [
                "Reed reduction-mammoplasty reference",
                f'{sensitivity["reed_reference"]["cells_before"]:,}',
                f'{sensitivity["reed_reference"]["cells_excluded_by_mask"]:,}',
                f'{sensitivity["reed_reference"]["cells_after"]:,}',
                f'{sensitivity["reed_reference"]["donors_before"]} → {sensitivity["reed_reference"]["donors_after"]}',
            ],
        ],
    )

    core_populations = [
        ("epithelial_all", "Epithelial (combined)"),
        ("homeostatic_fibroblast", "Fibroblast"),
        ("vascular_endothelial", "Vascular endothelial"),
        ("perivascular", "Perivascular"),
    ]
    rows = []
    for population_id, label in core_populations:
        match = population.loc[population["population"].eq(population_id)]
        if match.empty:
            raise RuntimeError(f"Missing before/after Reed population: {population_id}")
        record = match.iloc[0]
        rows.append(
            [
                label,
                f'{int(record["cell_count_before"]):,}',
                f'{int(record["cells_excluded"]):,}',
                f'{int(record["cell_count_after"]):,}',
                f'{int(record["donors_before"])} → {int(record["donors_after"])}',
            ]
        )
    _add_table(
        document,
        ["Reed candidate population", "Before", "Masked", "After", "Donors before → after"],
        rows,
    )
    document.add_paragraph(
        f"Across {sensitivity['detectability_sensitivity']['reed_population_gene_rows_compared']} "
        "Reed population-by-gene summaries, donor detection did not change at either "
        "the ≥1 or ≥10 positive-cell threshold. Positive-cell counts changed in "
        f"{sensitivity['detectability_sensitivity']['rows_with_changed_positive_cell_counts']} "
        "rows, by at most "
        f"{sensitivity['detectability_sensitivity']['maximum_absolute_change_in_positive_cells']} "
        "cell. This is a descriptive sensitivity check, not differential-expression testing."
    )

    document.add_heading("6. Implications for downstream analysis", level=1)
    _add_bullet(
        document,
        "Use donor—not cell—as the biological replicate for expression inference; start with donor-aware pseudobulk within Wu.",
    )
    _add_bullet(
        document,
        "For Reed, preserve the original H5AD and record whether downstream analysis uses all cells or the separate raw-count mask. The HOX detectability screen was stable to excluding flagged cells.",
    )
    _add_bullet(
        document,
        "Treat broad Wu/Reed lineage mappings as candidate correspondences, not matched cell states. Capture/enrichment differences mean cell totals are not tissue-abundance estimates.",
    )
    _add_bullet(
        document,
        "Cross-study condition and study are confounded. Integration may support visualization but cannot by itself identify a cancer effect.",
    )

    document.add_heading("7. Limitations and unresolved issues", level=1)
    _add_bullet(
        document,
        "The underlying cause of the Reed metadata-versus-.raw.X count/gene discrepancy remains unknown. The source pipeline explains how fields were calculated but not why the released matrix does not reproduce them.",
    )
    _add_bullet(
        document,
        "The 166 Reed cells flagged by the current .raw.X UMI sum have 540–599 UMIs, whereas their stored n_counts values are 600–667. Keep the two classifications visible; do not silently overwrite metadata.",
    )
    _add_bullet(
        document,
        "The paper's full upstream raw-read, empty-droplet, doublet, sample-level MAD, and sample-exclusion procedures cannot all be independently rerun from these processed files.",
    )
    _add_bullet(
        document,
        "The downloaded Wu processed matrix contains 100,064 cells while the paper reports 130,246 QC-passed cells; the scope difference is not established by available files.",
    )
    document.add_paragraph(
        "No differential expression, new normalization, integration, or pseudobulk "
        "analysis has been performed."
    )

    document.add_heading("8. Reproducibility and code", level=1)
    document.add_paragraph(
        "The reproducible scripts and machine-readable outputs are in the RBIF 120 "
        "project folder:"
    )
    for filename in (
        "qc_atlas_inputs.py",
        "hox_detectability.py",
        "compare_hox_qc_sensitivity.py",
        "generate_qc_report.py",
    ):
        _add_bullet(document, filename)
    document.add_paragraph(
        "Key outputs: cross_atlas_qc.json, reed_qc_exclusion_mask.csv, "
        "hox_donor_detectability_qc_sensitivity.csv, and "
        "reed_qc_population_before_after.csv."
    )
    document.add_paragraph(
        "Project repository: https://github.com/Moose100x/-rbif120-hox-breast-cancer"
    )

    document.add_heading("References", level=1)
    refs = [
        (
            "Wu SZ, et al. A single-cell and spatially resolved atlas of human breast cancers. "
            "Nature Genetics. 2021;53(9):1334–1347. doi:10.1038/s41588-021-00911-1. "
            "GEO: GSE176078.",
            "https://doi.org/10.1038/s41588-021-00911-1",
        ),
        (
            "Reed AD, et al. A single-cell atlas enables mapping of homeostatic cellular shifts "
            "in the adult human breast. Nature Genetics. 2024;56(4):652–662. "
            "doi:10.1038/s41588-024-01688-9. E-MTAB-13664.",
            "https://doi.org/10.1038/s41588-024-01688-9",
        ),
        (
            "MarioniLab HBCA analysis repository, Scanpy pipeline used for processing/QC.",
            "https://github.com/MarioniLab/hbca/blob/de6824fca1605a75c140ea0c4d3cc412aec234e2/code/analysis/04_scanpy/03a_scanpy_pipeline_HBCA.py",
        ),
    ]
    for citation, url in refs:
        paragraph = document.add_paragraph(style="List Number")
        paragraph.add_run(citation + " ")
        _add_hyperlink(paragraph, url, url)

    output.parent.mkdir(parents=True, exist_ok=True)
    document.save(output)
    print(f"QC report written to: {output}")


if __name__ == "__main__":
    build_report()
