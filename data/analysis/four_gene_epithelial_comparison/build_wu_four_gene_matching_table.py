"""Re-export the four-gene matching feasibility table in the figure packet."""

import csv
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
from matplotlib import pyplot as plt
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject


FOLDER = Path(__file__).resolve().parent
PACKET = FOLDER / "RBIF 120 Four-Gene Epithelial Comparison.pdf"
HEADER = "Donors with at least 20 matched pairs"
DEPTH_NOTE = (
    "Depth matching allowed a difference of 0.05 on the log2 UMI scale "
    "after excluding counts for the HOX gene being tested."
)
TITLE = "Matched analysis feasibility for the four original HOX genes"
INTERPRETATIONS = {
    "HOXB7": "Paired pathway results available",
    "HOXB9": "Limited donor replication",
    "HOXB13": "Candidate for paired follow-up",
    "HOXD3": "Feasibility only, one donor",
}


def make_table():
    with (FOLDER / "matching_feasibility/matching_summary.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        rows = list(csv.DictReader(stream))
    if [row["gene"] for row in rows] != list(INTERPRETATIONS) or any(
        float(row["caliper_log2_non_predictor_umis"]) != 0.05
        or row["donors_with_any_matched_pairs"] != row["donors_with_at_least_20_matched_pairs"]
        for row in rows
    ):
        raise ValueError("The saved matching results do not match the table labels or notes.")

    data = [
        [row["gene"], row["donors_with_20_cells_per_arm_before_matching"],
         row["donors_with_at_least_20_matched_pairs"], f'{int(row["matched_cell_pairs"]):,}',
         INTERPRETATIONS[row["gene"]]]
        for row in rows
    ]
    navy, muted = "#142D44", "#4B6274"
    fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
    fig.text(.066, .915, TITLE, fontsize=22, weight="bold", color=navy)
    fig.text(.066, .857, "Wu malignant epithelium. Cells were matched within donor and epithelial state.",
             fontsize=12, color=muted)
    ax = fig.add_axes([.066, .335, .868, .432])
    ax.axis("off")
    headers = ["HOX gene", "Eligible donors\nbefore matching", HEADER.replace(" 20", "\n20"),
               "Total matched\ncell pairs", "What the data support"]
    table = ax.table(cellText=data, colLabels=headers, cellLoc="center", bbox=[0, 0, 1, 1],
                     colWidths=[.115, .169, .195, .150, .371])
    table.auto_set_font_size(False)
    table.set_fontsize(13)
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor(navy if row == 0 else ("#E9F4F3" if row % 2 else "#F3F6F9"))
        label = cell.get_text()
        label.set_color("white" if row == 0 else navy)
        label.set_weight("bold" if row == 0 or column == 0 else "normal")
        if column in (0, 4):
            label.set_ha("left")

    fig.text(.066, .263, "Before matching, each donor needed at least 20 detected and 20 undetected cells for that gene.",
             fontsize=11, color=muted)
    fig.text(.066, .212, DEPTH_NOTE, fontsize=11, color=muted)
    fig.text(.066, .161, "Pair totals include all matched donors. Every matched donor retained at least 20 pairs.",
             fontsize=11, color=muted)
    fig.text(.066, .091, "HOXB13 retained nine donors, the most among the three additional genes.",
             fontsize=11, weight="bold", color=navy)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for cell in table.get_celld().values():
        box = cell.get_window_extent(renderer)
        label = cell.get_text().get_window_extent(renderer)
        if not (box.contains(label.x0, label.y0) and box.contains(label.x1, label.y1)):
            raise ValueError(f"Table label exceeds its cell: {cell.get_text().get_text()}")
    if any(label.get_window_extent(renderer).x1 > fig.bbox.x1 for label in fig.texts):
        raise ValueError("A table note exceeds the page width.")
    return fig


def main():
    original = PdfReader(BytesIO(PACKET.read_bytes()))
    page_index = 2
    if TITLE not in original.pages[page_index].extract_text():
        raise ValueError("Page 3 is not the matching feasibility table.")
    fig = make_table()
    rendered_page = BytesIO()
    fig.savefig(rendered_page, format="pdf")
    rendered_page.seek(0)
    writer = PdfWriter(clone_from=original)
    imported = writer.add_page(PdfReader(rendered_page).pages[0])
    for key in ("/Contents", "/Resources"):
        writer.pages[page_index][NameObject(key)] = imported.raw_get(key)
    writer.remove_page(len(writer.pages) - 1)
    output = BytesIO()
    writer.write(output)
    checked = PdfReader(output)
    text = " ".join(checked.pages[page_index].extract_text().split())
    if len(checked.pages) != len(original.pages) or HEADER not in text or DEPTH_NOTE not in text:
        raise ValueError("The exported PDF is missing the corrected page 3 labels.")
    for index, page in enumerate(original.pages):
        if index != page_index and page.get_contents().get_data() != checked.pages[index].get_contents().get_data():
            raise ValueError(f"Unexpected change on page {index + 1}.")
    PACKET.write_bytes(output.getvalue())
    fig.savefig(FOLDER / "wu_four_gene_matching_feasibility_table.png", dpi=225, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
