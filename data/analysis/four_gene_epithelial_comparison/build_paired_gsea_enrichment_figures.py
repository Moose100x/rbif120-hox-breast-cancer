"""Re-export the HOXB7 and HOXB13 enrichment plots from their saved results."""

from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
from matplotlib import pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject


FOLDER = Path(__file__).resolve().parent
PACKET = FOLDER / "RBIF 120 Four-Gene Epithelial Comparison.pdf"
HOXB13 = FOLDER / "hoxb13_paired_exploratory"


def make_plot(gene, data, pairs, donors, takeaway, caveat):
    data = data.sort_values("gsea_nes")
    passing = data["gsea_bh_q"].lt(.05)
    if len(data) != 10:
        raise ValueError("Expected ten prespecified pathway results.")
    navy, muted, orange, gray = "#142D44", "#4B6274", "#C36016", "#8194A4"
    fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
    title = f"Paired {gene} preranked pathway enrichment"
    fig.text(.066, .916, title, fontsize=23, weight="bold", color=navy)
    fig.text(.066, .860,
             f"Wu malignant epithelium | {pairs:,} matched cell pairs from {donors} donors | ten prespecified pathways",
             fontsize=12, color=muted)

    ax = fig.add_axes([.267, .292, .667, .478])
    ax.barh(data["program"], data["gsea_nes"], color=[orange if hit else gray for hit in passing],
            height=.72, zorder=3)
    ax.axvline(0, color="#3C5264", lw=1.05, zorder=4)
    ax.set_xlim(-3, 3)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xlabel("Normalized enrichment score (NES)", fontsize=12, labelpad=8, color=navy)
    ax.tick_params(axis="both", length=0, labelsize=11, pad=5, colors=navy)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#DFE7EC", linewidth=.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, row in enumerate(data.itertuples(index=False)):
        nes = row.gsea_nes
        ax.annotate(f"q = {row.gsea_bh_q:.3g}", (nes, i),
                    xytext=(6 if nes >= 0 else -6, 0), textcoords="offset points",
                    ha="left" if nes >= 0 else "right", va="center", fontsize=9.5, color=navy,
                    weight="bold" if row.gsea_bh_q < .05 else "normal")
    ax.text(.02, 1.045, f"Favors {gene}-undetected", transform=ax.transAxes,
            ha="left", fontsize=10.5, color=muted)
    ax.text(.98, 1.045, f"Favors {gene}-detected", transform=ax.transAxes,
            ha="right", fontsize=10.5, color=muted)

    legend = fig.legend(
        handles=[Patch(facecolor=orange, label="GSEA BH q < 0.05"),
                 Patch(facecolor=gray, label="GSEA BH q >= 0.05")],
        ncol=2, loc="upper center", bbox_to_anchor=(.6005, .195), frameon=False,
        fontsize=10, borderaxespad=0,
    )
    takeaway_label = fig.text(.066, .105, takeaway, fontsize=11, color=navy, weight="bold")
    fig.text(.066, .055, caveat, fontsize=10.5, color=muted)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_box = legend.get_window_extent(renderer)
    axis_label_box = ax.xaxis.label.get_window_extent(renderer)
    takeaway_box = takeaway_label.get_window_extent(renderer)
    if axis_label_box.y0 - legend_box.y1 < 10 or legend_box.y0 - takeaway_box.y1 < 10:
        raise ValueError("The plot requires more vertical space around its legend.")
    if any(label.get_window_extent(renderer).x1 > fig.bbox.x1 for label in fig.texts):
        raise ValueError("A slide label exceeds the page width.")
    return fig


def main():
    audit = FOLDER.parent / "wu_hox_programs/week6_methodology_audit/gsea_implementation_comparison.csv"
    b7 = pd.read_csv(audit).rename(columns={
        "corrected_custom_nes": "gsea_nes", "corrected_custom_bh_q": "gsea_bh_q",
    })
    b13 = pd.read_csv(HOXB13 / "pathway_comparison.csv")
    fatty = b13.loc[b13["program"].eq("Fatty acid metabolism"), "camera_estimated_bh_q"].item()
    figures = {
        "HOXB7": (make_plot("HOXB7", b7, 2164, 12,
                           "E2F targets and G2M checkpoint favored HOXB7-detected cells in corrected GSEA.",
                           "Exploratory results. No pathway passed BH q < 0.05 in either full-cohort CAMERA fit."),
                   FOLDER / "wu_hoxb7_corrected_preranked_gsea_enrichment.png"),
        "HOXB13": (make_plot("HOXB13", b13, 1731, 9,
                            "Fatty acid metabolism favored HOXB13-detected cells in corrected GSEA.",
                            f"No pathway passed BH q < 0.05 in estimated-correlation CAMERA. Fatty acid metabolism q = {fatty:.2f}."),
                    HOXB13 / "hoxb13_preranked_gsea_enrichment.png"),
    }
    original = PdfReader(BytesIO(PACKET.read_bytes()))
    writer = PdfWriter(clone_from=original)
    edited = set()
    for gene, (fig, _) in figures.items():
        title = f"Paired {gene} preranked pathway enrichment"
        index, = [i for i, page in enumerate(original.pages) if title in page.extract_text()]
        edited.add(index)
        page = BytesIO()
        fig.savefig(page, format="pdf")
        page.seek(0)
        imported = writer.add_page(PdfReader(page).pages[0])
        for key in ("/Contents", "/Resources"):
            writer.pages[index][NameObject(key)] = imported.raw_get(key)
        writer.remove_page(len(writer.pages) - 1)
    output = BytesIO()
    writer.write(output)
    checked = PdfReader(output)
    if len(checked.pages) != len(original.pages):
        raise ValueError("The packet page count changed.")
    for index, page in enumerate(checked.pages):
        if index in edited:
            if "GSEA BH q >= 0.05" not in page.extract_text():
                raise ValueError("The exported PDF lost a legend label.")
        elif page.get_contents().get_data() != original.pages[index].get_contents().get_data():
            raise ValueError(f"Unexpected change to page {index + 1}.")
    PACKET.write_bytes(output.getvalue())
    for fig, png in figures.values():
        fig.savefig(png, dpi=225, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    main()
