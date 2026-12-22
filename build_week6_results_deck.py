"""Assemble the Week 6 figure and table deck from saved results."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd
from pypdf import PdfReader, PdfWriter


ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "data" / "analysis"
WU = ANALYSIS / "wu_hox_programs"
AUDIT = WU / "week6_methodology_audit"
QUESTION2 = ANALYSIS / "question2_microenvironment"
FAMILY = ANALYSIS / "hox_family_feasibility" / "tables_and_figures" / "HOX feasibility figures.pdf"
OUT = ANALYSIS / "RBIF 120 Week 6 Main Results Figures and Tables.pdf"
INK = "#142D44"
TEAL = "#00766C"
MUTED = "#4B6274"
SIZE = (13.333, 7.5)


def page(pdf, page_number, title, subtitle, footer):
    fig = plt.figure(figsize=SIZE, facecolor="white")
    fig.text(.063, .902, title, fontsize=22, weight="bold", color=INK)
    fig.text(.063, .849, subtitle, fontsize=11, color=MUTED)
    fig.text(.063, .046, footer, fontsize=9.4, color=MUTED, linespacing=1.3)
    fig.text(.94, .037, str(page_number), fontsize=10, color=MUTED, ha="right")
    return fig


def save(pdf, fig):
    pdf.savefig(fig)
    plt.close(fig)


def image_page(pdf, number, title, subtitle, filename, note):
    fig = page(pdf, number, title, subtitle, note)
    ax = fig.add_axes([.063, .088, .874, .735])
    ax.imshow(plt.imread(WU / filename))
    ax.axis("off")
    save(pdf, fig)


def table(ax, headers, rows, widths, font_size=12):
    ax.axis("off")
    rendered = ax.table(cellText=rows, colLabels=headers, colWidths=widths,
                        cellLoc="center", bbox=[0, 0, 1, 1])
    rendered.auto_set_font_size(False)
    rendered.set_fontsize(font_size)
    for (row, col), cell in rendered.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor(INK if row == 0 else ("#E9F4F3" if row % 2 else "#F3F6F9"))
        cell.get_text().set_color("white" if row == 0 else INK)
        if row == 0:
            cell.get_text().set_weight("bold")
        if col == 0:
            cell.get_text().set_ha("left")
    return rendered


def cover(pdf):
    fig = page(pdf, 1, "RBIF 120 Week 6 Main Results",
               "HOX-associated transcriptional programs in breast cancer",
               "Data sources: Wu breast cancer single-cell atlas and Reed reduction-mammoplasty reference.")
    sections = [
        ("2–6", "Main results", "Donor-level pathway scores, HOXB7 depth and matching, paired DE, corrected pathway results"),
        ("7–9", "Sensitivity and secondary question", "Leave-one-donor-out results, Wu/Reed detectability, and Wu microenvironment associations"),
        ("10–12", "Supporting figures from earlier weeks", "Subtype expression, within-donor feasibility, and matching balance"),
        ("13–16", "Exploratory HOX-family figures", "Six-gene comparison, depth and population plots, and the 39-gene heatmap"),
    ]
    for i, (pages, label, details) in enumerate(sections):
        y = .713 - i * .142
        fig.text(.064, y, pages, fontsize=15, weight="bold", color=TEAL)
        fig.text(.148, y, label, fontsize=15, weight="bold", color=INK)
        fig.text(.148, y-.047, details, fontsize=11, color=MUTED)
    save(pdf, fig)


def donor_pathways(pdf):
    high = pd.read_csv(AUDIT / "donor_level_high_low_corrected.csv")
    continuous = pd.read_csv(AUDIT / "donor_level_continuous_association_corrected.csv")
    genes = high["hox_gene"].drop_duplicates()
    programs = high["program"].drop_duplicates()
    panels = [
        (high, "median_difference_high_minus_low_z", "Median split • difference in median pathway score", .5),
        (continuous, "spearman_rho", "Continuous association • Spearman ρ", 1),
    ]
    fig = page(pdf, 2, "Donor-level HOX pathway associations",
               "Wu malignant epithelium • 20 donors • four HOX genes and ten pathway signatures",
               "Each family had 0 of 40 associations at BH q < 0.05. The HOXB9–hypoxia outcome excludes HOXB9.\n"
               "The other scores and effects use the original donor-level definitions.")
    for i, (frame, effect, label, limit) in enumerate(panels):
        ax = fig.add_axes([.118, .535 - i*.282, .756, .218])
        values = frame.pivot(index="hox_gene", columns="program", values=effect).loc[genes, programs]
        q_values = frame.pivot(index="hox_gene", columns="program", values="bh_fdr_q_value").loc[genes, programs]
        plot = ax.imshow(values, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
        ax.set_title(label, loc="left", color=INK, fontsize=12, weight="bold", pad=5)
        ax.set_yticks(range(len(genes)), genes)
        labels = [label.replace(" metabolism", "\nmetabolism").replace(" homeostasis", "\nhomeostasis")
                  .replace(" trafficking", "\ntrafficking").replace(" organization", "\norganization")
                  for label in programs]
        ax.set_xticks(range(len(programs)), labels if i else [""] * len(programs), fontsize=8.7)
        ax.tick_params(length=0, pad=5)
        for r in range(len(genes)):
            for c in range(len(programs)):
                value, q = values.iat[r, c], q_values.iat[r, c]
                ax.text(c, r, f"{value:+.2f}\nq {q:.2f}", ha="center", va="center", fontsize=7.8,
                        color="white" if abs(value) > .64 * limit else INK)
        cax = fig.add_axes([.89, .549 - i*.282, .015, .19])
        fig.colorbar(plot, cax=cax)
    save(pdf, fig)


def pathway_table(pdf):
    gsea = pd.read_csv(AUDIT / "gsea_implementation_comparison.csv")
    camera = pd.read_csv(AUDIT / "camera_leave_one_donor_out.csv")
    full = camera.loc[camera["omitted_donor"].eq("none")]
    joint = gsea.merge(full, on="gene_set", validate="one_to_one")
    if len(joint) != 10:
        raise ValueError("Expected ten aligned GSEA and CAMERA pathways.")
    rows = [
        [r.program, f"{r.fgsea_nes:+.2f}", f"{r.fgsea_bh_q:.4f}",
         f"{r.corrected_custom_bh_q:.4f}", "Detected" if r.fixed_direction == "Up" else "Undetected",
         f"{r.fixed_bh_q:.3f}", f"{r.estimated_bh_q:.3f}"]
        for r in joint.itertuples()
    ]
    fig = page(pdf, 6, "Corrected pathway comparison",
               "Full 12-donor HOXB7 comparison • ten prespecified programs",
               "Five pathways passed BH q < 0.05 in both preranked analyses. Neither full-cohort CAMERA run yielded a hit.\n"
               "Positive NES favors the detected arm. CAMERA fixed ρ = 0.01. Preranked enrichment remains exploratory.")
    ax = fig.add_axes([.063, .126, .873, .681])
    table(ax, ["Program", "fgsea\nNES", "fgsea\nBH q", "Corrected custom\nBH q",
               "CAMERA\ndirection", "Fixed ρ\nBH q", "Estimated ρ\nBH q"],
          rows, [.24, .09, .105, .145, .15, .13, .14], 10.6)
    save(pdf, fig)


def sensitivity_table(pdf):
    de = pd.read_csv(AUDIT / "paired_de_leave_one_donor_out_summary.csv")
    camera = pd.read_csv(AUDIT / "camera_leave_one_donor_out.csv")
    programs = pd.read_csv(AUDIT / "gsea_implementation_comparison.csv").set_index("gene_set")["program"]
    rows = []
    for donor in ["none", *de["omitted_donor"]]:
        selected = camera[camera["omitted_donor"].eq(donor)]
        hits = selected.loc[selected["fixed_bh_q"].lt(.05), "gene_set"]
        de_hits = (0 if donor == "none"
                   else int(de.loc[de["omitted_donor"].eq(donor), "genes_fdr_lt_0_05"].iloc[0]))
        rows.append(["Full cohort" if donor == "none" else donor, de_hits,
                     len(hits), ", ".join(programs.loc[hits]) or "—",
                     int(selected["estimated_bh_q"].lt(.05).sum())])
    fig = page(pdf, 7, "Leave-one-donor-out sensitivity",
               "Full cohort and 12 omission fits • significant hits at adjusted p or BH q < 0.05",
               "UBE2C crossed the DE threshold only when CID3921 was omitted. The full 12-donor comparison remains primary.")
    table(fig.add_axes([.063, .104, .873, .708]),
          ["Omitted donor", "DE genes", "Fixed ρ\nCAMERA hits", "Fixed ρ CAMERA programs", "Estimated ρ\nCAMERA hits"],
          rows, [.16, .12, .155, .39, .175], 10.1)
    save(pdf, fig)


def atlas_table(pdf):
    data = pd.read_csv(ROOT / "data" / "qc" / "hox_detectability_presentation_table.csv")
    genes = ("HOXB7", "HOXB9", "HOXB13", "HOXD3")
    columns = ["Population", "Dataset", "Cells (donors with cells)", *[f"{g} donors detected" for g in genes]]
    fig = page(pdf, 8, "HOX donor detection in Wu and Reed",
               "Original four HOX candidates • at least one detected cell in a donor's annotated population",
               "These are detectability summaries. Reed provides descriptive reference context for selected lineages.\n"
               "The original Wu endothelial group includes 203 lymphatic cells, which are shown separately in the family screen.")
    table(fig.add_axes([.063, .135, .873, .657]),
          ["Population", "Atlas", "Cells (donors)", *genes],
          data[columns].values.tolist(), [.34, .08, .17, .1025, .1025, .1025, .1025], 11)
    save(pdf, fig)


def main():
    # Build the main pages in memory and append the existing feasibility deck as vectors.
    from io import BytesIO

    buffer = BytesIO()
    with PdfPages(buffer) as pdf:
        cover(pdf)
        donor_pathways(pdf)
        image_page(pdf, 3, "Why HOXB7 detection needed depth matching",
                   "Wu malignant epithelial cells • original depth diagnostic",
                   "wu_hoxb7_depth_by_detection.png",
                   "Pooled cell distributions are descriptive. The lower panels compare donor medians.")
        image_page(pdf, 4, "Matching HOXB7-detected and undetected cells",
                   "Within donor and annotated epithelial state • matching depth excludes the HOXB7 count",
                   "wu_hoxb7_donor_state_matching_audit.png",
                   "The paired DE used the ±0.05 log₂ UMI caliper. It retained 2,164 matched cell pairs across 12 donors.")
        image_page(pdf, 5, "Paired HOXB7 differential expression",
                   "Donor-blocked pseudobulk analysis • 24 pseudobulks from 12 donors",
                   "wu_hoxb7_paired_pseudobulk_de_volcano.png",
                   "Zero of 13,748 genes passed FDR 0.05. The y-axis shows adjusted p-values.")
        pathway_table(pdf)
        sensitivity_table(pdf)
        atlas_table(pdf)
        image_page(pdf, 9, "Secondary question in the tumor microenvironment",
                   "Three Wu populations • 26 donor pseudobulks per population • six prespecified pathway scores",
                   QUESTION2 / "question2_association_heatmap.png",
                   "No association passed BH q < 0.05 across 18 tests. Endothelial HOXB7 and fatty acid metabolism had the largest\n"
                   "observed association (ρ = 0.486, nominal p = 0.0142, BH q = 0.255).")
        image_page(pdf, 10, "Donor-level HOX expression by tumor subtype",
                   "Supporting figure • Wu malignant epithelial pseudobulks",
                   "wu_hox_donor_hox_expression_by_subtype.png",
                   "Subtype groups provide descriptive context for the original HOX panel.")
        image_page(pdf, 11, "Why HOXB7 advanced to the paired analysis",
                   "Supporting figure • original four-gene within-donor feasibility screen",
                   "wu_hox_within_donor_feasibility.png",
                   "At 20 cells in each arm, HOXB7 had 12 eligible donors, HOXB13 had 9, HOXB9 had 3, and HOXD3 had 1.")
        image_page(pdf, 12, "Covariate balance across depth calipers",
                   "Supporting figure • balance audit for the donor-only matching stage",
                   "wu_hoxb7_matched_covariate_balance.png",
                   "The final paired DE additionally required exact agreement on epithelial state, as shown on page 4.")
    writer = PdfWriter()
    writer.append(PdfReader(buffer), outline_item="Week 6 main results and supporting figures")
    writer.add_outline_item(title="Secondary question results", page_number=8)
    writer.append(FAMILY, outline_item="Exploratory HOX family feasibility")
    writer.add_metadata({"/Title": "RBIF 120 Week 6 Main Results Figures and Tables"})
    writer.write(OUT)
    print(OUT)


if __name__ == "__main__":
    main()
