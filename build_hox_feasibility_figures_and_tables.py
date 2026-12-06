"""Build a workbook and figure PDF from saved HOX feasibility results."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd
import xlsxwriter


ROOT = Path(__file__).resolve().parent / "data" / "analysis" / "hox_family_feasibility"
OUTPUT = ROOT / "tables_and_figures"
GENES = ["HOXC9", "HOXC8", "HOXB7", "HOXB9", "HOXB13", "HOXD3"]
THRESHOLDS = [5, 10, 20, 50, 100]
DEPTH_LABELS = ["<1,000", "1,000–2,999", "3,000–9,999", "10,000–29,999", "≥30,000"]
POPULATIONS = {
    "malignant_epithelial": "Malignant epithelium",
    "annotated_normal_epithelial": "Annotated normal epithelium",
    "cancer_associated_fibroblast": "Cancer-associated fibroblasts",
    "vascular_endothelial": "Blood vascular endothelium",
    "perivascular_like": "Perivascular-like",
    "lymphatic_endothelial": "Lymphatic endothelium",
    "epithelial_all": "Pooled normal epithelium",
    "homeostatic_fibroblast": "Homeostatic fibroblasts",
    "perivascular": "Perivascular",
    "mural": "Mural",
}
INK = "#122D43"
MUTED = "#506778"
COLORS = {
    "HOXC9": "#007A74", "HOXC8": "#B34D1E", "HOXB7": "#315A91",
    "HOXB9": "#8495A5", "HOXB13": "#697988", "HOXD3": "#9C829B",
}

COVERAGE = [
    ("population_cells", "Cells with annotation", "integer", 16),
    ("population_donors", "Donors with cells", "integer", 15),
    ("positive_cells", "Detected cells", "integer", 15),
    ("pct_cells_detected", "Detected cells (%)", "percent", 16),
    ("median_donor_pct_cells_detected", "Median donor detection (%)", "percent", 19),
    ("donors_detected_ge_1_cell", "Donors with ≥1 detected cell", "integer", 19),
    ("donors_detected_ge_10_cells", "Donors with ≥10 detected cells", "integer", 19),
]
ABUNDANCE = [
    ("mean_umis_per_positive_cell", "Mean UMIs per detected cell", "decimal", 19),
    ("median_donor_cpm", "Median donor CPM", "decimal", 16),
]
ELIGIBILITY = [
    (f"donors_with_both_arms_ge_{n}", f"Donors with ≥{n} cells per arm", "integer", 18)
    for n in THRESHOLDS
]
IDENTITY = [
    ("study", "Atlas", None, 10), ("population", "Cell population", None, 31),
    ("gene", "Gene", None, 11),
]


def write_table(book, name, title, description, rows, columns, styles):
    sheet = book.add_worksheet(name)
    sheet.hide_gridlines(2)
    sheet.set_row(0, 31)
    sheet.merge_range(0, 0, 0, len(columns) - 1, title, styles["title"])
    sheet.set_row(1, 27)
    sheet.merge_range(1, 0, 1, len(columns) - 1, description, styles["note"])
    sheet.freeze_panes(4, min(3, len(columns) - 1))
    sheet.set_row(3, 35)
    if name == "Guide":
        sheet.set_default_row(28)
    data = rows[[key for key, *_ in columns]].astype(object)
    data = data.where(data.notna(), None)
    sheet.add_table(3, 0, 3 + len(rows), len(columns) - 1, {
        "style": "Table Style Medium 2",
        "columns": [
            {"header": label, "header_format": styles["header"],
             **({"format": styles[kind]} if kind else {})}
            for _, label, kind, _ in columns
        ],
        "data": data.values.tolist(),
    })
    for i, (_, _, _, width) in enumerate(columns):
        sheet.set_column(i, i, width)
    sheet.set_landscape()
    sheet.repeat_rows(3)
    sheet.fit_to_pages(1, 0)


def build_workbook(population, focus, ranked, strata):
    with xlsxwriter.Workbook(OUTPUT / "HOX feasibility tables.xlsx") as book:
        styles = {
            "title": book.add_format({"font_size": 20, "bold": True, "font_color": "white",
                                      "bg_color": INK, "valign": "vcenter"}),
            "note": book.add_format({"font_color": MUTED, "text_wrap": True, "valign": "vcenter"}),
            "header": book.add_format({"font_color": "white", "bg_color": INK, "bold": True,
                                       "text_wrap": True, "valign": "vcenter"}),
            "integer": book.add_format({"num_format": "#,##0"}),
            "percent": book.add_format({"num_format": '0.00"%"'}),
            "decimal": book.add_format({"num_format": "0.000"}),
            "description": book.add_format({"text_wrap": True, "valign": "vcenter"}),
        }
        notes = pd.DataFrame([
            ("Wu malignant focus", "HOXC9 and HOXC8 alongside the original four. Detection, magnitude, and thresholds."),
            ("Six genes by population", "Same six genes across twelve Wu and Reed populations."),
            ("All 39 ranked", "Wu malignant epithelium only. Rank starts with donors at 20 cells per arm, then donors with ≥10 positive cells, then median donor detection percentage."),
            ("All genes by population", "Raw-feature status, cell detection, donor coverage, and pair eligibility across the atlas populations."),
            ("Depth and capture", "Non-HOX UMI bins and unadjusted strata for the six comparison genes in Wu malignant and Reed pooled normal epithelium."),
            ("Detection", "At least one raw UMI. Donor coverage is counted within the listed cell population."),
            ("Expression magnitude", "CPM is per million total UMIs. Median donor CPM includes donors with zero counts."),
            ("Pair eligibility", "At least the stated number of detected and undetected cells in each donor, before depth or state matching."),
            ("Reed HOXD12", "Feature absent in Reed. Blank fields represent unavailable measurements."),
            ("Interpretation", "The screen describes coverage. Differences across atlases can reflect composition, sequencing depth, and enrichment protocols."),
        ], columns=["item", "description"])
        write_table(book, "Guide", "HOX feasibility tables", "Source data are the saved Wu and Reed feasibility CSVs.",
                    notes, [("item", "Worksheet or term", None, 32),
                            ("description", "What it shows", "description", 135)], styles)
        context = [("feature_status", "Feature status", None, 15)]
        malignant = focus.loc[
            focus["population"].eq("Malignant epithelium")
        ].set_index("gene").loc[GENES].reset_index()
        write_table(book, "Wu malignant focus", "Six HOX candidates in malignant epithelium",
                    "Wu has 24,489 malignant epithelial cells from 20 donors. All eligibility thresholds are before matching.",
                    malignant, [IDENTITY[2], *COVERAGE, *ABUNDANCE, *ELIGIBILITY], styles)
        write_table(book, "Six genes by population", "Six HOX candidates across atlas populations",
                    "Filter by atlas, population, or gene to compare donor coverage, expression, and eligibility within the saved annotations.",
                    focus, [*IDENTITY, *COVERAGE, *ABUNDANCE, *ELIGIBILITY], styles)
        write_table(book, "All 39 ranked", "Wu malignant epithelial feasibility ranking",
                    "Rank reflects count-based feasibility. The original four candidates are marked.",
                    ranked, [("feasibility_rank", "Feasibility rank", "integer", 15), IDENTITY[2],
                             ("original_priority", "Original panel", None, 15),
                             *COVERAGE, *ABUNDANCE, *ELIGIBILITY], styles)
        write_table(book, "All genes by population", "All 39 HOX genes across atlas populations",
                    "Reed HOXD12 is unavailable. Read detection together with donor and cell denominators.",
                    population, [*IDENTITY, *context, *COVERAGE, *ABUNDANCE, *ELIGIBILITY], styles)
        write_table(book, "Depth and capture", "Epithelial depth, subtype, and capture summaries",
                    "Strata are descriptive. Reed capture protocols differ in donor and cell composition.",
                    strata, [*IDENTITY, ("stratum_type", "Stratification", None, 23),
                             ("stratum", "Stratum", None, 37),
                             ("cells", "Cells in stratum", "integer", 15),
                             ("donors_with_cells", "Donors in stratum", "integer", 15),
                             ("median_non_hox_umis", "Median non-HOX UMIs", "integer", 19),
                             ("pct_detected", "Detected cells (%)", "percent", 16),
                             ("donors_with_both_arms_ge_20", "Donors with ≥20 cells per arm", "integer", 18)],
                    styles)


def page_title(fig, title, subtitle):
    fig.text(.084, .934, title, color=INK, fontsize=24, weight="bold")
    fig.text(.084, .883, subtitle, color=MUTED, fontsize=11)


def page_note(fig, text):
    fig.text(.084, .057, text, color=MUTED, fontsize=10, linespacing=1.4)


def finish_axis(ax, axis="x"):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#ADB9C2")
    ax.tick_params(length=0, colors=INK, labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color="#DFE7ED", linewidth=.8)


def build_figures(focus, strata):
    malignant = focus[focus["population"].eq("Malignant epithelium")].set_index("gene").loc[GENES]
    with PdfPages(OUTPUT / "HOX feasibility figures.pdf", metadata={
        "Title": "HOX feasibility figures", "Subject": "Descriptive Wu and Reed feasibility screen",
    }) as pdf:
        fig, (det, eligibility) = plt.subplots(1, 2, figsize=(11.7, 8.3), sharey=True,
                                        gridspec_kw={"width_ratios": [1, 1.12]})
        fig.subplots_adjust(left=.14, right=.91, top=.78, bottom=.22, wspace=.25)
        page_title(fig, "Detection and donor eligibility in Wu",
                   "Six candidates in 24,489 malignant epithelial cells from 20 donors")
        y = np.arange(len(GENES))
        det.barh(y, malignant["pct_cells_detected"], height=.55, color=[COLORS[g] for g in GENES])
        for i, value in enumerate(malignant["pct_cells_detected"]):
            det.text(value + .26, i, f"{value:.2f}%", va="center", fontsize=10, color=INK)
        det.set(yticks=y, yticklabels=GENES, xlim=(0, 16.2), xlabel="Detected cells (%)")
        det.invert_yaxis()
        eligibility.set(xlim=(-.55, 21), xticks=[0, 5, 10, 15, 20], xlabel="Eligible donors out of 20")
        for i, gene in enumerate(GENES):
            start, end = malignant.loc[gene, ["donors_with_both_arms_ge_20", "donors_with_both_arms_ge_50"]]
            eligibility.plot([end, start], [i, i], color=COLORS[gene], linewidth=2, alpha=.75)
            eligibility.scatter(start, i, color=COLORS[gene], s=67, zorder=3)
            eligibility.scatter(end, i, facecolor="white", edgecolor=COLORS[gene],
                         linewidth=1.8, s=67, zorder=4)
            eligibility.text(start + .48, i, f"{int(start)}", fontsize=10, color=INK, va="center")
        for ax in (det, eligibility):
            finish_axis(ax)
        eligibility.scatter([], [], color=INK, label="≥20 cells per arm")
        eligibility.scatter([], [], facecolor="white", edgecolor=INK, linewidth=1.8, label="≥50 cells per arm")
        eligibility.legend(loc="upper center", bbox_to_anchor=(.50, -.15), ncol=2, frameon=False, fontsize=10)
        page_note(fig, "Detection requires ≥1 raw UMI. Eligibility counts donors with enough detected and undetected cells\n"
                       "before depth and cell-state matching. Numeric labels show the ≥20-cell threshold.")
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(11.7, 8.3), sharex=True, sharey=True)
        fig.subplots_adjust(left=.11, right=.94, top=.79, bottom=.23, wspace=.18)
        page_title(fig, "HOXC9 and HOXC8 detection by sequencing depth",
                   "Pooled detection within the same non-HOX UMI bins")
        epithelial = {"Wu": "Malignant epithelium", "Reed": "Pooled normal epithelium"}
        for ax, (study, name) in zip(axes, epithelial.items()):
            data = strata.loc[
                strata["study"].eq(study) & strata["population"].eq(name)
                & strata["stratum_type"].eq("non_hox_umi_bin")
            ]
            for gene in GENES[:2]:
                selected = data.loc[data["gene"].eq(gene)].sort_values("median_non_hox_umis")
                if len(selected) != len(DEPTH_LABELS):
                    raise ValueError(f"Expected five depth bins for {study} {gene}.")
                ax.plot(range(len(DEPTH_LABELS)), selected["pct_detected"], marker="o",
                        linewidth=2.4, markersize=6, color=COLORS[gene], label=gene)
            ax.set_title(f"{study} {name.lower()}", loc="left", color=INK, weight="bold", fontsize=13)
            ax.set_xticks(range(len(DEPTH_LABELS)), DEPTH_LABELS, rotation=24, ha="right")
            ax.yaxis.set_major_formatter(PercentFormatter(xmax=100))
            ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
            finish_axis(ax, axis="y")
        axes[0].set_ylabel("Detected cells (%)")
        axes[1].legend(loc="upper left", frameon=False)
        page_note(fig, "Non-HOX UMI totals exclude the measured HOX panel. Detection tracks depth, and cell and donor\n"
                       "composition can differ across bins. A paired follow-up needs a post-match depth-balance check.")
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(11.7, 8.3), sharex=True)
        fig.subplots_adjust(left=.237, right=.95, top=.78, bottom=.19, wspace=.66)
        page_title(fig, "HOXC9 and HOXC8 across cell populations",
                   "Detection frequency in the Wu breast cancer and Reed reduction-mammoplasty atlases")
        for ax, study in zip(axes, ("Wu", "Reed")):
            subset = focus[focus["study"].eq(study) & focus["gene"].isin(GENES[:2])]
            names = subset["population"].drop_duplicates()
            ypos = np.arange(len(names))
            for gene, shift in zip(GENES[:2], (-.16, .16)):
                rows = subset[subset["gene"].eq(gene)].set_index("population").loc[names]
                ax.scatter(rows["pct_cells_detected"], ypos + shift, s=48,
                           color=COLORS[gene], label=gene, zorder=3)
                for offset, row in zip(ypos + shift, rows.itertuples()):
                    label = f"{int(row.donors_with_both_arms_ge_20)}/{int(row.population_donors)}"
                    ax.annotate(label, (row.pct_cells_detected, offset), xytext=(7, 0),
                                textcoords="offset points", ha="left", va="center",
                                color=COLORS[gene], fontsize=9)
            ax.set(yticks=ypos, yticklabels=names, xticks=[0, 5, 10, 15], xlim=(-.5, 19),
                   xlabel="Detected cells (%)")
            ax.invert_yaxis()
            ax.set_title(study, loc="left", color=INK, weight="bold", fontsize=14)
            finish_axis(ax)
        axes[1].legend(loc="upper right", frameon=False)
        page_note(fig, "Point labels show eligible donors / donors with cells in that population. Eligibility requires\n"
                       "≥20 detected and ≥20 undetected cells before matching. Detection is pooled across cells.")
        pdf.savefig(fig)
        plt.close(fig)

        heatmap = plt.imread(ROOT / "hox_detectability_heatmap.png")
        # Keep the original descriptive heatmap and its color scale intact.
        fig = plt.figure(figsize=(8.5, 10))
        ax = fig.add_axes([0, 0, 1, 1])
        ax.imshow(heatmap)
        ax.axis("off")
        pdf.savefig(fig)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true")
    args = parser.parse_args()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    focus = pd.read_csv(ROOT / "six_gene_comparison.csv")
    strata = pd.read_csv(ROOT / "depth_and_stratum_metrics.csv")
    strata = strata.loc[
        strata["gene"].isin(GENES) & strata["population"].isin(["malignant_epithelial", "epithelial_all"])
    ].copy()
    for frame in (focus, strata):
        frame["population"] = frame["population"].map(POPULATIONS)
        if frame["population"].isna().any():
            raise ValueError("The saved results contain an unexpected population.")
    if not args.figures_only:
        population = pd.read_csv(ROOT / "population_metrics.csv")
        population["population"] = population["population"].map(POPULATIONS)
        if population["population"].isna().any():
            raise ValueError("The saved results contain an unexpected population.")
        ranked = pd.read_csv(ROOT / "wu_malignant_epithelial_ranked.csv")
        build_workbook(population, focus, ranked, strata)
    build_figures(focus, strata)


if __name__ == "__main__":
    main()
