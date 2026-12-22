"""Visualize saved HOXB7 epithelial-state matching and cell-cycle results."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import pandas as pd


OUTPUT = Path(__file__).resolve().parent
WU = OUTPUT.parent / "wu_hox_programs"
MATCHED = "wu_hoxb7_paired_pseudobulk"
PROGRAMS = ["E2F targets", "G2M checkpoint"]


def load_results():
    counts = pd.read_csv(WU / f"{MATCHED}_de_donor_state_cell_counts.csv")
    samples = pd.read_csv(WU / f"{MATCHED}_de_sample_metadata.csv")
    if not counts["detected_cells"].equals(counts["undetected_cells"]):
        raise ValueError("The saved matched counts differ by detection arm.")
    by_donor = counts.groupby("donor_id")["detected_cells"].sum()
    saved = samples.pivot(index="donor", columns="status", values="matched_cell_count")
    if not by_donor.equals(saved["Detected"]) or not by_donor.equals(saved["Undetected"]):
        raise ValueError("Donor-by-state counts disagree with the paired DE sample metadata.")
    state_pairs = counts.groupby("epithelial_state")["detected_cells"].sum().sort_values()

    gsea = pd.read_csv(WU / "week6_methodology_audit" / "gsea_implementation_comparison.csv")
    camera = pd.read_csv(WU / f"{MATCHED}_camera_results.csv")
    estimated = pd.read_csv(WU / f"{MATCHED}_camera_estimated_correlation_sensitivity.csv")
    results = gsea.merge(camera[["gene_set", "BH_q_value"]], on="gene_set", validate="one_to_one")
    results = results.rename(columns={"BH_q_value": "camera_fixed_q"})
    results = results.merge(
        estimated[["gene_set", "BH_q_value"]].rename(columns={"BH_q_value": "camera_estimated_q"}),
        on="gene_set", validate="one_to_one"
    )
    return state_pairs, len(saved), results


def make_slide(state_pairs, donors, results):
    navy, muted, teal = "#142D44", "#4B6274", "#00766C"
    fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
    fig.text(.066, .916, "Cell state and HOXB7 detection in matched Wu epithelium",
             fontsize=22, weight="bold", color=navy)
    fig.text(.066, .855, f"{state_pairs.sum():,} cell pairs from {donors} donors matched within epithelial state and on sequencing depth",
             fontsize=12, color=muted)

    fig.text(.066, .760, "Matched cells per detection group", fontsize=14, weight="bold", color=navy)
    ax = fig.add_axes([.186, .315, .265, .396])
    names = state_pairs.index.str.removeprefix("Cancer ").str.removesuffix(" SC").str.replace("Her2", "HER2")
    bars = ax.barh(names, state_pairs.values, color=["#6F91A8" if name != "Cycling" else teal for name in names])
    ax.bar_label(bars, padding=4, color=navy, fontsize=11)
    ax.set_xlim(0, max(state_pairs) * 1.20)
    ax.tick_params(axis="both", length=0, labelsize=10, colors=navy)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#DFE7EC")
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(.066, .252, "Within each donor–state combination, the two detection\n"
             "groups contributed equal numbers of matched cells.", fontsize=10.5, color=muted,
             linespacing=1.3, va="top")

    fig.text(.505, .785, "GSEA suggested cell-cycle enrichment\n"
             "in HOXB7-detected cells", fontsize=14, weight="bold", color=navy, va="top")
    detail = results.set_index("program").loc[PROGRAMS]
    rows = [
        [name, f"{row.corrected_custom_nes:+.2f}", f"{row.corrected_custom_bh_q:.4f}",
         f"{row.camera_fixed_q:.3f}", f"{row.camera_estimated_q:.3f}"]
        for name, row in detail.iterrows()
    ]
    panel = fig.add_axes([.505, .472, .438, .233])
    panel.axis("off")
    table = panel.table(
        cellText=rows, cellLoc="center", bbox=[0, 0, 1, 1],
        colLabels=["Program", "GSEA\nNES", "Corrected\nGSEA q", "CAMERA q\nFixed", "CAMERA q\nEstimated"],
        colWidths=[.30, .14, .18, .18, .20],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(10.5)
    for (r, c), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor(navy if r == 0 else ("#E9F4F3" if r == 1 else "#F3F6F9"))
        label = cell.get_text()
        label.set_color("white" if r == 0 else navy)
        label.set_weight("bold" if r == 0 else "normal")
        if c == 0:
            label.set_ha("left")
    fig.text(.505, .408, "These are two of the ten prespecified pathways.", fontsize=11, color=muted)
    fig.text(.505, .356, "Neither pathway passed BH q < 0.05 in CAMERA.", fontsize=11, color=navy)
    fig.text(.066, .114, "No individual gene passed FDR < 0.05 in the paired differential-expression analysis.",
             fontsize=11, weight="bold", color=navy)
    fig.text(.066, .063, "The pathway tests pooled the matched epithelial states. The cell-cycle signal remains exploratory.",
             fontsize=11, color=muted)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    if not all(label.get_window_extent(renderer).x1 <= fig.bbox.x1 for label in fig.texts):
        raise ValueError("A slide label exceeds the page width.")
    return fig


def main():
    fig = make_slide(*load_results())
    fig.savefig(OUTPUT / "wu_hoxb7_matched_cell_state.png", dpi=225, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
