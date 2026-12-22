"""Summarize captured Wu cell composition for the original HOXB7 donor split."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd


OUTPUT = Path(__file__).resolve().parent
ANALYSIS = OUTPUT.parent
GROUP = "hoxb7_group"
EXPRESSION = "HOXB7_log2_CPM_plus_1"
POPULATIONS = {
    "Cancer Epithelial": ("Malignant epithelium", "#426D98"),
    "Normal Epithelial": ("Normal-labeled epithelium", "#A4BFE2"),
    "T-cells": ("T-cell group", "#00887C"),
    "Myeloid": ("Myeloid", "#D68B42"),
    "CAFs": ("CAFs", "#866EB0"),
    "Endothelial": ("Endothelium", "#51B5A7"),
    "PVL": ("Perivascular-like", "#B79A65"),
    "B-cells": ("B cells", "#CF7289"),
    "Plasmablasts": ("Plasmablasts", "#9AABB6"),
}


def composition():
    wu = ANALYSIS / "wu_hox_programs"
    meta = pd.read_csv(wu / "wu_hox_donor_pseudobulk.csv").set_index("donor_id")
    original = pd.read_csv(wu / "wu_hox_high_low_results.csv")
    split = original.loc[original["hox_gene"].eq("HOXB7")].iloc[0]
    cutoff = meta[EXPRESSION].median()
    if not np.isclose(cutoff, split["donor_median_log2_CPM_plus_1"]):
        raise ValueError("Donor expression does not reproduce the original HOXB7 split.")
    meta[GROUP] = np.where(meta[EXPRESSION].gt(cutoff), "High", "Low")
    expected = {"High": int(split["high_donors"]), "Low": int(split["low_donors"])}
    if meta[GROUP].value_counts().to_dict() != expected:
        raise ValueError("Donor group sizes disagree with the original screen.")

    expanded = ANALYSIS / "question2_expanded"
    inventory = pd.read_csv(expanded / "population_inventory.csv")
    major = inventory.loc[inventory["annotation_level"].eq("major"),
                          ["population_id", "population", "raw_cells"]].set_index("population_id")
    qc = pd.read_csv(expanded / "donor_qc.csv")
    counts = qc.loc[qc["population_id"].isin(major.index)].pivot(
        index="donor", columns="population_id", values="cells"
    ).reindex(columns=major.index).fillna(0).astype(int)
    if not counts.sum(axis=0).equals(major["raw_cells"]):
        raise ValueError("Observed donor cell counts disagree with the Wu population inventory.")
    counts = counts.rename(columns=major["population"]).loc[meta.index, list(POPULATIONS)]
    if not counts["Cancer Epithelial"].equals(meta["n_malignant_epithelial_cells"]):
        raise ValueError("Composition counts disagree with the HOXB7 epithelial donor table.")
    totals = counts.sum(axis=1)
    shares = 100 * counts.div(totals, axis=0)
    donor_order = meta.sort_values([GROUP, "subtype", EXPRESSION],
                                   ascending=[True, True, False]).index
    shares = shares.loc[donor_order]
    meta = meta.loc[donor_order]
    wide = pd.concat([meta[[GROUP, "subtype", EXPRESSION]], totals.rename("total_captured_cells"),
                      counts.add_suffix("_cells"), shares.add_suffix("_percent")], axis=1)
    wide.index.name = "donor"
    medians = shares.groupby(meta[GROUP]).median().T.rename(columns={"High": "high_median_percent",
                                                                    "Low": "low_median_percent"})
    medians.index.name = "wu_major_annotation"
    return wide, shares, medians


def make_slide(wide, shares, medians):
    navy, muted = "#142D44", "#4B6274"
    fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
    fig.text(.066, .915, "Cell composition of HOXB7-high and HOXB7-low donors",
             fontsize=22, weight="bold", color=navy)
    fig.text(.066, .862, "Original Wu median split based on malignant epithelial HOXB7 expression",
             fontsize=12, color=muted)
    ax = fig.add_axes([.085, .295, .872, .470])
    groups = wide[GROUP].to_numpy()
    x = np.arange(len(wide)) + .9 * (groups == "Low")
    bottom = np.zeros(len(wide))
    for population, (label, color) in POPULATIONS.items():
        values = shares[population].to_numpy()
        ax.bar(x, values, bottom=bottom, label=label, color=color, width=.75,
               edgecolor="white", linewidth=.35)
        bottom += values
    for group in ("High", "Low"):
        positions = x[groups == group]
        ax.text(positions.mean(), 104, f"HOXB7 {group.lower()}  |  {len(positions)} donors",
                ha="center", va="bottom", fontsize=13, weight="bold", color=navy)
    ax.set_ylim(0, 100)
    ax.set_xlim(-.7, x[-1] + .7)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100))
    ax.set_ylabel("Share of captured cells", fontsize=11, color=navy)
    ax.set_xticks(x, [f'{donor.removeprefix("CID")}\n{subtype}'
                     for donor, subtype in zip(wide.index, wide["subtype"])], fontsize=8.6)
    ax.tick_params(length=0, pad=5, colors=navy)
    for spine in ax.spines.values():
        spine.set_visible(False)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, ncols=5, loc="upper center", bbox_to_anchor=(.515, .220),
               frameon=False, fontsize=10, handlelength=1.2, columnspacing=1.45)
    high, low = medians.loc["T-cells", ["high_median_percent", "low_median_percent"]]
    fig.text(.066, .105, f"Median donor T-cell-group share was {high:.1f}% in the high group and {low:.1f}% in the low group.",
             fontsize=11, color=navy, weight="bold")
    fig.text(.066, .056, "All three HER2-positive donors shown were in the high group. The Wu T-cell annotation includes NK and NKT cells.",
             fontsize=10, color=muted)
    return fig


def main():
    wide, shares, medians = composition()
    fig = make_slide(wide, shares, medians)
    wide.to_csv(OUTPUT / "wu_hoxb7_high_low_donor_composition.csv")
    medians.to_csv(OUTPUT / "wu_hoxb7_high_low_composition_medians.csv")
    fig.savefig(OUTPUT / "wu_hoxb7_high_low_cell_composition.png", dpi=225, facecolor="white")
    plt.close(fig)
    print(medians.round(1).to_string())


if __name__ == "__main__":
    main()
