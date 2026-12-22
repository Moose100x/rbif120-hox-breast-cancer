"""Build a four-gene paired epithelial comparison from saved Wu summaries."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, false_discovery_control


OUTPUT = Path(__file__).resolve().parent
ANALYSIS = OUTPUT.parent
GENES = ["HOXB7", "HOXB9", "HOXB13", "HOXD3"]
POPULATIONS = ["annotated_normal_epithelial", "malignant_epithelial"]
LABELS = {"Normal Epithelial": POPULATIONS[0], "Cancer Epithelial": POPULATIONS[1]}
MIN_CELLS = 20
MIN_NON_HOX_UMIS = 20_000


def donor_eligibility():
    expanded = ANALYSIS / "question2_expanded"
    inventory = pd.read_csv(expanded / "population_inventory.csv")
    ids = inventory.loc[
        inventory["annotation_level"].eq("major") & inventory["population"].isin(LABELS),
        ["population_id", "population"],
    ]
    qc = pd.read_csv(expanded / "donor_qc.csv")
    qc = qc.merge(ids, on="population_id", validate="many_to_one")
    qc["population"] = qc["population"].map(LABELS)
    eligibility = qc.pivot(index="donor", columns="population", values=["cells", "non_hox_umis"])
    eligibility.columns = [f"{population}_{metric}" for metric, population in eligibility.columns]
    for population in POPULATIONS:
        eligibility[f"{population}_eligible"] = (
            eligibility[f"{population}_cells"].ge(MIN_CELLS)
            & eligibility[f"{population}_non_hox_umis"].ge(MIN_NON_HOX_UMIS)
        )
    eligibility["both_populations_observed"] = eligibility[
        [f"{population}_cells" for population in POPULATIONS]
    ].notna().all(axis=1)
    eligibility["pair_eligible"] = eligibility[
        [f"{population}_eligible" for population in POPULATIONS]
    ].all(axis=1)
    return eligibility


def paired_expression(eligibility):
    source = pd.read_csv(ANALYSIS / "hox_family_feasibility" / "donor_metrics.csv")
    selected = source.loc[
        source["study"].eq("Wu")
        & source["gene"].isin(GENES)
        & source["population"].isin(POPULATIONS)
        & source["donor"].isin(eligibility.index[eligibility["pair_eligible"]])
    ].copy()
    selected["log2_cpm_plus_1"] = np.log2(1 + selected["pseudobulk_cpm"])
    metrics = ["cells", "detected_cells", "pct_detected", "gene_umis", "pseudobulk_cpm", "log2_cpm_plus_1"]
    paired = selected.pivot(index=["gene", "donor"], columns="population", values=metrics)
    expected_pairs = int(eligibility["pair_eligible"].sum())
    if len(paired) != expected_pairs * len(GENES) or paired.isna().any().any():
        raise ValueError("Eligible donors lack a complete four-gene epithelial comparison.")
    for population in POPULATIONS:
        observed_cells = paired[("cells", population)].to_numpy()
        expected_cells = eligibility.loc[paired.index.get_level_values("donor"), f"{population}_cells"].to_numpy()
        if not np.array_equal(observed_cells, expected_cells):
            raise ValueError(f"Feasibility and QC cell totals disagree for {population}.")
    paired.columns = [f"{population}_{metric}" for metric, population in paired.columns]
    paired["delta_log2_cpm_plus_1"] = (
        paired[f"{POPULATIONS[1]}_log2_cpm_plus_1"] - paired[f"{POPULATIONS[0]}_log2_cpm_plus_1"]
    )
    return paired.loc[GENES].reset_index()


def summarize(paired):
    summaries = []
    for gene, group in paired.groupby("gene", sort=False):
        differences = group["delta_log2_cpm_plus_1"]
        positive = int(differences.gt(0).sum())
        negative = int(differences.lt(0).sum())
        informative = positive + negative
        # Condition on non-ties and test whether either direction is more frequent.
        p_value = binomtest(positive, informative).pvalue if informative else 1.0
        summaries.append({
            "gene": gene,
            "pairs": len(group),
            "normal_donors_detected": group[f"{POPULATIONS[0]}_detected_cells"].gt(0).sum(),
            "malignant_donors_detected": group[f"{POPULATIONS[1]}_detected_cells"].gt(0).sum(),
            "malignant_higher": positive,
            "normal_higher": negative,
            "ties": len(group) - informative,
            "median_paired_delta_log2_cpm_plus_1": differences.median(),
            "sign_test_p_two_sided": p_value,
        })
    result = pd.DataFrame(summaries)
    result["bh_q_four_genes"] = false_discovery_control(result["sign_test_p_two_sided"].to_numpy())
    return result


def plot(paired, summary):
    navy, muted = "#142D44", "#4B6274"
    colors = ["#00766C", "#315C86"]
    fig, axes = plt.subplots(2, 2, figsize=(13.333, 7.5), sharey=True, facecolor="white")
    fig.subplots_adjust(left=.10, right=.967, bottom=.158, top=.78, wspace=.23, hspace=.51)
    fig.text(.07, .915, "Four HOX genes in paired Wu epithelial populations",
             fontsize=24, weight="bold", color=navy)
    fig.text(.07, .861, f"{summary['pairs'].iloc[0]} donors with both normal-labeled and malignant epithelial cells",
             fontsize=13, color=muted)
    fig.supylabel("Donor pseudobulk expression, log₂(CPM + 1)", x=.044, fontsize=13, color=navy)
    columns = [f"{population}_log2_cpm_plus_1" for population in POPULATIONS]
    ymax = paired[columns].to_numpy().max()
    for ax, row in zip(axes.flat, summary.itertuples(index=False)):
        group = paired.loc[paired["gene"].eq(row.gene), columns].to_numpy()
        offsets = np.linspace(-.08, .08, len(group))
        for offset, values in zip(offsets, group):
            ax.plot([offset, 1 + offset], values, color="#A0ADB8", lw=1.35, alpha=.75, zorder=2)
        for side, color in enumerate(colors):
            ax.scatter(side + offsets, group[:, side], s=32, color=color, edgecolors="white",
                       linewidths=.45, zorder=3, clip_on=False)
        ax.text(.03, .94, f"BH q = {row.bh_q_four_genes:.3f}", transform=ax.transAxes,
                ha="left", va="top", fontsize=10.5, color=muted)
        ax.set_title(row.gene, loc="left", fontsize=16, fontweight="bold", color=navy)
        ax.set_xticks([0, 1], [
            f"Normal-labeled\n{row.normal_donors_detected}/{row.pairs} donors detected",
            f"Malignant\n{row.malignant_donors_detected}/{row.pairs} donors detected",
        ])
        for tick, color in zip(ax.get_xticklabels(), colors):
            tick.set_color(color)
        ax.set_xlim(-.30, 1.30)
        ax.set_ylim(-.24, ymax + .50)
        ax.tick_params(axis="both", length=0, labelsize=10.5, pad=4)
        ax.grid(axis="y", color="#DEE6EB", linewidth=.75)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(.07, .072, "Lines connect samples from the same donor. Detection requires at least one cell with a raw gene UMI.",
             fontsize=11, color=muted)
    fig.text(.07, .037, "Two-sided paired sign tests on expression, with BH correction across four genes.",
             fontsize=11, color=muted)
    fig.savefig(OUTPUT / "wu_paired_epithelial_comparison.png", dpi=225)
    plt.close(fig)


def main():
    eligibility = donor_eligibility()
    paired = paired_expression(eligibility)
    summary = summarize(paired)
    eligibility.to_csv(OUTPUT / "wu_paired_donor_eligibility.csv")
    paired.to_csv(OUTPUT / "wu_paired_donor_expression.csv", index=False)
    summary.to_csv(OUTPUT / "wu_paired_gene_summary.csv", index=False)
    plot(paired, summary)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
