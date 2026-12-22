"""Summarize two exploratory lipid-program associations from saved Wu results."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd


OUTPUT = Path(__file__).resolve().parent
RESULTS = OUTPUT.parent / "question2_expanded" / "tested_associations.csv"
CANDIDATES = (
    ("HOXD9", "Blood vascular endothelium", "Fatty acid metabolism"),
    ("HOXA1", "PVL", "Phospholipid metabolism"),
)


def make_slide():
    results = pd.read_csv(RESULTS).set_index(["hox_gene", "population", "program"])
    selected = results.loc[list(CANDIDATES)]
    if len(results) != 1570 or results["bh_q_expanded"].lt(.05).any():
        raise ValueError("The saved expanded testing family does not match the slide caption.")
    if not selected["bh_q_expanded"].eq(results["bh_q_expanded"].min()).all():
        raise ValueError("The selected comparisons no longer share the lowest adjusted q-value.")

    navy, muted, teal = "#142D44", "#4B6274", "#00766C"
    fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
    fig.text(.066, .915, "HOX–lipid associations in the tumor microenvironment",
             fontsize=22, weight="bold", color=navy)
    fig.text(.066, .859, "Two exploratory examples from 1,570 donor-level comparisons across Wu populations",
             fontsize=12, color=muted)
    ax = fig.add_axes([.39, .295, .47, .411])
    labels = [("HOXD9 · Fatty acid metabolism", "Blood vascular endothelium"),
              ("HOXA1 · Phospholipid metabolism", "Perivascular-like cells")]
    for (y, row), (title, population) in zip(zip([1, 0], selected.itertuples()), labels):
        primary = row.rho_subtype
        adjusted = row.rho_subtype_technical_state_pc1
        ax.plot([adjusted, primary], [y, y], color="#97AAA9", lw=2.4, zorder=2)
        ax.scatter(primary, y, color=teal, s=78, zorder=3)
        ax.scatter(adjusted, y, facecolor="white", edgecolor=teal, s=78, linewidth=1.7, zorder=3)
        ax.annotate(f"{primary:.3f}", (primary, y), xytext=(0, 11), textcoords="offset points",
                    ha="center", fontsize=11, color=navy)
        ax.annotate(f"{adjusted:.3f}", (adjusted, y), xytext=(0, 11), textcoords="offset points",
                    ha="center", fontsize=11, color=navy)
        fig_y = .295 + (y + .55) * .411 / 2.10
        fig.text(.066, fig_y + .019, title, fontsize=13, weight="bold", color=navy)
        fig.text(.066, fig_y - .026, f"{population}  |  {int(row.retained_donors)} donors",
                 fontsize=11, color=muted)
    ax.set_xlim(0, 1)
    ax.set_ylim(-.55, 1.55)
    ax.set_yticks([])
    ax.set_xticks([0, .2, .4, .6, .8, 1])
    ax.tick_params(length=0, labelsize=10, colors=navy)
    ax.set_xlabel("Donor-level rank correlation (ρ)", fontsize=12, color=navy)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#DFE7EC")
    for spine in ax.spines.values():
        spine.set_visible(False)
    legend = [
        Line2D([], [], marker="o", linestyle="none", markerfacecolor=teal, markeredgecolor=teal,
               label="Subtype-adjusted"),
        Line2D([], [], marker="o", linestyle="none", markerfacecolor="white", markeredgecolor=teal,
               label="Additional technical and cell-state adjustment"),
    ]
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.39, .787), ncol=2,
               frameon=False, fontsize=10, borderaxespad=0)
    q = float(selected["bh_q_expanded"].iloc[0])
    fig.text(.066, .131, f"Both shared the minimum global BH q of {q:.5f}. No association passed BH q < 0.05.",
             fontsize=11, weight="bold", color=navy)
    fig.text(.066, .077, "The additionally adjusted correlations are descriptive sensitivity estimates.",
             fontsize=11, color=muted)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    if not all(label.get_window_extent(renderer).x1 <= fig.bbox.x1 for label in fig.texts):
        raise ValueError("A slide label exceeds the page width.")
    return fig


if __name__ == "__main__":
    slide = make_slide()
    slide.savefig(OUTPUT / "wu_microenvironment_lipid_associations.png", dpi=225, facecolor="white")
    plt.close(slide)
