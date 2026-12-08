"""Make expanded Wu within- and cross-population heatmaps from the frozen results."""

from io import BytesIO

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter

from analyze_wu_hox_programs import MODULE_LABELS
from run_expanded_question2 import GENES, OUT, PATHWAYS


INK = "#142D44"
INELIGIBLE = "#E9ECF0"
UNAVAILABLE = "#B0B9C6"
STATES = ["tested_nonsignificant", "tested_bh_lt_0_05", "context_only", "ineligible", "unavailable"]


def matrix_for(frame, rows, columns, row_key, column_key, value):
    return (frame.pivot(index=row_key, columns=column_key, values=value)
            .reindex(index=rows, columns=columns).to_numpy())


def draw_grid(ax, effects, statuses):
    backgrounds = np.where(statuses == "unavailable", 1, 0)
    ax.imshow(backgrounds, aspect="auto", cmap=ListedColormap([INELIGIBLE, UNAVAILABLE]),
              vmin=0, vmax=1)
    result = ax.imshow(np.ma.masked_invalid(effects), aspect="auto", cmap="RdBu_r",
                       vmin=-1, vmax=1)
    ax.set_xticks(np.arange(-.5, effects.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-.5, effects.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=.45)
    ax.tick_params(which="both", length=0, colors=INK)
    return result


def legend(fig):
    fig.legend(handles=[Patch(facecolor=INELIGIBLE, label="Ineligible"),
                        Patch(facecolor=UNAVAILABLE, label="Unavailable")],
               loc="lower left", bbox_to_anchor=(.075, .042), ncol=2,
               frameon=False, fontsize=9)
    fig.text(.09, .036, "* BH q < 0.05 in the expanded family   •   † epithelial context only",
             fontsize=8.7, color=INK)


def population_key_page(pdf, key):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(.072, .945, "Population key for the expanded screen", fontsize=21, weight="bold", color=INK)
    fig.text(.072, .902, "IDs in the cross-population heatmaps • retained donors after library and subtype checks",
             fontsize=10.5, color=INK)
    half = (len(key) + 1) // 2
    for side, frame in enumerate((key.iloc[:half], key.iloc[half:])):
        x = .072 + .467 * side
        for i, row in enumerate(frame.itertuples()):
            y = .844 - .034 * i
            count = "unavailable" if row.inventory_status == "unavailable" else str(int(row.retained_donors))
            context = " †" if row.role == "context" else ""
            fig.text(x, y, row.population_id, color=INK, fontsize=9, weight="bold")
            fig.text(x + .05, y, row.population.replace("_", " ") + context, color=INK, fontsize=8.8)
            fig.text(x + .397, y, count, color=INK, fontsize=8.4, ha="right")
    fig.text(.072, .075, "† Epithelial context. The complete inventory also lists ineligible populations and annotation aliases.",
             fontsize=9, color=INK)
    pdf.savefig(fig)
    plt.close(fig)


def within_page(pdf, group, data):
    fig = plt.figure(figsize=(8.5, 11))
    ax = fig.add_axes([.168, .105, .684, .75])
    title = f"{group.population}  |  {group.population_id}"
    fig.text(.09, .95, title, fontsize=17, color=INK, weight="bold")
    tested = data["result_status"].isin(STATES[:2]).sum()
    eligible = data["rho_subtype"].notna().sum()
    cohort = f"{int(group.retained_donors)} retained donors • {int(group.retained_cells):,} cells"
    scope = f"{tested} expanded-family tests" if group.role == "tme" else f"{eligible} contextual estimates"
    fig.text(.09, .915, f"{cohort} • {scope}", fontsize=10, color=INK)
    effects = matrix_for(data, GENES, PATHWAYS, "hox_gene", "gene_set", "rho_subtype")
    status = matrix_for(data, GENES, PATHWAYS, "hox_gene", "gene_set", "result_status")
    image = draw_grid(ax, effects, status)
    ax.set_yticks(range(len(GENES)), GENES, fontsize=7.6)
    ax.set_xticks(range(len(PATHWAYS)), [
        MODULE_LABELS[key].replace(" metabolism", "\nmetabolism").replace(" homeostasis", "\nhomeostasis")
        .replace(" trafficking", "\ntrafficking").replace(" organization", "\norganization")
        for key in PATHWAYS
    ], fontsize=6.9)
    ax.xaxis.tick_top()
    for i, j in zip(*np.where(np.isfinite(effects))):
        value = effects[i, j]
        mark = "*" if status[i, j] == "tested_bh_lt_0_05" else "†" if status[i, j] == "context_only" else ""
        ax.text(j, i, f"{value:+.2f}{mark}", ha="center", va="center", fontsize=7.3,
                color="white" if abs(value) > .63 else INK)
    cax = fig.add_axes([.874, .239, .024, .45])
    fig.colorbar(image, cax=cax, label="Subtype-adjusted rank correlation")
    legend(fig)
    pdf.savefig(fig)
    plt.close(fig)


def cross_page(pdf, pathway, data, genes, populations):
    fig = plt.figure(figsize=(max(12, len(populations) * .34), 9))
    ax = fig.add_axes([.09, .13, .812, .71])
    fig.text(.084, .95, f"Across populations  |  {MODULE_LABELS[pathway]}",
             fontsize=20, color=INK, weight="bold")
    fig.text(.084, .912, "Same HOX genes and pathway across lineages • population IDs are keyed on page 1",
             fontsize=11, color=INK)
    effects = matrix_for(data, genes, populations, "hox_gene", "population_id", "rho_subtype")
    statuses = matrix_for(data, genes, populations, "hox_gene", "population_id", "result_status")
    image = draw_grid(ax, effects, statuses)
    ax.set_yticks(range(len(genes)), genes, fontsize=8.4)
    ax.set_xticks(range(len(populations)), populations, fontsize=8.2, rotation=45, ha="left")
    ax.xaxis.tick_top()
    for marker, name in (("*", "tested_bh_lt_0_05"), ("†", "context_only")):
        for i, j in zip(*np.where(statuses == name)):
            ax.text(j, i, marker, ha="center", va="center", fontsize=8.4,
                    color="white" if abs(effects[i, j]) > .63 else INK)
    cax = fig.add_axes([.921, .294, .012, .4])
    fig.colorbar(image, cax=cax, label="Subtype-adjusted rank correlation")
    legend(fig)
    fig.text(.084, .078, "Genes shown have eligible estimates in at least two tumor microenvironment populations for this pathway.",
             color=INK, fontsize=9)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    data = pd.read_csv(OUT / "all_comparisons.csv")
    inventory = pd.read_csv(OUT / "population_inventory.csv")
    canonical = inventory[inventory["inventory_status"].ne("alias")]
    adequate = canonical[canonical["inventory_status"].eq("observed") & canonical["population_exclusion"].isna()]
    unavailable = canonical[canonical["inventory_status"].eq("unavailable")]
    key = pd.concat([adequate, unavailable], ignore_index=True)
    key.to_csv(OUT / "plot_population_key.csv", index=False)
    cross = data[data["inventory_status"].ne("alias")].copy()
    cross = cross[["hox_gene", "gene_set", "program", "population_id", "population", "major",
                   "annotation_level", "role", "retained_donors", "result_status", "exclusion_reason",
                   "rho_subtype", "bh_q_expanded", "by_q_expanded", "rho_subtype_depth_cells_mito",
                   "rho_subtype_technical_state_pc1", "loo_rho_min", "loo_rho_max"]]
    cross.sort_values(["hox_gene", "program", "population_id"]).to_csv(
        OUT / "cross_population_comparison.csv", index=False
    )
    buffer = BytesIO()
    bookmarks = ["Population key"]
    with PdfPages(buffer) as pdf:
        population_key_page(pdf, key)
        for group in adequate.itertuples():
            within_page(pdf, group, data[data["population_id"].eq(group.population_id)])
            bookmarks.append(f"{group.population_id} · {group.population}")
        for pathway in PATHWAYS:
            subset = cross[cross["gene_set"].eq(pathway)]
            counts = subset[subset["result_status"].isin(STATES[:2])]["hox_gene"].value_counts()
            genes = [g for g in GENES if counts.get(g, 0) >= 2]
            if genes:
                cross_page(pdf, pathway, subset, genes, key["population_id"].tolist())
                bookmarks.append(f"Cross-population · {MODULE_LABELS[pathway]}")
    writer = PdfWriter()
    writer.append(PdfReader(buffer))
    for i, title in enumerate(bookmarks):
        writer.add_outline_item(title=title, page_number=i)
    writer.add_metadata({"/Title": "Expanded Wu HOX Microenvironment Heatmaps"})
    writer.write(OUT / "expanded_HOX_heatmaps.pdf")
    print(f"Built {len(bookmarks) - 1} bookmarked heatmaps and a population key.", flush=True)


if __name__ == "__main__":
    main()
