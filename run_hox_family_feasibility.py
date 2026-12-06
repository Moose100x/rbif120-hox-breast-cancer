"""Describe canonical HOX detection and count abundance in Wu and Reed."""

from collections import Counter
from importlib.metadata import version
import json
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np
import pandas as pd

from hox_detectability import REED_GROUPS, REED_H5AD, WU_ARCHIVE, _load_wu


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "data" / "analysis" / "hox_family_feasibility"
GENES = [
    f"HOX{cluster}{number}"
    for cluster, numbers in {
        "A": (1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 13),
        "B": (1, 2, 3, 4, 5, 6, 7, 8, 9, 13),
        "C": (4, 5, 6, 8, 9, 10, 11, 12, 13),
        "D": (1, 3, 4, 8, 9, 10, 11, 12, 13),
    }.items()
    for number in numbers
]
ORIGINAL = ("HOXB7", "HOXB9", "HOXB13", "HOXD3")
FOCUS = (*ORIGINAL, "HOXC9", "HOXC8")
DEPTH_EDGES = (0, 1000, 3000, 10000, 30000, np.inf)
PAIR_THRESHOLDS = (5, 10, 20, 50, 100)
REED_NAMES = ("epithelial_all", "homeostatic_fibroblast", "vascular_endothelial",
              "perivascular", "mural", "lymphatic_endothelial")


def feature_map(study, symbols, ids):
    frequency = Counter(symbols)
    lookup = {symbol: i for i, symbol in enumerate(symbols) if frequency[symbol] == 1}
    records = []
    for gene in GENES:
        alternatives = sorted({
            symbol for symbol in symbols if symbol.upper() == gene and symbol != gene
        })
        records.append({
            "study": study, "gene": gene, "cluster": gene[:4],
            "exact_symbol_matches": frequency[gene],
            "feature_id": ids[lookup[gene]] if gene in lookup else "",
            "case_variant_symbols": ";".join(alternatives),
            "feature_status": (
                "present" if gene in lookup else "ambiguous" if frequency[gene] else "absent"
            ),
        })
    return records, {gene: lookup[gene] for gene in GENES if gene in lookup}


def extract_wu():
    matrix, symbols, obs = _load_wu()
    records, positions = feature_map("Wu", symbols, symbols)
    if not obs.index.is_unique:
        raise ValueError("Wu cell IDs are not unique.")
    major, minor = obs["celltype_major"], obs["celltype_minor"]
    lymphatic = minor.eq("Endothelial Lymphatic LYVE1")
    groups = {
        "malignant_epithelial": major.eq("Cancer Epithelial"),
        "annotated_normal_epithelial": major.eq("Normal Epithelial"),
        "cancer_associated_fibroblast": major.eq("CAFs"),
        "vascular_endothelial": major.eq("Endothelial") & ~lymphatic,
        "perivascular_like": major.eq("PVL"),
        "lymphatic_endothelial": lymphatic,
    }
    selected = pd.DataFrame(groups).any(axis=1).to_numpy()
    cells = pd.DataFrame({
        "donor": obs.loc[selected, "orig.ident"].to_numpy(),
        "stratum": obs.loc[selected, "subtype"].to_numpy(),
    })
    total = np.asarray(matrix[:, selected].sum(axis=0)).ravel()
    counts = np.full((len(total), len(GENES)), np.nan)
    columns = [GENES.index(gene) for gene in positions]
    counts[:, columns] = matrix[list(positions.values()), :][:, selected].T.toarray()
    print(f"Wu: {len(cells):,} cells across requested populations", flush=True)
    return records, cells, counts, total, {k: v.to_numpy()[selected] for k, v in groups.items()}


def extract_reed():
    data = ad.read_h5ad(REED_H5AD, backed="r")
    try:
        if data.raw is None or not data.obs_names.is_unique:
            raise ValueError("Reed raw counts or unique observation IDs are unavailable.")
        if not data.raw.var_names.is_unique:
            raise ValueError("Reed raw feature IDs are not unique.")
        if "gene_name" in data.raw.var:
            annotation = data.raw.var["gene_name"]
            if data.raw.var_names.equals(data.var_names) and "gene_name" in data.var:
                if not annotation.fillna("").astype(str).equals(data.var["gene_name"].fillna("").astype(str)):
                    raise ValueError("Reed raw and processed gene annotations disagree.")
        else:
            annotation = data.var["gene_name"].reindex(data.raw.var_names)
            if annotation.isna().any():
                raise ValueError("Could not align processed Reed annotations to raw feature IDs.")
        records, positions = feature_map("Reed", annotation.fillna("").astype(str), data.raw.var_names)
        obs = data.obs
        groups = pd.DataFrame({
            name: obs["cell_type"].isin(REED_GROUPS[name]["labels"])
            for name in REED_NAMES
        })
        selected = (obs["condition"].eq("reduction_mammoplasty") & groups.any(axis=1)).to_numpy()
        cells = pd.DataFrame({
            "donor": obs.loc[selected, "donor_id"].to_numpy(),
            "stratum": obs.loc[selected, "sample_type_coarse"].to_numpy(),
        })
        counts = np.full((len(cells), len(GENES)), np.nan)
        total = np.empty(len(cells))
        columns = [GENES.index(gene) for gene in positions]
        offset = 0
        raw = data.raw.X
        for start in range(0, data.n_obs, 12000):
            stop = min(start + 12000, data.n_obs)
            keep = selected[start:stop]
            n = int(keep.sum())
            if not n:
                continue
            block = raw[start:stop, :][keep, :]
            total[offset:offset + n] = np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
            requested = block[:, list(positions.values())]
            counts[offset:offset + n, columns] = (
                requested.toarray() if hasattr(requested, "toarray") else requested
            )
            offset += n
        if offset != len(cells):
            raise ValueError("Reed counts and metadata were not extracted in the same order.")
        print(f"Reed: {len(cells):,} reduction-mammoplasty cells across requested populations", flush=True)
        return records, cells, counts, total, {k: v.to_numpy()[selected] for k, v in groups.items()}
    finally:
        data.file.close()


def score_group(study, group, cells, values, totals, status):
    donors, donor_index = np.unique(cells["donor"], return_inverse=True)
    donor_sizes = np.bincount(donor_index)
    non_hox_depth = totals - np.nansum(values, axis=1)
    depth_bins = pd.cut(non_hox_depth, DEPTH_EDGES, right=False)
    strata = list(cells.groupby("stratum", sort=True).indices.items())
    layers = [
        ("non_hox_umi_bin", str(label), np.flatnonzero(depth_bins == label))
        for label in depth_bins.categories
    ] + [
        ("tumor_subtype" if study == "Wu" else "enrichment_protocol", str(label), indices)
        for label, indices in strata
    ]
    group_rows, donor_rows, layer_rows = [], [], []
    for i, gene in enumerate(GENES):
        row = {"study": study, "population": group, "gene": gene, "cluster": gene[:4],
               "feature_status": status[gene], "population_cells": len(cells),
               "population_donors": len(donors), "median_population_non_hox_umis": np.median(non_hox_depth)}
        if status[gene] != "present":
            group_rows.append(row)
            continue
        raw = values[:, i]
        positive = raw > 0
        n_positive = np.bincount(donor_index[positive], minlength=len(donors))
        percentages = 100 * n_positive / donor_sizes
        umi_by_donor = np.bincount(donor_index, weights=raw, minlength=len(donors))
        total_by_donor = np.bincount(donor_index, weights=totals, minlength=len(donors))
        donor_cpm = 1e6 * umi_by_donor / total_by_donor
        row.update({
            "positive_cells": positive.sum(), "pct_cells_detected": 100 * positive.mean(),
            "total_gene_umis": raw.sum(), "mean_umis_per_cell": raw.mean(),
            "mean_umis_per_positive_cell": raw[positive].mean() if positive.any() else np.nan,
            "median_umis_per_positive_cell": np.median(raw[positive]) if positive.any() else np.nan,
            "pooled_cpm": 1e6 * raw.sum() / totals.sum(),
            "median_donor_cpm": np.median(donor_cpm),
            "median_donor_pct_cells_detected": np.median(percentages),
            "donors_detected_ge_1_cell": (n_positive >= 1).sum(),
            "donors_detected_ge_10_cells": (n_positive >= 10).sum(),
            "pct_donors_detected_ge_1_cell": 100 * (n_positive >= 1).mean(),
            "median_cells_per_donor": np.median(donor_sizes),
            "min_cells_per_donor": donor_sizes.min(), "max_cells_per_donor": donor_sizes.max(),
            **{f"donors_with_both_arms_ge_{n}": (
                (n_positive >= n) & (donor_sizes - n_positive >= n)
            ).sum() for n in PAIR_THRESHOLDS},
        })
        group_rows.append(row)
        for j, donor in enumerate(donors):
            donor_rows.append({
                "study": study, "population": group, "gene": gene, "donor": donor,
                "cells": donor_sizes[j], "detected_cells": n_positive[j],
                "undetected_cells": donor_sizes[j] - n_positive[j],
                "pct_detected": percentages[j], "gene_umis": int(umi_by_donor[j]),
                "pseudobulk_cpm": donor_cpm[j],
                "mean_total_umis_per_cell": total_by_donor[j] / donor_sizes[j],
            })
        for kind, label, indices in layers:
            if len(indices) == 0:
                continue
            present_counts = np.bincount(donor_index[indices], minlength=len(donors))
            positives = np.bincount(donor_index[indices][positive[indices]], minlength=len(donors))
            has_cells = present_counts > 0
            layer_rows.append({
                "study": study, "population": group, "gene": gene, "stratum_type": kind,
                "stratum": label, "cells": len(indices), "donors_with_cells": has_cells.sum(),
                "median_non_hox_umis": np.median(non_hox_depth[indices]),
                "positive_cells": positives.sum(),
                "pct_detected": 100 * positive[indices].mean(),
                "median_donor_pct_detected": 100 * np.median(
                    positives[has_cells] / present_counts[has_cells]),
                "donors_detected_ge_1_cell": (positives >= 1).sum(),
                "donors_with_both_arms_ge_20": ((positives >= 20) & (present_counts - positives >= 20)).sum(),
            })
    return group_rows, donor_rows, layer_rows


def draw_heatmap(frame):
    matrix = frame.pivot(index="gene", columns=["study", "population"], values="pct_cells_detected")
    columns = list(frame[["study", "population"]].drop_duplicates().itertuples(index=False, name=None))
    matrix = matrix.loc[GENES, columns]
    fig, ax = plt.subplots(figsize=(11, 13))
    colors = matplotlib.colormaps["YlGnBu"].with_extremes(bad="#c4c9cf")
    plot = ax.imshow(matrix, cmap=colors, norm=PowerNorm(gamma=0.55, vmin=0,
                     vmax=np.nanmax(matrix.to_numpy())), aspect="auto")
    ax.set_xticks(range(len(columns)), [f"{s}\n{g.replace('_', ' ')}" for s, g in columns],
                  rotation=40, ha="right")
    ax.set_yticks(range(len(GENES)), GENES)
    for gene, label in zip(GENES, ax.get_yticklabels()):
        if gene in FOCUS:
            label.set_fontweight("bold")
    ax.axvline(sum(s == "Wu" for s, _ in columns) - 0.5, color="white", linewidth=2)
    for cut in (11, 21, 30):
        ax.axhline(cut - 0.5, color="white", linewidth=1.5)
    fig.colorbar(plot, ax=ax, shrink=0.65, label="Cells with ≥1 raw UMI (%)")
    ax.set_title("HOX detection across breast single-cell atlas populations", pad=15)
    fig.text(0.10, 0.015, "Pooled cell percentages • nonlinear color scale • gray = unavailable feature • bold = six comparison genes",
             fontsize=9)
    fig.tight_layout(rect=(0, .035, 1, 1))
    fig.savefig(OUT / "hox_detectability_heatmap.png", dpi=200)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    features, results, donors, biases = [], [], [], []
    for study, extractor in (("Wu", extract_wu), ("Reed", extract_reed)):
        inventory, cells, counts, totals, populations = extractor()
        features.extend(inventory)
        status = {row["gene"]: row["feature_status"] for row in inventory}
        observed = counts[:, [status[gene] == "present" for gene in GENES]]
        if (
            cells[["donor", "stratum"]].isna().any().any()
            or (totals <= 0).any()
            or not np.isfinite(totals).all()
            or not np.isfinite(observed).all()
            or (observed < 0).any()
            or not np.equal(observed, np.rint(observed)).all()
            or (observed.sum(axis=1) > totals).any()
        ):
            raise ValueError(f"Invalid metadata or count values in {study}.")
        for group, selected in populations.items():
            if not selected.any():
                raise ValueError(f"No cells were found for {study} / {group}.")
            group_rows, donor_rows, layer_rows = score_group(
                study, group, cells.loc[selected], counts[selected], totals[selected], status
            )
            results.extend(group_rows)
            donors.extend(donor_rows)
            biases.extend(layer_rows)
        del counts, totals, observed

    frame = pd.DataFrame(results)
    frame["original_priority"] = frame["gene"].isin(ORIGINAL)
    frame.to_csv(OUT / "population_metrics.csv", index=False)
    pd.DataFrame(features).to_csv(OUT / "feature_inventory.csv", index=False)
    pd.DataFrame(donors).to_csv(OUT / "donor_metrics.csv", index=False)
    pd.DataFrame(biases).to_csv(OUT / "depth_and_stratum_metrics.csv", index=False)
    frame[frame["gene"].isin(FOCUS)].to_csv(OUT / "six_gene_comparison.csv", index=False)
    rank_columns = ["donors_with_both_arms_ge_20", "donors_detected_ge_10_cells",
                    "median_donor_pct_cells_detected", "gene"]
    ranked = frame[frame["population"].eq("malignant_epithelial")].sort_values(
        rank_columns, ascending=[False, False, False, True]
    )
    rank = pd.Series(pd.array(range(1, len(ranked) + 1), dtype="Int64"), index=ranked.index)
    ranked.insert(0, "feasibility_rank", rank.where(ranked["feature_status"].eq("present")))
    ranked.to_csv(OUT / "wu_malignant_epithelial_ranked.csv", index=False)
    draw_heatmap(frame)
    provenance = {
        "inputs": {file.name: {"bytes": file.stat().st_size, "mtime_ns": file.stat().st_mtime_ns}
                   for file in (WU_ARCHIVE, REED_H5AD)},
        "software": {p: version(p) for p in ("numpy", "pandas", "scipy", "anndata", "matplotlib")},
        "genes": GENES,
        "wu_label_columns": ["celltype_major", "celltype_minor"],
        "reed_reference_condition": "reduction_mammoplasty",
        "reed_cell_type_labels": {name: REED_GROUPS[name]["labels"] for name in REED_NAMES},
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
