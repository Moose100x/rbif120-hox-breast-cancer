"""Analyze HOX-associated programs in Wu malignant epithelial donor pseudobulks.

The primary analysis compares donors above versus at/below the median
pseudobulk HOX expression. A complementary analysis correlates continuous
donor-level HOX expression with pathway module scores. Both are exploratory;
donors, not cells, are the units of replication.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from hox_detectability import _load_wu


ROOT = Path(__file__).parent
DEFAULT_GENE_SETS = (
    ROOT / "data" / "signatures" / "wu_hox_programs_msigdb_2026.2.Hs.gmt"
)
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
PRIORITY_HOX_GENES = ("HOXB7", "HOXB9", "HOXB13", "HOXD3")
MALIGNANT_LABEL = "Cancer Epithelial"
MIN_VARIABLE_GENES_PER_MODULE = 10
MIN_DETECTED_DONORS_FOR_BROADER_INTERPRETATION = 10

MODULE_LABELS = {
    "HALLMARK_FATTY_ACID_METABOLISM": "Fatty acid metabolism",
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS": "Cholesterol homeostasis",
    "REACTOME_PHOSPHOLIPID_METABOLISM": "Phospholipid metabolism",
    "REACTOME_MEMBRANE_TRAFFICKING": "Membrane trafficking",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT",
    "HALLMARK_HYPOXIA": "Hypoxia",
    "HALLMARK_E2F_TARGETS": "E2F targets",
    "HALLMARK_G2M_CHECKPOINT": "G2M checkpoint",
    "HALLMARK_ANGIOGENESIS": "Angiogenesis",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION": "ECM organization",
}


def _read_gene_sets(path: Path) -> dict[str, list[str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Gene-set file not found: {path}")
    gene_sets: dict[str, list[str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise RuntimeError(
                    f"Malformed GMT record at {path}:{line_number}; "
                    "expected name, source, and at least one gene."
                )
            name, _source, *genes = fields
            if name in gene_sets:
                raise RuntimeError(f"Duplicate gene set in GMT file: {name}")
            gene_sets[name] = list(dict.fromkeys(gene for gene in genes if gene))
    missing = set(MODULE_LABELS) - set(gene_sets)
    if missing:
        raise RuntimeError(f"Required gene sets missing from GMT file: {sorted(missing)}")
    return gene_sets


def _benjamini_hochberg(p_values: list[float]) -> list[float]:
    values = np.asarray(p_values, dtype=float)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    valid = np.isfinite(values)
    if not valid.any():
        return adjusted.tolist()
    valid_indices = np.flatnonzero(valid)
    order = np.argsort(values[valid])
    ranked = values[valid][order]
    q_values = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q_values = np.minimum.accumulate(q_values[::-1])[::-1]
    adjusted[valid_indices[order]] = np.clip(q_values, 0, 1)
    return adjusted.tolist()


def _donor_pseudobulk(
    matrix: Any,
    genes: list[str],
    metadata: pd.DataFrame,
) -> tuple[pd.DataFrame, np.ndarray]:
    required = {"orig.ident", "celltype_major"}
    missing = required - set(metadata.columns)
    if missing:
        raise RuntimeError(f"Wu metadata lacks required columns: {sorted(missing)}")
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique; resolve duplicates first.")

    malignant = metadata["celltype_major"].astype(str).eq(MALIGNANT_LABEL)
    selected_metadata = metadata.loc[malignant]
    if selected_metadata.empty:
        raise RuntimeError(f"No Wu cells found for cell type {MALIGNANT_LABEL!r}")
    if selected_metadata["orig.ident"].isna().any():
        raise RuntimeError("Wu malignant epithelial cells contain missing donor IDs.")

    donor_rows: list[dict[str, Any]] = []
    pseudobulk_counts: list[np.ndarray] = []
    for donor_id, cells in selected_metadata.groupby("orig.ident", sort=True):
        cell_positions = metadata.index.get_indexer(cells.index)
        if np.any(cell_positions < 0):
            raise RuntimeError(f"Could not align metadata rows for donor {donor_id}.")
        summed = matrix[:, cell_positions].sum(axis=1)
        pseudobulk_counts.append(np.asarray(summed).ravel().astype(np.int64))

        row: dict[str, Any] = {
            "donor_id": str(donor_id),
            "n_malignant_epithelial_cells": int(len(cell_positions)),
            "library_umis": int(np.asarray(summed).sum()),
        }
        if "subtype" in cells:
            subtypes = cells["subtype"].dropna().astype(str).value_counts()
            row["subtype"] = (
                str(subtypes.index[0]) if len(subtypes) else "unknown"
            )
            row["subtype_labels_in_donor"] = ";".join(sorted(subtypes.index.astype(str)))
        else:
            row["subtype"] = "not_available"
            row["subtype_labels_in_donor"] = "not_available"
        donor_rows.append(row)

    if len(donor_rows) < 4:
        raise RuntimeError(
            "At least four malignant epithelial donors are required for this "
            "exploratory analysis."
        )
    counts = np.vstack(pseudobulk_counts)
    library_sizes = counts.sum(axis=1)
    if np.any(library_sizes <= 0):
        raise RuntimeError("A donor pseudobulk has a zero total count.")

    gene_index = {gene: index for index, gene in enumerate(genes)}
    for gene in PRIORITY_HOX_GENES:
        if gene not in gene_index:
            raise RuntimeError(f"Priority HOX gene missing from Wu matrix: {gene}")
        values = counts[:, gene_index[gene]]
        cpm = values / library_sizes * 1_000_000
        log_cpm = np.log2(cpm + 1)
        detected = values > 0
        for row, count, gene_cpm, gene_log_cpm, is_detected in zip(
            donor_rows, values, cpm, log_cpm, detected
        ):
            row[f"{gene}_pseudobulk_counts"] = int(count)
            row[f"{gene}_CPM"] = float(gene_cpm)
            row[f"{gene}_log2_CPM_plus_1"] = float(gene_log_cpm)
            row[f"{gene}_detected"] = bool(is_detected)

    return pd.DataFrame(donor_rows), counts


def _score_modules(
    counts: np.ndarray,
    genes: list[str],
    gene_sets: dict[str, list[str]],
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    library_sizes = counts.sum(axis=1)
    log_cpm = np.log2(counts / library_sizes[:, None] * 1_000_000 + 1)
    gene_index = {gene: index for index, gene in enumerate(genes)}
    scores: dict[str, np.ndarray] = {}
    coverage: list[dict[str, Any]] = []

    for set_name in MODULE_LABELS:
        members = gene_sets[set_name]
        mapped = [gene for gene in members if gene in gene_index]
        indices = np.asarray([gene_index[gene] for gene in mapped], dtype=int)
        if len(indices):
            expression = log_cpm[:, indices]
            gene_means = expression.mean(axis=0)
            gene_sd = expression.std(axis=0, ddof=1)
            variable = gene_sd > 0
            standardized = (expression[:, variable] - gene_means[variable]) / gene_sd[variable]
            n_variable = int(variable.sum())
        else:
            standardized = np.empty((counts.shape[0], 0), dtype=float)
            n_variable = 0

        coverage_row = {
            "gene_set": set_name,
            "program": MODULE_LABELS[set_name],
            "source_set_size": len(members),
            "mapped_gene_count": len(mapped),
            "variable_mapped_gene_count": n_variable,
            "mapped_genes": mapped,
        }
        coverage.append(coverage_row)
        if n_variable < MIN_VARIABLE_GENES_PER_MODULE:
            raise RuntimeError(
                f"{set_name} has only {n_variable} variable mapped genes in Wu "
                f"(minimum {MIN_VARIABLE_GENES_PER_MODULE})."
            )
        scores[set_name] = standardized.mean(axis=1)

    return pd.DataFrame(scores), coverage


def _run_tests(
    donor_table: pd.DataFrame,
    module_scores: pd.DataFrame,
    coverage: list[dict[str, Any]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    high_low_rows: list[dict[str, Any]] = []
    continuous_rows: list[dict[str, Any]] = []
    coverage_by_set = {row["gene_set"]: row for row in coverage}

    for gene in PRIORITY_HOX_GENES:
        expression = donor_table[f"{gene}_log2_CPM_plus_1"].to_numpy(dtype=float)
        cutoff = float(np.median(expression))
        high = expression > cutoff
        low = ~high
        detected_donors = int(donor_table[f"{gene}_detected"].sum())
        support = (
            "broader_detectability"
            if detected_donors >= MIN_DETECTED_DONORS_FOR_BROADER_INTERPRETATION
            else "limited_detectability_exploratory"
        )

        if not high.any() or not low.any():
            raise RuntimeError(
                f"{gene} median split produced an empty group; "
                "do not force a high/low test."
            )

        for set_name in MODULE_LABELS:
            module = module_scores[set_name].to_numpy(dtype=float)
            high_values = module[high]
            low_values = module[low]
            test = mannwhitneyu(high_values, low_values, alternative="two-sided")
            high_low_rows.append(
                {
                    "hox_gene": gene,
                    "program": MODULE_LABELS[set_name],
                    "gene_set": set_name,
                    "split_rule": "high > donor median; low <= donor median",
                    "donor_median_log2_CPM_plus_1": cutoff,
                    "high_donors": int(high.sum()),
                    "low_donors": int(low.sum()),
                    "donors_with_detected_hox": detected_donors,
                    "detectability_note": support,
                    "high_median_module_z": float(np.median(high_values)),
                    "low_median_module_z": float(np.median(low_values)),
                    "median_difference_high_minus_low_z": float(
                        np.median(high_values) - np.median(low_values)
                    ),
                    "mann_whitney_u": float(test.statistic),
                    "p_value": float(test.pvalue),
                    "mapped_genes": coverage_by_set[set_name]["mapped_gene_count"],
                    "variable_mapped_genes": coverage_by_set[set_name][
                        "variable_mapped_gene_count"
                    ],
                }
            )

            correlation = spearmanr(expression, module)
            continuous_rows.append(
                {
                    "hox_gene": gene,
                    "program": MODULE_LABELS[set_name],
                    "gene_set": set_name,
                    "donors": len(expression),
                    "donors_with_detected_hox": detected_donors,
                    "detectability_note": support,
                    "spearman_rho": (
                        float(correlation.statistic)
                        if np.isfinite(correlation.statistic)
                        else np.nan
                    ),
                    "p_value": (
                        float(correlation.pvalue)
                        if np.isfinite(correlation.pvalue)
                        else np.nan
                    ),
                    "mapped_genes": coverage_by_set[set_name]["mapped_gene_count"],
                    "variable_mapped_genes": coverage_by_set[set_name][
                        "variable_mapped_gene_count"
                    ],
                }
            )

    high_low = pd.DataFrame(high_low_rows)
    continuous = pd.DataFrame(continuous_rows)
    high_low["bh_fdr_q_value"] = _benjamini_hochberg(
        high_low["p_value"].tolist()
    )
    continuous["bh_fdr_q_value"] = _benjamini_hochberg(
        continuous["p_value"].tolist()
    )
    return high_low, continuous


def _make_figure(
    high_low: pd.DataFrame,
    continuous: pd.DataFrame,
    output: Path,
) -> None:
    genes = list(PRIORITY_HOX_GENES)
    programs = list(MODULE_LABELS.values())
    high_matrix = (
        high_low.pivot(index="hox_gene", columns="program", values="median_difference_high_minus_low_z")
        .reindex(index=genes, columns=programs)
        .to_numpy(dtype=float)
    )
    continuous_matrix = (
        continuous.pivot(index="hox_gene", columns="program", values="spearman_rho")
        .reindex(index=genes, columns=programs)
        .to_numpy(dtype=float)
    )
    high_q = (
        high_low.pivot(index="hox_gene", columns="program", values="bh_fdr_q_value")
        .reindex(index=genes, columns=programs)
        .to_numpy(dtype=float)
    )
    continuous_q = (
        continuous.pivot(index="hox_gene", columns="program", values="bh_fdr_q_value")
        .reindex(index=genes, columns=programs)
        .to_numpy(dtype=float)
    )

    finite_high = np.abs(high_matrix[np.isfinite(high_matrix)])
    high_limit = float(np.quantile(finite_high, 0.95)) if len(finite_high) else 1.0
    high_limit = max(high_limit, 0.25)
    fig, axes = plt.subplots(2, 1, figsize=(15, 7.5), constrained_layout=True)
    panels = [
        (
            axes[0],
            high_matrix,
            high_q,
            "Median-split high vs low (high-minus-low module z-score)",
            "coolwarm",
            -high_limit,
            high_limit,
        ),
        (
            axes[1],
            continuous_matrix,
            continuous_q,
            "Continuous donor-level association (Spearman rho)",
            "coolwarm",
            -1,
            1,
        ),
    ]
    for ax, values, q_values, title, cmap, vmin, vmax in panels:
        image = ax.imshow(values, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold")
        ax.set_xticks(np.arange(len(programs)), programs, rotation=35, ha="right")
        ax.set_yticks(np.arange(len(genes)), genes)
        ax.set_xticks(np.arange(-0.5, len(programs), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(genes), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.5)
        ax.tick_params(which="minor", bottom=False, left=False)
        for row in range(len(genes)):
            for col in range(len(programs)):
                value = values[row, col]
                q_value = q_values[row, col]
                label = (
                    f"{value:.2f}\nq={q_value:.2f}"
                    if np.isfinite(value) and np.isfinite(q_value)
                    else "NA"
                )
                ax.text(col, row, label, ha="center", va="center", fontsize=7)
        colorbar = fig.colorbar(image, ax=ax, fraction=0.018, pad=0.012)
        colorbar.ax.tick_params(labelsize=8)

    fig.suptitle(
        "HOX-associated programs in Wu malignant epithelial donor pseudobulks",
        fontsize=15,
        fontweight="bold",
    )
    fig.text(
        0.01,
        -0.015,
        "Exploratory donor-level results. Median split uses donor pseudobulk HOX log2(CPM+1); q-values are BH-adjusted across all HOX-by-program tests within each panel. HOXD3 is detected in only 7 of 20 donors.",
        fontsize=8,
        color="#4d5966",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(fig)


def run_analysis(gene_set_path: Path, output_dir: Path) -> dict[str, Any]:
    matrix, genes, metadata = _load_wu()
    gene_sets = _read_gene_sets(gene_set_path)
    donor_table, pseudobulk = _donor_pseudobulk(matrix, genes, metadata)
    module_scores, coverage = _score_modules(pseudobulk, genes, gene_sets)
    high_low, continuous = _run_tests(donor_table, module_scores, coverage)

    donor_output = output_dir / "wu_hox_donor_pseudobulk.csv"
    score_output = output_dir / "wu_hox_donor_module_scores.csv"
    coverage_output = output_dir / "wu_hox_module_gene_coverage.csv"
    high_low_output = output_dir / "wu_hox_high_low_results.csv"
    continuous_output = output_dir / "wu_hox_continuous_association_results.csv"
    figure_output = output_dir / "wu_hox_program_associations.png"
    metadata_output = output_dir / "wu_hox_program_analysis.json"
    output_dir.mkdir(parents=True, exist_ok=True)

    donor_table.to_csv(donor_output, index=False)
    score_table = pd.concat(
        [donor_table[["donor_id"]].reset_index(drop=True), module_scores], axis=1
    )
    score_table.to_csv(score_output, index=False)
    coverage_frame = pd.DataFrame(
        [
            {key: value for key, value in row.items() if key != "mapped_genes"}
            | {"mapped_genes": ";".join(row["mapped_genes"])}
            for row in coverage
        ]
    )
    coverage_frame.to_csv(coverage_output, index=False)
    high_low.to_csv(high_low_output, index=False)
    continuous.to_csv(continuous_output, index=False)
    _make_figure(high_low, continuous, figure_output)

    detected_counts = {
        gene: int(donor_table[f"{gene}_detected"].sum())
        for gene in PRIORITY_HOX_GENES
    }
    support = {
        gene: {
            "donors_detected": detected_counts[gene],
            "donors_total": int(len(donor_table)),
            "interpretation": (
                "broader_detectability"
                if detected_counts[gene] >= MIN_DETECTED_DONORS_FOR_BROADER_INTERPRETATION
                else "limited_detectability_exploratory"
            ),
        }
        for gene in PRIORITY_HOX_GENES
    }
    report = {
        "scope": (
            "Primary discovery analysis in Wu Cancer Epithelial cells. Donor "
            "pseudobulk is the unit of replication. The proposal's median-split "
            "HOX-high versus HOX-low comparison is primary; continuous Spearman "
            "association is a complementary exploratory analysis. This is not "
            "causal inference or cell-level differential expression."
        ),
        "input": {
            "dataset": "Wu et al., GEO GSE176078",
            "matrix_archive": "data/raw/wu/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz",
            "cell_type_column": "celltype_major",
            "selected_cell_type": MALIGNANT_LABEL,
            "donor_column": "orig.ident",
            "cell_count": int(donor_table["n_malignant_epithelial_cells"].sum()),
            "donor_count": int(len(donor_table)),
        },
        "methods": {
            "priority_hox_genes": list(PRIORITY_HOX_GENES),
            "donor_pseudobulk": (
                "Sum raw counts across malignant epithelial cells within each "
                "donor; normalize each pseudobulk by its total UMIs to CPM and "
                "transform expression as log2(CPM+1). All donors with malignant "
                "epithelial cells are retained."
            ),
            "high_low_primary": (
                "Within each HOX gene, high donors have pseudobulk log2(CPM+1) "
                "strictly above the median; low donors are at or below the median. "
                "Compare donor module scores by two-sided Mann-Whitney U. Unequal "
                "groups can occur when the median is tied."
            ),
            "continuous_add_on": (
                "Two-sided Spearman correlation between donor pseudobulk "
                "HOX log2(CPM+1) and donor module score."
            ),
            "module_score": (
                "For each gene set, calculate log2(CPM+1) per donor for each "
                "member gene, standardize each gene across donors, then average "
                "the standardized values across variable mapped member genes."
            ),
            "multiple_testing": (
                "Benjamini-Hochberg FDR separately across the 40 HOX-by-program "
                "tests in the high/low panel and the 40 tests in the continuous "
                "panel."
            ),
            "pathway_resource": {
                "name": "MSigDB human Hallmark and Reactome collections",
                "release": "2026.2.Hs",
                "gene_set_file": gene_set_path.name,
                "hallmark_url": (
                    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/"
                    "2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt"
                ),
                "reactome_url": (
                    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/"
                    "2026.2.Hs/c2.cp.reactome.v2026.2.Hs.symbols.gmt"
                ),
            },
            "program_mapping": (
                "Membrane remodeling is operationalized as phospholipid "
                "metabolism and membrane trafficking. Tumor microenvironment "
                "programs are represented by angiogenesis and extracellular "
                "matrix organization. These signatures are related proxies, not "
                "a direct measurement of membrane remodeling or stromal cell activity."
            ),
            "not_adjusted_for": [
                "breast cancer subtype",
                "donor clinical covariates",
            ],
        },
        "priority_gene_detectability": support,
        "module_gene_coverage": coverage_frame.to_dict(orient="records"),
        "outputs": {
            "donor_pseudobulk": donor_output.name,
            "donor_module_scores": score_output.name,
            "module_gene_coverage": coverage_output.name,
            "high_low_results": high_low_output.name,
            "continuous_results": continuous_output.name,
            "figure": figure_output.name,
        },
    }
    metadata_output.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene-sets", type=Path, default=DEFAULT_GENE_SETS)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    report = run_analysis(args.gene_sets, args.output_dir)
    print(
        f"Analyzed {report['input']['cell_count']:,} malignant epithelial cells "
        f"from {report['input']['donor_count']} donors."
    )
    for gene, summary in report["priority_gene_detectability"].items():
        print(
            f"{gene}: detected in {summary['donors_detected']}/"
            f"{summary['donors_total']} donors "
            f"({summary['interpretation']})."
        )
    print(f"Results written to: {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
