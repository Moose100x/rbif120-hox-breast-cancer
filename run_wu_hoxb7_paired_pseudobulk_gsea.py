"""Run preranked enrichment for the project's prespecified Wu HOX programs."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyze_wu_hox_programs import (
    DEFAULT_GENE_SETS,
    MODULE_LABELS,
    _read_gene_sets,
)


ROOT = Path(__file__).parent
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
RESULTS_FILE = "wu_hoxb7_paired_pseudobulk_de_results_all_genes.csv"
N_PERMUTATIONS = 10_000
RANDOM_SEED = 20261121
RANK_METRIC = "stat"


def _enrichment_score(
    ranked_weights: np.ndarray,
    hit_positions: np.ndarray,
) -> tuple[float, int]:
    """Return weighted GSEA ES and the peak hit index in the ranked universe."""
    n_genes = len(ranked_weights)
    n_hits = len(hit_positions)
    if n_hits == 0 or n_hits >= n_genes:
        raise ValueError("A gene set must contain between 1 and N-1 ranked genes.")

    hit_weights = ranked_weights[hit_positions]
    weight_sum = hit_weights.sum()
    if not np.isfinite(weight_sum) or weight_sum <= 0:
        raise RuntimeError("Cannot calculate GSEA running sum from zero hit weights.")
    cumulative_hits = np.cumsum(hit_weights / weight_sum)
    misses_before = hit_positions - np.arange(n_hits)
    after_hits = cumulative_hits - misses_before / (n_genes - n_hits)
    before_hits = np.concatenate(
        ([0.0], cumulative_hits[:-1])
    ) - misses_before / (n_genes - n_hits)
    max_index = int(np.argmax(after_hits))
    min_index = int(np.argmin(before_hits))
    max_score = float(after_hits[max_index])
    min_score = float(before_hits[min_index])
    if max_score >= abs(min_score):
        return max_score, max_index
    return min_score, min_index


def _leading_edge(
    ranked_genes: np.ndarray,
    hit_positions: np.ndarray,
    es: float,
    peak_hit_index: int,
) -> list[str]:
    if es >= 0:
        selected = hit_positions[: peak_hit_index + 1]
    else:
        selected = hit_positions[peak_hit_index:]
    return ranked_genes[selected].astype(str).tolist()


def _run_gsea(
    results: pd.DataFrame,
    gene_sets: dict[str, list[str]],
    n_permutations: int = N_PERMUTATIONS,
    random_seed: int = RANDOM_SEED,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    required = {"gene", RANK_METRIC, "pvalue"}
    missing_columns = required - set(results.columns)
    if missing_columns:
        raise RuntimeError(f"DE results lack required columns: {sorted(missing_columns)}")
    if results["gene"].duplicated().any():
        raise RuntimeError("DE results contain duplicate gene symbols.")
    usable = results.loc[
        results[RANK_METRIC].notna()
        & np.isfinite(results[RANK_METRIC])
        & results["pvalue"].notna()
        & results["pvalue"].between(0, 1)
    ].copy()
    if len(usable) < 2:
        raise RuntimeError("Fewer than two valid gene-level statistics for ranking.")
    if not usable["gene"].astype(str).is_unique:
        raise RuntimeError("Ranked gene symbols are not unique.")
    usable["gene"] = usable["gene"].astype(str)
    usable = usable.sort_values(
        [RANK_METRIC, "gene"], ascending=[False, True], kind="mergesort"
    ).reset_index(drop=True)
    ranked_genes = usable["gene"].to_numpy()
    ranked_stats = usable[RANK_METRIC].to_numpy(dtype=float)
    ranked_weights = np.abs(ranked_stats)
    if not np.isfinite(ranked_weights).all() or np.all(ranked_weights == 0):
        raise RuntimeError("Rank metric has invalid or all-zero absolute values.")
    gene_positions = {gene: idx for idx, gene in enumerate(ranked_genes)}
    universe = set(gene_positions)
    rng = np.random.default_rng(random_seed)
    rows: list[dict[str, Any]] = []

    for set_name, members in gene_sets.items():
        mapped = sorted(universe.intersection(members))
        if not mapped:
            raise RuntimeError(f"{set_name} has no genes in the DE testing universe.")
        if len(mapped) >= len(ranked_genes):
            raise RuntimeError(f"{set_name} spans the entire ranked gene universe.")
        hit_positions = np.sort(
            np.asarray([gene_positions[gene] for gene in mapped], dtype=int)
        )
        observed_es, peak_hit_index = _enrichment_score(
            ranked_weights, hit_positions
        )
        null_es = np.empty(n_permutations, dtype=float)
        for permutation in range(n_permutations):
            random_hits = np.sort(
                rng.choice(len(ranked_genes), size=len(mapped), replace=False)
            )
            null_es[permutation], _ = _enrichment_score(
                ranked_weights, random_hits
            )

        if observed_es >= 0:
            same_direction = null_es[null_es > 0]
            tail_count = int(np.count_nonzero(null_es >= observed_es))
        else:
            same_direction = -null_es[null_es < 0]
            tail_count = int(np.count_nonzero(null_es <= observed_es))
        if same_direction.size == 0 or same_direction.mean() <= 0:
            raise RuntimeError(
                f"Could not normalize {set_name}: no null scores in observed direction."
            )
        nominal_p = (tail_count + 1) / (n_permutations + 1)
        rows.append(
            {
                "gene_set": set_name,
                "program": MODULE_LABELS.get(set_name, set_name),
                "source_gene_count": len(set(members)),
                "mapped_gene_count": len(mapped),
                "enrichment_score": observed_es,
                "normalized_enrichment_score": float(
                    observed_es / same_direction.mean()
                ),
                "nominal_p_value": nominal_p,
                "permutations": n_permutations,
                "null_same_direction_count": int(same_direction.size),
                "leading_edge_gene_count": len(
                    _leading_edge(
                        ranked_genes, hit_positions, observed_es, peak_hit_index
                    )
                ),
                "leading_edge_genes": ";".join(
                    _leading_edge(
                        ranked_genes, hit_positions, observed_es, peak_hit_index
                    )
                ),
            }
        )

    output = pd.DataFrame(rows)
    output["bh_fdr_q_value"] = _benjamini_hochberg(output["nominal_p_value"])
    details = {
        "software": {
            "python": (
                f"{sys.version_info.major}.{sys.version_info.minor}."
                f"{sys.version_info.micro}"
            ),
            "implementation": "Project-local weighted preranked GSEA",
        },
        "rank_metric": (
            "Signed PyDESeq2 Wald statistic; positive values favor HOXB7-Detected."
        ),
        "universe_gene_count": len(ranked_genes),
        "ranked_gene_count": len(ranked_genes),
        "gene_set_count": len(gene_sets),
        "gene_set_names": list(gene_sets),
        "permutations_per_gene_set": n_permutations,
        "random_seed": random_seed,
        "weight_exponent": 1,
        "permutation_scheme": (
            "Random gene-set permutations sampled without replacement from the "
            "tested-gene universe, preserving each mapped gene-set size."
        ),
        "nominal_p_value": (
            "(same-direction null scores at least as extreme as observed + 1) / "
            "(permutations + 1)"
        ),
        "normalization": (
            "Observed ES divided by the mean random-set ES in the same direction."
        ),
        "multiple_testing": (
            "Benjamini-Hochberg adjustment across the 10 prespecified project "
            "gene sets."
        ),
        "gene_sets": {
            row["gene_set"]: {
                "source_gene_count": int(row["source_gene_count"]),
                "mapped_gene_count": int(row["mapped_gene_count"]),
            }
            for row in rows
        },
    }
    return output, details


def _benjamini_hochberg(p_values: pd.Series) -> pd.Series:
    values = p_values.to_numpy(dtype=float)
    n = len(values)
    order = np.argsort(values)
    sorted_values = values[order]
    adjusted = sorted_values * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    output = np.empty(n, dtype=float)
    output[order] = np.clip(adjusted, 0, 1)
    return pd.Series(output, index=p_values.index)


def _plot_results(results: pd.DataFrame, output_path: Path) -> None:
    ordered = results.sort_values("normalized_enrichment_score")
    colors = np.where(
        ordered["bh_fdr_q_value"].lt(0.05), "#D55E00", "#7A8A99"
    )
    height = max(5.5, 0.48 * len(ordered))
    fig, ax = plt.subplots(figsize=(9, height), constrained_layout=True)
    ax.barh(
        ordered["program"],
        ordered["normalized_enrichment_score"],
        color=colors,
        alpha=0.9,
    )
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Normalized enrichment score (Detected-up direction is positive)")
    ax.set_title("Paired HOXB7 pseudobulk preranked GSEA")
    ax.grid(axis="x", alpha=0.2)
    for y, (_, row) in enumerate(ordered.iterrows()):
        ax.text(
            row["normalized_enrichment_score"],
            y,
            f"  q={row['bh_fdr_q_value']:.3g}",
            va="center",
            ha="left" if row["normalized_enrichment_score"] >= 0 else "right",
            fontsize=8,
        )
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_results_table(results: pd.DataFrame, output_path: Path) -> None:
    ordered = results.sort_values("bh_fdr_q_value").copy()
    table_rows = []
    for _, row in ordered.iterrows():
        table_rows.append(
            [
                row["program"],
                f"{int(row['mapped_gene_count'])}",
                f"{row['normalized_enrichment_score']:.2f}",
                f"{row['nominal_p_value']:.4g}",
                f"{row['bh_fdr_q_value']:.4g}",
                "Yes" if row["bh_fdr_q_value"] < 0.05 else "No",
            ]
        )

    fig, ax = plt.subplots(figsize=(13.33, 7.5))
    fig.patch.set_facecolor("white")
    ax.axis("off")
    ax.set_title(
        "HOXB7 detected vs undetected | Prespecified pathway enrichment",
        loc="left",
        fontsize=20,
        fontweight="bold",
        color="#17324D",
        pad=22,
    )
    table = ax.table(
        cellText=table_rows,
        colLabels=[
            "Pathway",
            "Genes",
            "NES",
            "Nominal p",
            "BH q",
            "q < 0.05",
        ],
        cellLoc="center",
        colLoc="center",
        colWidths=[0.35, 0.10, 0.11, 0.13, 0.13, 0.13],
        bbox=[0.02, 0.18, 0.96, 0.70],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(12)
    table.scale(1, 1.65)

    for (row_index, _), cell in table.get_celld().items():
        cell.set_edgecolor("#D6DEE5")
        if row_index == 0:
            cell.set_facecolor("#17324D")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        else:
            cell.set_facecolor("#F2F6F9" if row_index % 2 == 0 else "white")
            if row_index <= 5:
                cell.get_text().set_weight("bold")
            if row_index > 0 and table_rows[row_index - 1][-1] == "Yes":
                cell.set_facecolor("#E4F2EA")

    ax.text(
        0.02,
        0.105,
        "Positive NES: enriched toward HOXB7-Detected; negative NES: toward HOXB7-Undetected.",
        transform=ax.transAxes,
        fontsize=10,
        color="#35546F",
    )
    ax.text(
        0.02,
        0.055,
        "Exploratory preranked gene-set permutations (10,000 per pathway); does not preserve inter-gene correlation.",
        transform=ax.transAxes,
        fontsize=9,
        color="#5B6570",
    )
    ax.text(
        0.02,
        0.015,
        "Ranking: paired DE signed Wald statistic | BH correction across 10 prespecified pathways | 12 donor pairs",
        transform=ax.transAxes,
        fontsize=9,
        color="#5B6570",
    )
    fig.savefig(output_path, dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def run(
    results_path: Path,
    gene_set_path: Path,
    output_dir: Path,
    n_permutations: int = N_PERMUTATIONS,
    random_seed: int = RANDOM_SEED,
) -> dict[str, Any]:
    if n_permutations < 1:
        raise ValueError("Permutation count must be positive.")
    results = pd.read_csv(results_path)
    all_gene_sets = _read_gene_sets(gene_set_path)
    gene_sets = {name: all_gene_sets[name] for name in MODULE_LABELS}
    enrichment, method = _run_gsea(
        results,
        gene_sets,
        n_permutations=n_permutations,
        random_seed=random_seed,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = "wu_hoxb7_paired_pseudobulk_gsea"
    results_path_out = output_dir / f"{prefix}_results.csv"
    figure_path = output_dir / f"{prefix}_enrichment.png"
    table_path = output_dir / f"{prefix}_table.png"
    report_path = output_dir / f"{prefix}_report.json"
    enrichment.to_csv(results_path_out, index=False)
    _plot_results(enrichment, figure_path)
    _plot_results_table(enrichment, table_path)
    report: dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_de_results": results_path.name,
        "analysis_scope": (
            "Preranked enrichment of the 10 project-prespecified Hallmark and "
            "Reactome programs, using the existing paired HOXB7 pseudobulk DE "
            "results only. No thresholds, model, or gene-set selection was changed."
        ),
        "methods": method,
        "results_summary": {
            "nominal_p_below_0_05": int(
                enrichment["nominal_p_value"].lt(0.05).sum()
            ),
            "bh_fdr_below_0_05": int(enrichment["bh_fdr_q_value"].lt(0.05).sum()),
            "top_by_bh_fdr": enrichment.sort_values(
                ["bh_fdr_q_value", "nominal_p_value"]
            ).to_dict(orient="records"),
        },
        "outputs": {
            "results_csv": results_path_out.name,
            "enrichment_plot": figure_path.name,
            "presentation_table": table_path.name,
        },
        "interpretation_note": (
            "Enrichment tests gene-set-level concentration of the existing "
            "signed gene-level statistics; it does not create additional "
            "biological replicates or establish causality. Random gene-set "
            "permutations do not preserve inter-gene correlation, so pathway "
            "p-values are exploratory and should be confirmed with a "
            "correlation-aware gene-set method."
        ),
    }
    report_path.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"Preranked GSEA completed: {len(enrichment)} prespecified pathways; "
        f"{report['results_summary']['bh_fdr_below_0_05']} at BH q < 0.05."
    )
    print(
        enrichment[
            [
                "program",
                "mapped_gene_count",
                "enrichment_score",
                "normalized_enrichment_score",
                "nominal_p_value",
                "bh_fdr_q_value",
            ]
        ].sort_values("bh_fdr_q_value").to_string(index=False)
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=DEFAULT_OUTPUT_DIR / RESULTS_FILE)
    parser.add_argument("--gene-sets", type=Path, default=DEFAULT_GENE_SETS)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--permutations", type=int, default=N_PERMUTATIONS)
    parser.add_argument("--seed", type=int, default=RANDOM_SEED)
    args = parser.parse_args()
    run(
        args.results,
        args.gene_sets,
        args.output_dir,
        n_permutations=args.permutations,
        random_seed=args.seed,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
