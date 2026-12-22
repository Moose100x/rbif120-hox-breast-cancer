"""Run donor-paired pseudobulk DE on HOXB7-matched malignant epithelial cells."""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hox_detectability import _load_wu


ROOT = Path(__file__).parent
DEFAULT_OUTPUT_DIR = ROOT / "data" / "analysis" / "wu_hox_programs"
MATCH_FILE = "wu_hoxb7_donor_state_matching_matched_cells.csv"
CALIPER_LOG2_UMI = 0.05
HOXB7 = "HOXB7"
MIN_COUNT = 10
MIN_SAMPLES = 3


def _build_pseudobulk(
    output_dir: Path,
    *,
    predictor: str = HOXB7,
    expected_donors: int = 12,
    pairs: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    if pairs is None:
        match_path = output_dir / MATCH_FILE
        if not match_path.is_file():
            raise FileNotFoundError(f"Annotation-stratified matches not found: {match_path}")
        pairs = pd.read_csv(match_path)
    selected = pairs.loc[
        np.isclose(pairs["caliper_log2_non_hoxb7_umis"], CALIPER_LOG2_UMI)
    ].copy()
    if selected.empty:
        raise RuntimeError(f"No matched pairs at caliper {CALIPER_LOG2_UMI}.")
    if selected["donor_id"].nunique() != expected_donors:
        raise RuntimeError(f"Expected matched pairs from all {expected_donors} eligible donors.")
    if not (selected["detected_cell_id"] != selected["undetected_cell_id"]).all():
        raise RuntimeError("A cell is paired to itself.")
    for arm in ("detected_cell_id", "undetected_cell_id"):
        if selected[arm].duplicated().any():
            raise RuntimeError(f"Cell reuse found within selected tolerance: {arm}.")
    if not selected["log2_non_hoxb7_umi_difference"].abs().le(
        CALIPER_LOG2_UMI + 1e-12
    ).all():
        raise RuntimeError("At least one pair violates the selected UMI caliper.")

    matrix, genes, metadata = _load_wu()
    if len(genes) != len(set(genes)):
        raise RuntimeError("Wu gene symbols are not unique.")
    if predictor not in genes:
        raise RuntimeError(f"{predictor} is absent from the Wu matrix.")
    if not metadata.index.is_unique:
        raise RuntimeError("Wu cell identifiers are not unique.")
    if not np.allclose(matrix.data, np.rint(matrix.data)):
        raise RuntimeError("Wu matrix contains non-integer counts.")
    gene_index = {gene: idx for idx, gene in enumerate(genes)}

    cell_ids = set(selected["detected_cell_id"].astype(str)) | set(
        selected["undetected_cell_id"].astype(str)
    )
    if not cell_ids.issubset(set(metadata.index.astype(str))):
        raise RuntimeError("Matched cell IDs are absent from Wu metadata.")
    if "subtype" not in selected:
        selected["subtype"] = metadata.loc[selected["detected_cell_id"], "subtype"].to_numpy()
    for cell_column in ("detected_cell_id", "undetected_cell_id"):
        cell_metadata = metadata.reindex(selected[cell_column].astype(str))
        if not cell_metadata["orig.ident"].astype(str).eq(
            selected["donor_id"].astype(str).to_numpy()
        ).all():
            raise RuntimeError(f"Donor mismatch for matched cells in {cell_column}.")
        if not cell_metadata["celltype_subset"].astype(str).eq(
            selected["epithelial_state"].astype(str).to_numpy()
        ).all():
            raise RuntimeError(f"Epithelial-state mismatch for matched cells in {cell_column}.")
        if not cell_metadata["subtype"].astype(str).eq(
            selected["subtype"].astype(str).to_numpy()
        ).all():
            raise RuntimeError(f"Subtype mismatch for matched cells in {cell_column}.")
        if not cell_metadata["celltype_major"].astype(str).eq(
            "Cancer Epithelial"
        ).all():
            raise RuntimeError(f"Non-malignant epithelial cell in {cell_column}.")

    for cell_column, should_be_detected in (
        ("detected_cell_id", True),
        ("undetected_cell_id", False),
    ):
        positions = metadata.index.get_indexer(selected[cell_column].astype(str))
        predictor_counts = np.asarray(
            matrix[gene_index[predictor], positions].toarray()
        ).ravel()
        if not np.equal(predictor_counts > 0, should_be_detected).all():
            raise RuntimeError(
                f"{predictor} expression does not match the group label for {cell_column}."
            )

    samples: list[dict[str, object]] = []
    count_columns: list[np.ndarray] = []
    state_balance_rows: list[dict[str, object]] = []
    for donor_id in sorted(selected["donor_id"].astype(str).unique()):
        donor_pairs = selected.loc[selected["donor_id"].astype(str).eq(donor_id)]
        for state, group in donor_pairs.groupby("epithelial_state", sort=True):
            state_balance_rows.append(
                {
                    "donor_id": donor_id,
                    "epithelial_state": str(state),
                    "detected_cells": int(len(group)),
                    "undetected_cells": int(len(group)),
                }
            )
        for status, cell_column in (
            ("Detected", "detected_cell_id"),
            ("Undetected", "undetected_cell_id"),
        ):
            ids = donor_pairs[cell_column].astype(str).tolist()
            positions = metadata.index.get_indexer(ids)
            if np.any(positions < 0):
                raise RuntimeError(f"Could not align matched cells for donor {donor_id}.")
            summed = matrix[:, positions].sum(axis=1)
            counts = np.asarray(summed).ravel().astype(np.int64)
            if np.any(counts < 0):
                raise RuntimeError(f"Negative pseudobulk counts for donor {donor_id}.")
            count_columns.append(counts)
            samples.append(
                {
                    "sample_id": f"{donor_id}_{status.lower()}",
                    "donor": donor_id,
                    "status": status,
                    "subtype": str(donor_pairs["subtype"].iloc[0]),
                    "matched_cell_count": len(ids),
                    "matched_state_strata": donor_pairs["epithelial_state"].nunique(),
                    "library_umis": int(counts.sum()),
                }
            )

    counts_by_sample = pd.DataFrame(
        np.vstack(count_columns),
        index=[row["sample_id"] for row in samples],
        columns=genes,
        dtype=np.int64,
    )
    sample_metadata = pd.DataFrame(samples).set_index("sample_id")
    expected_order = sample_metadata.index.tolist()
    if counts_by_sample.index.tolist() != expected_order:
        raise RuntimeError("Pseudobulk count and sample metadata order differs.")
    if not (
        sample_metadata.groupby("donor")["status"].nunique().eq(2).all()
    ):
        raise RuntimeError("Every donor must have a detected/undetected sample pair.")
    wide_cells = sample_metadata.pivot(
        index="donor", columns="status", values="matched_cell_count"
    )
    if not wide_cells["Detected"].eq(wide_cells["Undetected"]).all():
        raise RuntimeError("Matched pseudobulk samples differ in cell counts within donor.")
    state_frame = pd.DataFrame(state_balance_rows)
    if not state_frame["detected_cells"].eq(state_frame["undetected_cells"]).all():
        raise RuntimeError("Matched donor-state cell totals differ between arms.")
    # The predictor's raw count defines the detected/undetected groups.
    counts_by_sample = counts_by_sample.drop(columns=[predictor])
    keep = counts_by_sample.ge(MIN_COUNT).sum(axis=0).ge(MIN_SAMPLES)
    filtered_counts = counts_by_sample.loc[:, keep].copy()
    if filtered_counts.empty:
        raise RuntimeError("No genes passed the prespecified count filter.")
    if not np.issubdtype(filtered_counts.to_numpy().dtype, np.integer):
        raise RuntimeError("PyDESeq2 input contains non-integer counts.")

    details = {
        f"selected_caliper_log2_non_{predictor.lower()}_umis": CALIPER_LOG2_UMI,
        "matched_pair_count": int(len(selected)),
        "donor_count": int(sample_metadata["donor"].nunique()),
        "sample_count": int(len(sample_metadata)),
        "matched_cells_per_donor": {
            str(k): int(v)
            for k, v in wide_cells["Detected"].to_dict().items()
        },
        f"input_gene_count_excluding_{predictor}": int(counts_by_sample.shape[1]),
        "filtered_gene_count": int(filtered_counts.shape[1]),
        "count_filter": f">={MIN_COUNT} counts in >={MIN_SAMPLES} pseudobulk samples",
        "epithelial_state_strata_per_donor": {
            str(k): int(v)
            for k, v in sample_metadata.groupby("donor")[
                "matched_state_strata"
            ].first().to_dict().items()
        },
    }
    return filtered_counts, sample_metadata, {
        "analysis": details,
        "unfiltered_counts": counts_by_sample,
        "state_balance": state_frame,
    }


def _run_deseq2(
    counts: pd.DataFrame, metadata: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, Any], pd.DataFrame]:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    design_metadata = metadata[["donor", "status"]].copy()
    design_metadata["donor"] = pd.Categorical(
        design_metadata["donor"],
        categories=sorted(design_metadata["donor"].astype(str).unique()),
    )
    design_metadata["status"] = pd.Categorical(
        design_metadata["status"], categories=["Undetected", "Detected"]
    )
    dds = DeseqDataSet(
        counts=counts,
        metadata=design_metadata,
        design="~ donor + status",
        fit_type="parametric",
        size_factors_fit_type="poscounts",
        refit_cooks=True,
        n_cpus=1,
        quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(
        dds,
        contrast=["status", "Detected", "Undetected"],
        alpha=0.05,
        cooks_filter=True,
        independent_filter=True,
        n_cpus=1,
        quiet=True,
    )
    stats.summary()
    results = stats.results_df.copy()
    results.index.name = "gene"
    results = results.reset_index()
    size_factors = dds.obs["size_factors"]
    if not np.isfinite(size_factors.to_numpy()).all() or not size_factors.gt(0).all():
        raise RuntimeError("PyDESeq2 produced missing or non-positive size factors.")
    converged = dds.var["_LFC_converged"].dropna().astype(bool)
    if converged.empty:
        raise RuntimeError("PyDESeq2 did not report LFC convergence status.")
    diagnostics = metadata[["donor", "status", "matched_cell_count", "library_umis"]].copy()
    diagnostics["size_factor"] = size_factors.reindex(diagnostics.index)
    if diagnostics["size_factor"].isna().any():
        raise RuntimeError("Could not align PyDESeq2 size factors to sample metadata.")
    model_columns = list(dds.obsm["design_matrix"].columns)
    contrast_vector = np.asarray(stats.contrast_vector, dtype=float)
    if contrast_vector.shape != (len(model_columns),):
        raise RuntimeError("PyDESeq2 contrast vector does not match the design matrix.")
    report = {
        "software": {"pydeseq2": version("pydeseq2")},
        "design": "~ donor + status",
        "contrast": "Detected versus Undetected",
        "normalization": "PyDESeq2 median-of-ratios poscounts size factors",
        "multiple_testing": (
            "Benjamini-Hochberg adjustment with independent filtering as "
            "implemented by PyDESeq2; Cook's filtering enabled."
        ),
        "effect_size": "PyDESeq2 log2 fold change, Detected / Undetected",
        "design_matrix_columns": model_columns,
        "contrast_vector": {
            column: float(value)
            for column, value in zip(model_columns, contrast_vector)
        },
        "diagnostics": {
            "size_factors_all_finite_positive": True,
            "size_factor_min": float(size_factors.min()),
            "size_factor_max": float(size_factors.max()),
            "lfc_converged_gene_count": int(converged.sum()),
            "lfc_nonconverged_gene_count": int((~converged).sum()),
            "cook_replaced_gene_count": int(dds.var["replaced"].sum()),
            "cook_filtered_test_pvalue_count": int(stats.p_values.isna().sum()),
            "result_pvalue_na_count": int(results["pvalue"].isna().sum()),
            "result_padj_na_count": int(results["padj"].isna().sum()),
        },
    }
    return results, report, diagnostics


def _plot_results(results: pd.DataFrame, output_dir: Path) -> None:
    if not {"log2FoldChange", "padj", "baseMean"}.issubset(results.columns):
        raise RuntimeError(
            f"Unexpected PyDESeq2 result columns: {list(results.columns)}"
        )
    plot = results.loc[
        results["log2FoldChange"].notna()
        & results["padj"].notna()
        & (results["padj"] > 0)
    ].copy()
    plot["neg_log10_fdr"] = -np.log10(plot["padj"].clip(lower=1e-300))
    significant = plot["padj"] < 0.05

    fig, ax = plt.subplots(figsize=(8, 6), constrained_layout=True)
    ax.scatter(
        plot.loc[~significant, "log2FoldChange"],
        plot.loc[~significant, "neg_log10_fdr"],
        s=9,
        color="#9AA5B1",
        alpha=0.65,
        label="FDR ≥ 0.05",
    )
    ax.scatter(
        plot.loc[significant, "log2FoldChange"],
        plot.loc[significant, "neg_log10_fdr"],
        s=13,
        color="#D55E00",
        alpha=0.8,
        label="FDR < 0.05",
    )
    ax.axhline(-np.log10(0.05), color="black", linewidth=1, linestyle="--")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("log₂ fold change (HOXB7 detected / undetected)")
    ax.set_ylabel("−log₁₀ adjusted p-value")
    ax.set_title("Paired pseudobulk DE | 12 donors | HOXB7 excluded")
    ax.legend(frameon=False)
    ax.grid(alpha=0.15)
    fig.savefig(
        output_dir / "wu_hoxb7_paired_pseudobulk_de_volcano.png",
        dpi=220,
        bbox_inches="tight",
    )
    plt.close(fig)

    ranked = (
        results.loc[results["pvalue"].notna()]
        .sort_values("pvalue")
        .head(20)
        .sort_values("log2FoldChange")
    )
    if not ranked.empty:
        fig, ax = plt.subplots(figsize=(8, max(4.5, 0.28 * len(ranked))), constrained_layout=True)
        colors = np.where(ranked["log2FoldChange"] > 0, "#0072B2", "#D55E00")
        ax.barh(ranked["gene"], ranked["log2FoldChange"], color=colors, alpha=0.85)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlabel("log₂ fold change (Detected / Undetected)")
        n_significant = int(results["padj"].lt(0.05).sum())
        ax.set_title(
            "Top nominal associations"
            if n_significant
            else "Top nominal associations; no genes at FDR < 0.05"
        )
        ax.grid(axis="x", alpha=0.2)
        fig.savefig(
            output_dir / "wu_hoxb7_paired_pseudobulk_de_top_genes.png",
            dpi=220,
            bbox_inches="tight",
        )
        plt.close(fig)


def _run(output_dir: Path) -> None:
    counts, metadata, built = _build_pseudobulk(output_dir)
    results, model_report, diagnostics = _run_deseq2(counts, metadata)
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = "wu_hoxb7_paired_pseudobulk_de"
    built["unfiltered_counts"].to_csv(
        output_dir / f"{prefix}_raw_counts_all_genes.csv"
    )
    counts.to_csv(output_dir / f"{prefix}_raw_counts_filtered.csv")
    metadata.to_csv(output_dir / f"{prefix}_sample_metadata.csv")
    diagnostics.to_csv(output_dir / f"{prefix}_model_diagnostics.csv")
    built["state_balance"].to_csv(
        output_dir / f"{prefix}_donor_state_cell_counts.csv", index=False
    )
    results.to_csv(output_dir / f"{prefix}_results_all_genes.csv", index=False)
    results.loc[results["padj"].lt(0.05)].sort_values("padj").to_csv(
        output_dir / f"{prefix}_results_fdr05.csv", index=False
    )
    _plot_results(results, output_dir)

    n_tested = int(results["pvalue"].notna().sum())
    n_fdr = int(results["padj"].lt(0.05).sum())
    top = (
        results.loc[results["padj"].notna()]
        .sort_values("pvalue")
        .head(20)
        .to_dict(orient="records")
    )
    report: dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": (
            "Paired pseudobulk differential-expression analysis of HOXB7-detected "
            "versus undetected malignant epithelial cells, restricted to "
            "one-to-one matches within donor and epithelial state at the "
            "0.05 log2 non-HOXB7 UMI caliper. HOXB7 itself is excluded because "
            "it defines the groups. Matched cell pairs are aggregated by donor "
            "and status; cells are not treated as replicates."
        ),
        "input": built["analysis"],
        "model": model_report,
        "tested_gene_count": n_tested,
        "genes_fdr_below_0_05": n_fdr,
        "top_nominal_results_with_adjusted_p_values": top,
        "outputs": {
            "all_gene_results": f"{prefix}_results_all_genes.csv",
            "fdr_0_05_results": f"{prefix}_results_fdr05.csv",
            "raw_counts": f"{prefix}_raw_counts_filtered.csv",
            "sample_metadata": f"{prefix}_sample_metadata.csv",
            "model_diagnostics": f"{prefix}_model_diagnostics.csv",
            "donor_state_cell_counts": f"{prefix}_donor_state_cell_counts.csv",
            "volcano_plot": "wu_hoxb7_paired_pseudobulk_de_volcano.png",
            "top_gene_plot": "wu_hoxb7_paired_pseudobulk_de_top_genes.png",
        },
        "limitations": [
            "Exploratory paired analysis with 12 donor biological replicates.",
            "Association with HOXB7 detection is not a causal effect.",
            "The strict matched-cell subset retains a minority of undetected cells.",
            "Subtype is nested within donor and therefore is not separately "
            "estimated in the donor-blocked model.",
        ],
    }
    (output_dir / f"{prefix}_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Paired pseudobulk DE completed: {n_tested} genes tested; "
        f"{n_fdr} genes at BH-adjusted p < 0.05."
    )
    print("Design: ~ donor + status; contrast Detected vs Undetected.")
    print("HOXB7 excluded from DE. Biological replicates: 12 donors.")
    top_frame = pd.DataFrame(top)
    if not top_frame.empty:
        print(
            top_frame[
                ["gene", "log2FoldChange", "pvalue", "padj", "baseMean"]
            ].to_string(index=False)
        )
    print("Model diagnostics:", json.dumps(model_report["diagnostics"], sort_keys=True))
    print(f"Outputs written to: {output_dir}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    _run(args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
