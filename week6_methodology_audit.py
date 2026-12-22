"""Audit preranked GSEA and remove HOXB9 from its own hypoxia outcome."""

import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import zscore

from analyze_wu_hox_programs import DEFAULT_GENE_SETS, MODULE_LABELS, _read_gene_sets, _run_tests
from run_wu_hoxb7_paired_pseudobulk_gsea import _benjamini_hochberg, _run_gsea


SOURCE = Path(__file__).resolve().parent / "data" / "analysis" / "wu_hox_programs"
OUTPUT = SOURCE / "week6_methodology_audit"
HYPOXIA = "HALLMARK_HYPOXIA"
GSEA = "wu_hoxb7_paired_pseudobulk_gsea_"
DE = "wu_hoxb7_paired_pseudobulk_de_"


def audit_gsea() -> dict:
    de = pd.read_csv(SOURCE / f"{DE}results_all_genes.csv")
    original = pd.read_csv(SOURCE / f"{GSEA}results.csv").set_index("gene_set")
    report = json.loads((SOURCE / f"{GSEA}report.json").read_text(encoding="utf-8"))
    methods = report["methods"]
    gmt = _read_gene_sets(DEFAULT_GENE_SETS)
    sets = {name: gmt[name] for name in MODULE_LABELS}
    if list(sets) != methods["gene_set_names"]:
        raise ValueError("The current pathway panel differs from the original GSEA run.")
    nperm = methods["permutations_per_gene_set"]
    seed = methods["random_seed"]
    replay, _ = _run_gsea(de, sets, n_permutations=nperm, random_seed=seed)
    replay = replay.set_index("gene_set").loc[original.index]
    columns = [
        "mapped_gene_count", "enrichment_score", "normalized_enrichment_score",
        "nominal_p_value", "null_same_direction_count", "bh_fdr_q_value",
    ]
    np.testing.assert_allclose(replay[columns], original[columns], rtol=1e-12, atol=1e-14)
    if not replay["leading_edge_genes"].equals(original["leading_edge_genes"]):
        raise ValueError("The custom replay did not reproduce the saved leading edges.")

    # Recover the exact integer numerator from the reproduced legacy formula.
    numerator_float = replay["nominal_p_value"] * (nperm + 1)
    numerator = np.rint(numerator_float).astype(int)
    np.testing.assert_allclose(numerator_float, numerator, rtol=0, atol=1e-9)
    if (numerator.gt(replay["null_same_direction_count"] + 1)).any():
        raise ValueError("A tail count exceeds the number of same-sign draws.")
    corrected_p = numerator / (replay["null_same_direction_count"] + 1)
    comparison = original[["program", *columns]].rename(
        columns={
            "nominal_p_value": "original_p",
            "bh_fdr_q_value": "original_bh_q",
            "normalized_enrichment_score": "original_nes",
        }
    )
    comparison["null_tail_count"] = numerator - 1
    comparison["corrected_custom_p"] = corrected_p
    comparison["corrected_custom_bh_q"] = _benjamini_hochberg(corrected_p)
    comparison["corrected_custom_nes"] = replay["normalized_enrichment_score"]
    comparison.to_csv(OUTPUT / "gsea_custom_comparison.csv")

    ranked = de.loc[
        np.isfinite(de["stat"]) & de["pvalue"].between(0, 1), ["gene", "stat"]
    ].sort_values(["stat", "gene"], ascending=[False, True], kind="mergesort")
    if len(ranked) != methods["ranked_gene_count"] or not ranked["gene"].is_unique:
        raise ValueError("The reconstructed Wald ranking differs in size or uniqueness.")
    for name, members in sets.items():
        if len(set(ranked["gene"]).intersection(members)) != original.loc[name, "mapped_gene_count"]:
            raise ValueError(f"Mapped gene count differs for {name}.")
    ranked.to_csv(OUTPUT / "original_wald_ranking.tsv", index=False, sep="\t")
    return {
        "permutations": nperm,
        "seed": seed,
        "ranked_genes": len(ranked),
        "genes_in_exact_ties": int(ranked["stat"].duplicated(keep=False).sum()),
        "score_note": "NES and ES are unchanged by the denominator correction.",
    }


def correct_hypoxia() -> None:
    donor = pd.read_csv(SOURCE / "wu_hox_donor_pseudobulk.csv")
    scores = pd.read_csv(SOURCE / "wu_hox_donor_module_scores.csv")
    baseline = json.loads((SOURCE / "wu_hox_program_analysis.json").read_text(encoding="utf-8"))
    coverage = baseline["module_gene_coverage"]
    if not donor["donor_id"].equals(scores["donor_id"]) or not donor["donor_id"].is_unique:
        raise ValueError("Saved donor and module score rows do not align.")
    hypoxia = next(row for row in coverage if row["gene_set"] == HYPOXIA)
    members = hypoxia["mapped_genes"].split(";")
    if "HOXB9" not in members or "HOXB9" not in _read_gene_sets(DEFAULT_GENE_SETS)[HYPOXIA]:
        raise ValueError("HOXB9 is not present in the original hypoxia score inputs.")
    expression = donor["HOXB9_log2_CPM_plus_1"].to_numpy()
    if np.std(expression, ddof=1) <= 0:
        raise ValueError("HOXB9 must contribute a variable standardized gene score.")
    n = hypoxia["variable_mapped_gene_count"]
    adjusted_scores = scores.copy()
    # The original score is a mean of sample-standardized per-gene log2(CPM+1).
    adjusted_scores[HYPOXIA] = (n * scores[HYPOXIA] - zscore(expression, ddof=1)) / (n - 1)
    pd.DataFrame(
        {"donor_id": donor["donor_id"], "hoxb9_log2_cpm_plus_one": expression,
         "hypoxia_original": scores[HYPOXIA], "hypoxia_without_hoxb9": adjusted_scores[HYPOXIA]}
    ).to_csv(OUTPUT / "hoxb9_hypoxia_donor_scores.csv", index=False)

    original_replay = _run_tests(donor, scores, coverage)
    adjusted_coverage = [
        {**row, "mapped_gene_count": row["mapped_gene_count"] - 1,
         "variable_mapped_gene_count": row["variable_mapped_gene_count"] - 1}
        if row["gene_set"] == HYPOXIA else row for row in coverage
    ]
    adjusted = _run_tests(donor, adjusted_scores, adjusted_coverage)
    keys = ["hox_gene", "gene_set"]
    target = ("HOXB9", HYPOXIA)
    target_rows = []
    for suffix, replay, new, effect in zip(
        ("high_low", "continuous_association"), original_replay, adjusted,
        ("median_difference_high_minus_low_z", "spearman_rho"),
    ):
        saved = pd.read_csv(SOURCE / f"wu_hox_{suffix}_results.csv").set_index(keys)
        replay = replay.set_index(keys).loc[saved.index]
        new = new.set_index(keys)
        if len(saved) != 40 or not saved.index.is_unique:
            raise ValueError(f"Expected 40 unique tests for {suffix}.")
        check = [effect, "p_value", "bh_fdr_q_value"]
        np.testing.assert_allclose(saved[check], replay[check], rtol=1e-12, atol=1e-14)
        corrected = saved.copy()
        corrected.loc[target] = new.loc[target]
        corrected["bh_fdr_q_value"] = _benjamini_hochberg(corrected["p_value"])
        corrected.to_csv(OUTPUT / f"donor_level_{suffix}_corrected.csv")
        target_rows.append(
            {
                "analysis": suffix,
                "effect_metric": effect,
                "original_effect": saved.loc[target, effect],
                "corrected_effect": corrected.loc[target, effect],
                "original_p": saved.loc[target, "p_value"],
                "corrected_p": corrected.loc[target, "p_value"],
                "original_bh_q": saved.loc[target, "bh_fdr_q_value"],
                "corrected_bh_q": corrected.loc[target, "bh_fdr_q_value"],
                "original_variable_genes": n,
                "corrected_variable_genes": n - 1,
            }
        )
    pd.DataFrame(target_rows).to_csv(OUTPUT / "hoxb9_hypoxia_comparison.csv", index=False)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    sources = sorted(SOURCE / name for name in (
        f"{DE}results_all_genes.csv", f"{DE}raw_counts_filtered.csv", f"{DE}sample_metadata.csv",
        f"{GSEA}results.csv", f"{GSEA}report.json", "wu_hoxb7_paired_pseudobulk_camera_results.csv",
        "wu_hoxb7_paired_pseudobulk_camera_estimated_correlation_sensitivity.csv",
        "wu_hox_donor_pseudobulk.csv", "wu_hox_donor_module_scores.csv",
        "wu_hox_program_analysis.json", "wu_hox_high_low_results.csv",
        "wu_hox_continuous_association_results.csv",
    ))
    checksums = {}
    for path in [*sources, DEFAULT_GENE_SETS]:
        with path.open("rb") as handle:
            checksums[path.name] = hashlib.file_digest(handle, "sha256").hexdigest()
    gsea = audit_gsea()
    correct_hypoxia()
    result = {
        "source_sha256": checksums,
        "software": {"python": platform.python_version(),
                     **{p: version(p) for p in ("numpy", "pandas", "scipy", "pydeseq2")}},
        "gsea": gsea,
    }
    (OUTPUT / "python_provenance.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
