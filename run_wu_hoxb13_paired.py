"""Run the exploratory Wu HOXB13 paired DE and corrected preranked GSEA."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np
import pandas as pd

from analyze_wu_hox_programs import DEFAULT_GENE_SETS, MODULE_LABELS, _read_gene_sets
from run_wu_hoxb7_paired_pseudobulk_de import (
    CALIPER_LOG2_UMI,
    _build_pseudobulk,
    _run_deseq2,
)
from run_wu_hoxb7_paired_pseudobulk_gsea import (
    N_PERMUTATIONS,
    _benjamini_hochberg,
    _run_gsea,
)


ROOT = Path(__file__).resolve().parent
COMPARISON = ROOT / "data" / "analysis" / "four_gene_epithelial_comparison"
MATCHES = COMPARISON / "matching_feasibility" / "matched_cell_pairs.csv"
OUTPUT = COMPARISON / "hoxb13_paired_exploratory"
GMT_SHA256 = "a9fde982cb98bf07b99b8e658c299a833283d0da55b5bbd5fee9b18d445cac83"


def main():
    if sha256(DEFAULT_GENE_SETS.read_bytes()).hexdigest() != GMT_SHA256:
        raise ValueError("The gene-set file differs from the audited HOXB7 analysis.")
    pairs = pd.read_csv(MATCHES)
    pairs = pairs.loc[pairs["gene"].eq("HOXB13")].rename(columns={
        "log2_non_predictor_umi_difference": "log2_non_hoxb7_umi_difference",
    }).assign(caliper_log2_non_hoxb7_umis=CALIPER_LOG2_UMI)
    if len(pairs) != 1731 or pairs["donor_id"].nunique() != 9:
        raise ValueError("Expected the saved 1,731 HOXB13 pairs from nine donors.")
    counts, metadata, inputs = _build_pseudobulk(
        OUTPUT, predictor="HOXB13", expected_donors=9, pairs=pairs
    )
    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts.to_csv(OUTPUT / "raw_counts_filtered.csv")
    metadata.to_csv(OUTPUT / "sample_metadata.csv")
    inputs["state_balance"].to_csv(OUTPUT / "donor_state_cell_counts.csv", index=False)
    results, model, diagnostics = _run_deseq2(counts, metadata)
    results.to_csv(OUTPUT / "de_results.csv", index=False)
    diagnostics.to_csv(OUTPUT / "de_model_diagnostics.csv")
    ranked = results.loc[
        np.isfinite(results["stat"]) & results["pvalue"].between(0, 1), ["gene", "stat"]
    ].sort_values(["stat", "gene"], ascending=[False, True])
    ranked.to_csv(OUTPUT / "wald_ranking.tsv", sep="\t", index=False)

    all_sets = _read_gene_sets(DEFAULT_GENE_SETS)
    enrichment, methods = _run_gsea(results, {name: all_sets[name] for name in MODULE_LABELS})
    # Recover the same-direction tail numerator from the legacy calculation,
    # then apply the corrected denominator used in the Week 6 audit.
    numerator = enrichment["nominal_p_value"] * (N_PERMUTATIONS + 1)
    denominator = enrichment["null_same_direction_count"] + 1
    if not np.allclose(numerator, np.rint(numerator)) or np.rint(numerator).gt(denominator).any():
        raise ValueError("The GSEA tail counts could not be recovered.")
    enrichment["nominal_p_value"] = np.rint(numerator) / denominator
    enrichment["bh_fdr_q_value"] = _benjamini_hochberg(enrichment["nominal_p_value"])
    enrichment.to_csv(OUTPUT / "gsea_corrected.csv", index=False)
    methods["rank_metric"] = "Signed PyDESeq2 Wald statistic, Detected versus Undetected."
    methods["nominal_p_value"] = "(same-direction tail count + 1) / (same-direction null count + 1)"
    report = {
        "scope": "Exploratory paired analysis of HOXB13 detection in Wu malignant epithelium.",
        "match_file_sha256": sha256(MATCHES.read_bytes()).hexdigest(),
        "gene_set_file_sha256": GMT_SHA256,
        "pseudobulk": inputs["analysis"],
        "de": model,
        "genes_with_p_value": int(results["pvalue"].notna().sum()),
        "genes_with_bh_q": int(results["padj"].notna().sum()),
        "genes_bh_q_lt_0_05": int(results["padj"].lt(.05).sum()),
        "gsea": methods,
    }
    (OUTPUT / "python_provenance.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{report['genes_with_p_value']:,} DE genes tested, {report['genes_bh_q_lt_0_05']} at BH q < 0.05.")
    print(enrichment[["program", "normalized_enrichment_score", "bh_fdr_q_value"]].to_string(index=False))


if __name__ == "__main__":
    main()
