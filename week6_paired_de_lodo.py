"""Refit the original paired DE model after removing each donor in turn."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

from run_wu_hoxb7_paired_pseudobulk_de import _run_deseq2


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "data" / "analysis" / "wu_hox_programs"
OUTPUT = SOURCE / "week6_methodology_audit"
PREFIX = "wu_hoxb7_paired_pseudobulk_de_"


def fit_omission(donor, counts, metadata, baseline_stats):
    keep = metadata["donor"].ne(donor)
    subset = counts.loc[keep]
    # An all-zero column has no estimable coefficient in the remaining donors.
    eligible = subset.columns[subset.sum(axis=0).gt(0)]
    fit, report, _ = _run_deseq2(subset.loc[:, eligible], metadata.loc[keep])
    fit["omitted_donor"] = donor
    aligned = fit.set_index("gene").join(baseline_stats)
    valid_stats = np.isfinite(aligned["stat"]) & np.isfinite(aligned["stat_full"])
    wald = aligned.loc[valid_stats, ["stat", "stat_full"]]
    row = {
        "omitted_donor": donor,
        "donor_pairs": int(keep.sum() // 2),
        "genes_all_zero_after_omission": int(counts.shape[1] - len(eligible)),
        "genes_fitted": len(fit),
        "genes_with_adjusted_p": int(fit["padj"].notna().sum()),
        "genes_fdr_lt_0_05": int(fit["padj"].lt(0.05).sum()),
        "minimum_adjusted_p": fit["padj"].min(),
        "wald_spearman_vs_full": wald["stat"].corr(wald["stat_full"], method="spearman"),
        "wald_sign_agreement": float((np.sign(wald["stat"]) == np.sign(wald["stat_full"])).mean()),
        "nonconverged_lfc_genes": report["diagnostics"]["lfc_nonconverged_gene_count"],
        "pydeseq2": report["software"]["pydeseq2"],
    }
    print(f"Finished omission of {donor}", flush=True)
    return row, fit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    counts = pd.read_csv(SOURCE / f"{PREFIX}raw_counts_filtered.csv", index_col=0)
    metadata = pd.read_csv(SOURCE / f"{PREFIX}sample_metadata.csv", index_col=0)
    baseline = pd.read_csv(SOURCE / f"{PREFIX}results_all_genes.csv", index_col="gene")
    if (
        not counts.index.equals(metadata.index)
        or counts.shape != (24, 13748)
        or not counts.columns.is_unique
        or set(counts.columns) != set(baseline.index)
        or not pd.crosstab(metadata["donor"], metadata["status"]).eq(1).all().all()
    ):
        raise ValueError("Saved counts, DE genes, or donor pairs do not align.")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    donors = sorted(metadata["donor"].unique())
    fit = partial(
        fit_omission, counts=counts, metadata=metadata,
        baseline_stats=baseline["stat"].rename("stat_full"),
    )
    if args.workers == 1:
        results = list(map(fit, donors))
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(donors))) as pool:
            results = list(pool.map(fit, donors))
    rows, all_fits = zip(*results)
    pd.DataFrame(rows).to_csv(OUTPUT / "paired_de_leave_one_donor_out_summary.csv", index=False)
    pd.concat(all_fits, ignore_index=True).to_csv(
        OUTPUT / "paired_de_leave_one_donor_out_genes.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    main()
