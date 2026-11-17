"""Compare HOX detectability before and after the Reed QC exclusion mask."""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).parent
QC_DIR = ROOT / "data" / "qc"
DEFAULT_BASELINE_CSV = QC_DIR / "hox_donor_detectability.csv"
DEFAULT_FILTERED_CSV = QC_DIR / "hox_donor_detectability_reed_qc_excluded.csv"
DEFAULT_BASELINE_JSON = QC_DIR / "hox_donor_detectability.json"
DEFAULT_FILTERED_JSON = QC_DIR / "hox_donor_detectability_reed_qc_excluded.json"
DEFAULT_MASK = QC_DIR / "reed_qc_exclusion_mask.csv"
DEFAULT_OUTPUT_CSV = QC_DIR / "hox_donor_detectability_qc_sensitivity.csv"
DEFAULT_POPULATION_CSV = QC_DIR / "reed_qc_population_before_after.csv"
DEFAULT_OUTPUT_JSON = QC_DIR / "hox_qc_sensitivity.json"
KEYS = ["dataset", "candidate_lineage", "population", "analysis_role", "gene"]
METRICS = [
    "cell_count",
    "donors_with_cells",
    "positive_cells",
    "percent_cells_positive",
    "donors_with_any_positive_cell",
    "donors_with_at_least_10_positive_cells",
    "donor_coverage_percent_any",
    "donor_coverage_percent_10_cells",
]


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Summary JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def compare(
    baseline_csv: Path,
    filtered_csv: Path,
    baseline_json: Path,
    filtered_json: Path,
    mask_path: Path,
    output_csv: Path,
    population_csv: Path,
    output_json: Path,
) -> None:
    baseline = pd.read_csv(baseline_csv)
    filtered = pd.read_csv(filtered_csv)
    required = set(KEYS + METRICS)
    for label, frame in (("baseline", baseline), ("filtered", filtered)):
        missing = sorted(required - set(frame.columns))
        if missing:
            raise RuntimeError(f"{label} CSV is missing columns: {missing}")

    before = baseline[KEYS + METRICS].rename(
        columns={column: f"{column}_before" for column in METRICS}
    )
    after = filtered[KEYS + METRICS].rename(
        columns={column: f"{column}_after" for column in METRICS}
    )
    paired = before.merge(after, on=KEYS, how="outer", validate="one_to_one")
    if paired.isna().any().any():
        raise RuntimeError("Baseline and filtered detectability rows do not match")
    for metric in METRICS:
        paired[f"{metric}_delta"] = (
            paired[f"{metric}_after"] - paired[f"{metric}_before"]
        )

    wu = paired.loc[paired["dataset"].eq("Wu")]
    if any((wu[f"{metric}_delta"] != 0).any() for metric in METRICS):
        raise RuntimeError("Reed-only QC mask unexpectedly changed Wu results")

    reed = paired.loc[paired["dataset"].eq("Reed")].copy()
    population_summary = (
        reed.groupby(
            ["candidate_lineage", "population", "analysis_role"], as_index=False
        )
        .agg(
            cell_count_before=("cell_count_before", "first"),
            cell_count_after=("cell_count_after", "first"),
            donors_before=("donors_with_cells_before", "first"),
            donors_after=("donors_with_cells_after", "first"),
        )
        .sort_values(["candidate_lineage", "population"])
    )
    population_summary["cells_excluded"] = (
        population_summary["cell_count_before"]
        - population_summary["cell_count_after"]
    )
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    paired.to_csv(output_csv, index=False)
    population_csv.parent.mkdir(parents=True, exist_ok=True)
    population_summary.to_csv(population_csv, index=False)

    baseline_summary = _read_json(baseline_json)
    filtered_summary = _read_json(filtered_json)
    if not mask_path.is_file():
        raise FileNotFoundError(f"QC exclusion mask not found: {mask_path}")
    mask = pd.read_csv(mask_path)
    required_mask = {"cell_id", "condition", "failed_umi_cutoff", "failed_mito_cutoff"}
    missing_mask = sorted(required_mask - set(mask.columns))
    if missing_mask:
        raise RuntimeError(f"QC exclusion mask is missing columns: {missing_mask}")
    reference_mask = mask["condition"].eq("reduction_mammoplasty")

    changed_any = int(
        (
            reed["donors_with_any_positive_cell_delta"] != 0
        ).sum()
    )
    changed_ten = int(
        (
            reed["donors_with_at_least_10_positive_cells_delta"] != 0
        ).sum()
    )
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": (
            "Descriptive sensitivity comparison of Reed raw-count HOX detectability "
            "with and without the published >=600-UMI QC exclusion mask. The source "
            "H5AD is unchanged; this is not differential-expression testing."
        ),
        "inputs": {
            "baseline_csv": baseline_csv.name,
            "filtered_csv": filtered_csv.name,
            "qc_mask": mask_path.name,
        },
        "reed_reference": {
            "cells_before": int(
                baseline_summary["reed"]["reference_cells"]
            ),
            "cells_excluded_by_mask": int(reference_mask.sum()),
            "cells_after": int(filtered_summary["reed"]["reference_cells"]),
            "donors_before": int(
                baseline_summary["reed"]["reference_donors"]
            ),
            "donors_after": int(
                filtered_summary["reed"]["reference_donors"]
            ),
            "affected_population_counts_csv": population_csv.name,
        },
        "detectability_sensitivity": {
            "reed_population_gene_rows_compared": int(len(reed)),
            "rows_with_changed_positive_cell_counts": int(
                reed["positive_cells_delta"].ne(0).sum()
            ),
            "maximum_absolute_change_in_positive_cells": int(
                reed["positive_cells_delta"].abs().max()
            ),
            "rows_with_changed_donor_detection_at_1_positive_cell": changed_any,
            "rows_with_changed_donor_detection_at_10_positive_cells": changed_ten,
        },
        "outputs": {
            "comparison_csv": output_csv.name,
            "population_before_after_csv": population_csv.name,
        },
        "interpretation_note": (
            "Differences, if any, reflect removing the cells flagged by the "
            "published raw-count threshold from the Reed reduction-mammoplasty "
            "reference. They are a sensitivity result, not evidence that the "
            "original annotation or biological conclusions are incorrect."
        ),
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"HOX sensitivity comparison written to: {output_csv}")
    print(f"Population before/after summary written to: {population_csv}")
    print(f"Sensitivity metadata written to: {output_json}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-csv", type=Path, default=DEFAULT_BASELINE_CSV)
    parser.add_argument("--filtered-csv", type=Path, default=DEFAULT_FILTERED_CSV)
    parser.add_argument("--baseline-json", type=Path, default=DEFAULT_BASELINE_JSON)
    parser.add_argument("--filtered-json", type=Path, default=DEFAULT_FILTERED_JSON)
    parser.add_argument("--mask", type=Path, default=DEFAULT_MASK)
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV)
    parser.add_argument(
        "--population-csv", type=Path, default=DEFAULT_POPULATION_CSV
    )
    parser.add_argument("--output-json", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()
    compare(
        args.baseline_csv,
        args.filtered_csv,
        args.baseline_json,
        args.filtered_json,
        args.mask,
        args.output_csv,
        args.population_csv,
        args.output_json,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
