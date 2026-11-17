"""Screen Reed's reduction-mammoplasty donors as a candidate reference group."""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from typing import Any

import anndata as ad


ROOT = Path(__file__).parent
DEFAULT_REED_FILE = ROOT / "HBCA_Global.h5ad"
DEFAULT_OUTPUT = ROOT / "data" / "qc" / "reed_reference_screen.json"
REFERENCE_CONDITION = "reduction_mammoplasty"
EXPECTED_DONOR_COUNT = 22

WU_TO_REED_CELL_TYPE_CANDIDATES = {
    "epithelial": {
        "wu": ["Cancer Epithelial", "Normal Epithelial"],
        "reed": [
            "luminal adaptive secretory precursor cell of mammary gland",
            "luminal hormone-sensing cell of mammary gland",
            "basal-myoepithelial cell of mammary gland",
            "luminal epithelial cell of mammary gland",
            "mammary gland epithelial cell",
        ],
        "caveat": (
            "Broad lineage correspondence only; tumor and homeostatic epithelial "
            "states are not one-to-one cell-state matches."
        ),
    },
    "fibroblast_stromal": {
        "wu": ["CAFs"],
        "reed": ["fibroblast of mammary gland"],
        "caveat": (
            "Related lineages, but cancer-associated fibroblasts and homeostatic "
            "fibroblasts are biologically distinct contexts."
        ),
    },
    "vascular_endothelial": {
        "wu": ["Endothelial"],
        "reed": ["blood vessel endothelial cell"],
        "caveat": (
            "Broad vascular endothelial match; inspect subtype annotations before "
            "aggregating."
        ),
    },
    "lymphatic_endothelial": {
        "wu": ["Endothelial"],
        "reed": ["endothelial cell of lymphatic vessel"],
        "caveat": "Keep lymphatic endothelium separate when possible.",
    },
    "mural_perivascular": {
        "wu": ["PVL"],
        "reed": ["perivascular cell", "mural cell"],
        "caveat": "Keep perivascular and mural labels separate initially.",
    },
    "immune_exploratory": {
        "wu": ["T-cells", "B-cells", "Myeloid", "Plasmablasts"],
        "reed": [
            "CD4-positive helper T cell",
            "CD8-positive, alpha-beta memory T cell",
            "Tc1 cell",
            "macrophage",
            "dendritic cell",
            "naive B cell",
            "class switched memory B cell",
            "unswitched memory B cell",
            "plasma cell",
            "natural killer cell",
            "mature NK T cell",
            "innate lymphoid cell",
            "leukocyte",
        ],
        "caveat": "Exploratory; harmonize finer immune lineages rather than broad pooling.",
    },
}


def _value_counts(values: Any) -> dict[str, int]:
    counts = values.value_counts(dropna=False)
    return {
        str(key): int(value)
        for key, value in sorted(counts.items(), key=lambda item: str(item[0]))
    }


def _quantiles(values: Any) -> dict[str, float | int]:
    numeric = values.astype(float)
    quantiles = numeric.quantile([0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1])
    return {
        "n": int(numeric.count()),
        "min": float(quantiles.loc[0.0]),
        "p01": float(quantiles.loc[0.01]),
        "p05": float(quantiles.loc[0.05]),
        "p25": float(quantiles.loc[0.25]),
        "median": float(quantiles.loc[0.5]),
        "p75": float(quantiles.loc[0.75]),
        "p95": float(quantiles.loc[0.95]),
        "p99": float(quantiles.loc[0.99]),
        "max": float(quantiles.loc[1.0]),
    }


def screen_reference(reed_path: Path) -> dict[str, Any]:
    if not reed_path.is_file():
        raise FileNotFoundError(f"Reed H5AD not found: {reed_path}")

    adata = ad.read_h5ad(reed_path, backed="r")
    try:
        required = {
            "condition",
            "donor_id",
            "risk_status",
            "brca_status",
            "sample_type_coarse",
            "cell_type",
            "donor_age",
            "parity",
            "n_counts",
            "n_genes",
            "percent_mito",
        }
        missing = sorted(required - set(adata.obs.columns))
        if missing:
            raise RuntimeError(f"Reed obs is missing required fields: {missing}")

        obs = adata.obs
        selected = obs["condition"].astype(str).eq(REFERENCE_CONDITION)
        reference = obs.loc[selected]
        donor_counts = reference.groupby("donor_id", observed=True).size().sort_index()
        donor_cell_type = reference.groupby(
            ["donor_id", "cell_type"], observed=True
        ).size()
        donor_coverage = donor_cell_type.groupby(level="cell_type").size()
        cell_type_counts = reference["cell_type"].value_counts()
        donor_cell_summary = []
        for donor_id, cells in donor_counts.items():
            donor_rows = reference.loc[reference["donor_id"].eq(donor_id)]
            donor_cell_summary.append(
                {
                    "donor_id": str(donor_id),
                    "cell_count": int(cells),
                    "age": float(donor_rows["donor_age"].iloc[0]),
                    "parity": str(donor_rows["parity"].iloc[0]),
                    "risk_status": str(donor_rows["risk_status"].iloc[0]),
                    "brca_status": str(donor_rows["brca_status"].iloc[0]),
                    "sample_type_coarse": _value_counts(
                        donor_rows["sample_type_coarse"]
                    ),
                }
            )

        metadata_columns = [
            "donor_id",
            "donor_age",
            "parity",
            "risk_status",
            "brca_status",
            "sample_type_coarse",
            "cell_type",
            "n_counts",
            "n_genes",
            "percent_mito",
        ]
        missing_metadata = {
            column: int(reference[column].isna().sum())
            for column in metadata_columns
        }
        cell_count_values = donor_counts.astype(int).tolist()
        risk_status = set(reference["risk_status"].astype(str))
        brca_status = set(reference["brca_status"].astype(str))

        return {
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "scope": (
                "Metadata screen of Reed reduction-mammoplasty donors only. "
                "No observations were filtered from source files and no expression "
                "values were analyzed."
            ),
            "software": {
                "anndata": version("anndata"),
                "scanpy": version("scanpy"),
            },
            "source": {
                "file": reed_path.name,
                "matrix_shape_cells_by_features": list(adata.shape),
                "normalization": adata.uns.get("normalization"),
            },
            "candidate_reference_group": {
                "selection": f"condition == {REFERENCE_CONDITION!r}",
                "cell_count": int(len(reference)),
                "donor_count": int(reference["donor_id"].nunique()),
                "expected_paper_donor_count": EXPECTED_DONOR_COUNT,
                "donor_count_matches_paper": (
                    reference["donor_id"].nunique() == EXPECTED_DONOR_COUNT
                ),
                "risk_status": sorted(risk_status),
                "brca_status": sorted(brca_status),
                "cells_by_sample_type_coarse": _value_counts(
                    reference["sample_type_coarse"]
                ),
                "cells_by_cell_type": _value_counts(reference["cell_type"]),
                "donors_represented_per_cell_type": {
                    str(cell_type): int(count)
                    for cell_type, count in sorted(
                        donor_coverage.items(), key=lambda item: str(item[0])
                    )
                },
                "donor_cell_count_range": {
                    "min": min(cell_count_values) if cell_count_values else 0,
                    "median": (
                        float(__import__("statistics").median(cell_count_values))
                        if cell_count_values
                        else 0
                    ),
                    "max": max(cell_count_values) if cell_count_values else 0,
                    "per_donor": donor_cell_summary,
                },
                "donor_covariate_distributions": {
                    "age": _value_counts(reference["donor_age"]),
                    "parity": _value_counts(reference["parity"]),
                },
                "missing_metadata_counts": missing_metadata,
                "supplied_qc_metric_summaries": {
                    "n_counts": _quantiles(reference["n_counts"]),
                    "n_genes": _quantiles(reference["n_genes"]),
                    "percent_mito_fraction": _quantiles(
                        reference["percent_mito"]
                    ),
                },
                "cell_type_donor_coverage": {
                    str(cell_type): {
                        "donors_with_cells": int(donors),
                        "total_donors": int(reference["donor_id"].nunique()),
                        "cell_count": int(cell_type_counts[cell_type]),
                    }
                    for cell_type, donors in sorted(
                        donor_coverage.items(), key=lambda item: str(item[0])
                    )
                },
            },
            "candidate_cross_study_cell_type_mapping": WU_TO_REED_CELL_TYPE_CANDIDATES,
            "caveats": [
                (
                    "Reduction mammoplasty is an operation/sample source, not a "
                    "guarantee that every biological covariate is matched to Wu."
                ),
                (
                    "The Reed subset includes epithelial-enriched, stroma-enriched, "
                    "and LASP-sorted captures; observed cell proportions reflect "
                    "capture design and must not be interpreted as tissue abundance."
                ),
                (
                    "Cell counts vary across donors. Use donors as replicates and "
                    "inspect per-donor cell-type availability before pseudobulk tests."
                ),
                (
                    "Broad cell-lineage mappings are candidate comparisons only; "
                    "they are not exact malignant-to-homeostatic state matches."
                ),
                (
                    "No adipocyte annotation is present in the listed Reed cell "
                    "types, so an adipocyte-level cross-study comparison is not "
                    "currently supported by this processed object."
                ),
                (
                    "The Reed study and Wu study are independent cohorts. Study "
                    "and disease status are confounded, so avoid interpreting "
                    "batch-corrected embedding differences as causal cancer effects."
                ),
            ],
        }
    finally:
        adata.file.close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reed", type=Path, default=DEFAULT_REED_FILE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    report = screen_reference(args.reed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    group = report["candidate_reference_group"]
    print(f"Reference-screen report written to: {args.output}")
    print(
        f"Reed reduction-mammoplasty subset: {group['donor_count']} donors, "
        f"{group['cell_count']:,} cells"
    )
    print(
        "Donor count matches the expected 22:",
        group["donor_count_matches_paper"],
    )
    print(
        "Cell types with at least 20 donors:",
        sum(
            value["donors_with_cells"] >= 20
            for value in group["cell_type_donor_coverage"].values()
        ),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
