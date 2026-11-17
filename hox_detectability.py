"""Summarize donor coverage and HOX detection in Wu and Reed candidate groups.

Detection means a cell has a raw count greater than zero for the gene.
The output includes both a >=1-positive-cell donor threshold and a
>=10-positive-cell sensitivity threshold. These are descriptive screens,
not differential-expression tests.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import tarfile
from collections import defaultdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


ROOT = Path(__file__).parent
WU_ARCHIVE = (
    ROOT
    / "data"
    / "raw"
    / "wu"
    / "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"
)
REED_H5AD = ROOT / "HBCA_Global.h5ad"
OUTPUT_DIR = ROOT / "data" / "qc"
CSV_OUTPUT = OUTPUT_DIR / "hox_donor_detectability.csv"
JSON_OUTPUT = OUTPUT_DIR / "hox_donor_detectability.json"
REED_REFERENCE_CONDITION = "reduction_mammoplasty"
HOX_GENES = (
    "HOXB7",
    "HOXB9",
    "HOXB13",
    "HOXD3",
    "HOXA5",
    "HOXA9",
    "HOXC6",
    "HOXD10",
    "HOXC9",
)
DONOR_POSITIVE_CELL_THRESHOLDS = (1, 10)
CHUNK_SIZE = 25_000

WU_GROUPS = {
    "malignant_epithelial": {
        "lineage": "epithelial",
        "role": "primary_discovery",
        "column": "celltype_major",
        "labels": ["Cancer Epithelial"],
    },
    "annotated_normal_epithelial": {
        "lineage": "epithelial",
        "role": "within_wu_context",
        "column": "celltype_major",
        "labels": ["Normal Epithelial"],
    },
    "cancer_associated_fibroblast": {
        "lineage": "fibroblast_stromal",
        "role": "core_candidate",
        "column": "celltype_major",
        "labels": ["CAFs"],
    },
    "vascular_endothelial": {
        "lineage": "vascular_endothelial",
        "role": "core_candidate",
        "column": "celltype_major",
        "labels": ["Endothelial"],
    },
    "perivascular_like": {
        "lineage": "perivascular_mural",
        "role": "core_candidate",
        "column": "celltype_major",
        "labels": ["PVL"],
    },
    "lymphatic_endothelial": {
        "lineage": "lymphatic_endothelial",
        "role": "exploratory",
        "column": "celltype_minor",
        "labels": ["Endothelial Lymphatic LYVE1"],
    },
    "T_cells": {
        "lineage": "immune",
        "role": "exploratory",
        "column": "celltype_major",
        "labels": ["T-cells"],
    },
    "B_cells": {
        "lineage": "immune",
        "role": "exploratory",
        "column": "celltype_major",
        "labels": ["B-cells"],
    },
    "myeloid": {
        "lineage": "immune",
        "role": "exploratory",
        "column": "celltype_major",
        "labels": ["Myeloid"],
    },
    "plasmablasts": {
        "lineage": "immune",
        "role": "exploratory",
        "column": "celltype_major",
        "labels": ["Plasmablasts"],
    },
}

REED_GROUPS = {
    "epithelial_all": {
        "lineage": "epithelial",
        "role": "reference",
        "labels": [
            "luminal adaptive secretory precursor cell of mammary gland",
            "luminal hormone-sensing cell of mammary gland",
            "basal-myoepithelial cell of mammary gland",
            "luminal epithelial cell of mammary gland",
            "mammary gland epithelial cell",
        ],
    },
    "luminal_adaptive_secretory_precursor": {
        "lineage": "epithelial",
        "role": "reference_subtype",
        "labels": ["luminal adaptive secretory precursor cell of mammary gland"],
    },
    "luminal_hormone_sensing": {
        "lineage": "epithelial",
        "role": "reference_subtype",
        "labels": ["luminal hormone-sensing cell of mammary gland"],
    },
    "basal_myoepithelial": {
        "lineage": "epithelial",
        "role": "reference_subtype",
        "labels": ["basal-myoepithelial cell of mammary gland"],
    },
    "luminal_epithelial": {
        "lineage": "epithelial",
        "role": "reference_subtype",
        "labels": ["luminal epithelial cell of mammary gland"],
    },
    "other_mammary_epithelial": {
        "lineage": "epithelial",
        "role": "reference_subtype",
        "labels": ["mammary gland epithelial cell"],
    },
    "homeostatic_fibroblast": {
        "lineage": "fibroblast_stromal",
        "role": "reference",
        "labels": ["fibroblast of mammary gland"],
    },
    "vascular_endothelial": {
        "lineage": "vascular_endothelial",
        "role": "reference",
        "labels": ["blood vessel endothelial cell"],
    },
    "lymphatic_endothelial": {
        "lineage": "lymphatic_endothelial",
        "role": "exploratory",
        "labels": ["endothelial cell of lymphatic vessel"],
    },
    "perivascular": {
        "lineage": "perivascular_mural",
        "role": "reference",
        "labels": ["perivascular cell"],
    },
    "mural": {
        "lineage": "perivascular_mural",
        "role": "exploratory",
        "labels": ["mural cell"],
    },
    "T_cells": {
        "lineage": "immune",
        "role": "exploratory",
        "labels": [
            "CD4-positive helper T cell",
            "CD8-positive, alpha-beta memory T cell",
            "Tc1 cell",
            "effector memory CD8-positive, alpha-beta T cell",
            "naive thymus-derived CD4-positive, alpha-beta T cell",
            "mature NK T cell",
        ],
    },
    "B_cells": {
        "lineage": "immune",
        "role": "exploratory",
        "labels": [
            "class switched memory B cell",
            "naive B cell",
            "unswitched memory B cell",
        ],
    },
    "myeloid": {
        "lineage": "immune",
        "role": "exploratory",
        "labels": ["macrophage", "dendritic cell"],
    },
    "plasma_cells": {
        "lineage": "immune",
        "role": "exploratory",
        "labels": ["plasma cell"],
    },
}


def _read_tar_text(tar: tarfile.TarFile, suffix: str) -> io.TextIOWrapper:
    matches = [
        member
        for member in tar.getmembers()
        if member.isfile() and member.name.endswith(suffix)
    ]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one Wu archive member ending {suffix!r}")
    stream = tar.extractfile(matches[0])
    if stream is None:
        raise RuntimeError(f"Could not read Wu archive member {matches[0].name}")
    return io.TextIOWrapper(stream, encoding="utf-8-sig", errors="replace", newline="")


def _load_wu() -> tuple[sparse.csr_matrix, list[str], pd.DataFrame]:
    if not WU_ARCHIVE.is_file():
        raise FileNotFoundError(f"Wu archive not found: {WU_ARCHIVE}")
    with tarfile.open(WU_ARCHIVE, mode="r:gz") as tar:
        genes = [line.rstrip("\r\n") for line in _read_tar_text(tar, "/count_matrix_genes.tsv")]
        barcodes = [
            line.rstrip("\r\n")
            for line in _read_tar_text(tar, "/count_matrix_barcodes.tsv")
        ]
        with _read_tar_text(tar, "/metadata.csv") as text:
            metadata = pd.read_csv(text)
        matrix_matches = [
            member
            for member in tar.getmembers()
            if member.isfile() and member.name.endswith("/count_matrix_sparse.mtx")
        ]
        if len(matrix_matches) != 1:
            raise RuntimeError("Expected one Wu count_matrix_sparse.mtx")
        matrix_stream = tar.extractfile(matrix_matches[0])
        if matrix_stream is None:
            raise RuntimeError("Could not read Wu sparse matrix")
        matrix = mmread(matrix_stream, spmatrix=True).tocsr()

    if matrix.shape != (len(genes), len(barcodes)):
        raise RuntimeError(
            f"Wu matrix shape {matrix.shape} mismatches gene/barcode files "
            f"({len(genes)}, {len(barcodes)})"
        )
    first_column = str(metadata.columns[0]) if len(metadata.columns) else ""
    if metadata.empty or not (
        first_column == "" or first_column.startswith("Unnamed:")
    ):
        raise RuntimeError("Unexpected Wu metadata layout: first column should hold cell IDs")
    if "orig.ident" not in metadata or "celltype_major" not in metadata:
        raise RuntimeError("Wu metadata lacks donor or major cell-type annotations")
    if "celltype_minor" not in metadata:
        raise RuntimeError("Wu metadata lacks the minor cell-type annotation")
    cell_ids = metadata.iloc[:, 0].astype(str).tolist()
    if cell_ids != barcodes:
        raise RuntimeError("Wu cell IDs do not match count-matrix barcodes in order")
    metadata.index = pd.Index(cell_ids, name="cell_id")
    return matrix, genes, metadata


def _group_positions(
    metadata: pd.DataFrame, column: str, labels: list[str]
) -> np.ndarray:
    if column not in metadata:
        raise RuntimeError(f"Missing annotation column: {column}")
    mask = metadata[column].astype(str).isin(labels).to_numpy()
    return np.flatnonzero(mask)


def _summarize_group(
    dataset: str,
    group_name: str,
    group_info: dict[str, Any],
    metadata: pd.DataFrame,
    positions: np.ndarray,
    gene_counts: sparse.spmatrix,
    gene_present: dict[str, bool],
) -> list[dict[str, Any]]:
    if not len(positions):
        return []
    subset_metadata = metadata.iloc[positions]
    donor_ids = subset_metadata["donor_id"].astype(str).to_numpy()
    unique_donors, donor_inverse = np.unique(donor_ids, return_inverse=True)
    rows = []
    group_counts = gene_counts[positions, :]

    for gene_index, gene in enumerate(HOX_GENES):
        positive = np.asarray(group_counts[:, gene_index].toarray()).ravel() > 0
        positive_cells = int(positive.sum())
        donor_positive_cells = np.bincount(
            donor_inverse, weights=positive.astype(np.int64), minlength=len(unique_donors)
        ).astype(np.int64)
        row = {
            "dataset": dataset,
            "candidate_lineage": group_info["lineage"],
            "population": group_name,
            "analysis_role": group_info["role"],
            "cell_count": int(len(positions)),
            "donors_with_cells": int(len(unique_donors)),
            "gene": gene,
            "gene_feature_present": bool(gene_present[gene]),
            "positive_cells": positive_cells,
            "percent_cells_positive": round(100.0 * positive_cells / len(positions), 6),
            "donors_with_any_positive_cell": int(np.count_nonzero(donor_positive_cells >= 1)),
            "donors_with_at_least_10_positive_cells": int(
                np.count_nonzero(donor_positive_cells >= 10)
            ),
            "donor_coverage_percent_any": round(
                100.0 * np.count_nonzero(donor_positive_cells >= 1) / len(unique_donors),
                4,
            ),
            "donor_coverage_percent_10_cells": round(
                100.0 * np.count_nonzero(donor_positive_cells >= 10) / len(unique_donors),
                4,
            ),
        }
        rows.append(row)
    return rows


def _summarize_wu(
    matrix: sparse.csr_matrix, genes: list[str], metadata: pd.DataFrame
) -> list[dict[str, Any]]:
    gene_lookup = {gene: index for index, gene in enumerate(genes)}
    selected_rows = [gene_lookup[gene] for gene in HOX_GENES if gene in gene_lookup]
    selected_genes = [HOX_GENES[index] for index in range(len(HOX_GENES)) if HOX_GENES[index] in gene_lookup]
    missing = sorted(set(HOX_GENES) - set(selected_genes))
    gene_present = {gene: gene in gene_lookup for gene in HOX_GENES}
    if missing:
        raise RuntimeError(f"HOX features absent from Wu matrix: {missing}")

    # Matrix is gene-by-cell; retain only the small requested gene panel.
    cell_by_gene = matrix[selected_rows, :].T.tocsr()
    rows: list[dict[str, Any]] = []
    donor_metadata = metadata.rename(columns={"orig.ident": "donor_id"})
    for group_name, info in WU_GROUPS.items():
        positions = _group_positions(donor_metadata, info["column"], info["labels"])
        rows.extend(
            _summarize_group(
                "Wu",
                group_name,
                info,
                donor_metadata,
                positions,
                cell_by_gene,
                gene_present,
            )
        )
    return rows


def _summarize_reed(
    excluded_cell_ids: set[str] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if not REED_H5AD.is_file():
        raise FileNotFoundError(f"Reed H5AD not found: {REED_H5AD}")
    adata = ad.read_h5ad(REED_H5AD, backed="r")
    try:
        required_obs = {"condition", "donor_id", "cell_type"}
        missing_obs = sorted(required_obs - set(adata.obs.columns))
        if missing_obs:
            raise RuntimeError(f"Reed H5AD missing obs columns: {missing_obs}")
        if adata.raw is None:
            raise RuntimeError("Reed H5AD has no raw count matrix")
        if "gene_name" not in adata.var:
            raise RuntimeError("Reed feature annotations lack gene_name")
        symbols = adata.var["gene_name"].fillna("").astype(str).to_numpy()
        symbol_to_column: dict[str, int] = {}
        duplicate_symbols = set()
        for column, symbol in enumerate(symbols):
            if not symbol:
                continue
            if symbol in symbol_to_column:
                duplicate_symbols.add(symbol)
            else:
                symbol_to_column[symbol] = column
        if duplicate_symbols:
            raise RuntimeError(
                "Reed gene symbols are not unique; resolve duplicates before detection: "
                f"{sorted(duplicate_symbols)[:20]}"
            )
        present = {gene: gene in symbol_to_column for gene in HOX_GENES}
        missing_hox = sorted(gene for gene, exists in present.items() if not exists)
        if missing_hox:
            raise RuntimeError(f"HOX features absent from Reed annotations: {missing_hox}")

        all_obs = adata.obs
        reference_mask = (
            all_obs["condition"].astype(str).to_numpy()
            == REED_REFERENCE_CONDITION
        )
        excluded_mask = np.zeros(adata.n_obs, dtype=bool)
        if excluded_cell_ids:
            cell_ids = adata.obs_names.astype(str).to_numpy()
            available_ids = set(cell_ids)
            unknown_ids = excluded_cell_ids - available_ids
            if unknown_ids:
                raise RuntimeError(
                    "QC exclusion manifest contains cell IDs absent from Reed: "
                    f"{sorted(unknown_ids)[:10]}"
                )
            excluded_mask = np.isin(cell_ids, list(excluded_cell_ids))
        selected_mask = reference_mask & ~excluded_mask
        obs = all_obs.iloc[np.flatnonzero(selected_mask)].copy()
        source_positions = np.flatnonzero(selected_mask)
        rows: list[dict[str, Any]] = []
        gene_columns = [symbol_to_column[gene] for gene in HOX_GENES]

        for group_name, info in REED_GROUPS.items():
            group_mask = obs["cell_type"].astype(str).isin(info["labels"]).to_numpy()
            selected_source_positions = source_positions[np.flatnonzero(group_mask)]
            if not len(selected_source_positions):
                continue

            # Aggregate positive-cell calls by donor in bounded row chunks.
            donors = obs.iloc[np.flatnonzero(group_mask)]["donor_id"].astype(str).to_numpy()
            unique_donors, donor_inverse = np.unique(donors, return_inverse=True)
            positive_by_gene = np.zeros((len(HOX_GENES), len(unique_donors)), dtype=np.int64)
            total_positive_by_gene = np.zeros(len(HOX_GENES), dtype=np.int64)
            for start in range(0, len(selected_source_positions), CHUNK_SIZE):
                stop = min(start + CHUNK_SIZE, len(selected_source_positions))
                row_positions = selected_source_positions[start:stop]
                block = adata.raw.X[row_positions, :][:, gene_columns]
                if not sparse.issparse(block):
                    block = sparse.csr_matrix(block)
                positive_block = (block > 0).astype(np.int8).tocsr()
                total_positive_by_gene += np.asarray(
                    positive_block.sum(axis=0)
                ).ravel().astype(np.int64)
                donor_chunk = donor_inverse[start:stop]
                for donor_index in np.unique(donor_chunk):
                    in_donor = np.flatnonzero(donor_chunk == donor_index)
                    positive_by_gene[:, donor_index] += np.asarray(
                        positive_block[in_donor, :].sum(axis=0)
                    ).ravel().astype(np.int64)

            for gene_index, gene in enumerate(HOX_GENES):
                donor_positive = positive_by_gene[gene_index]
                positives = int(total_positive_by_gene[gene_index])
                cell_count = int(len(selected_source_positions))
                rows.append(
                    {
                        "dataset": "Reed",
                        "candidate_lineage": info["lineage"],
                        "population": group_name,
                        "analysis_role": info["role"],
                        "cell_count": cell_count,
                        "donors_with_cells": int(len(unique_donors)),
                        "gene": gene,
                        "gene_feature_present": bool(present[gene]),
                        "positive_cells": positives,
                        "percent_cells_positive": round(
                            100.0 * positives / cell_count, 6
                        ),
                        "donors_with_any_positive_cell": int(
                            np.count_nonzero(donor_positive >= 1)
                        ),
                        "donors_with_at_least_10_positive_cells": int(
                            np.count_nonzero(donor_positive >= 10)
                        ),
                        "donor_coverage_percent_any": round(
                            100.0 * np.count_nonzero(donor_positive >= 1)
                            / len(unique_donors),
                            4,
                        ),
                        "donor_coverage_percent_10_cells": round(
                            100.0 * np.count_nonzero(donor_positive >= 10)
                            / len(unique_donors),
                            4,
                        ),
                    }
                )

        summary = {
            "file": REED_H5AD.name,
            "matrix_shape_cells_by_features": list(adata.shape),
            "selected_reference_condition": REED_REFERENCE_CONDITION,
            "reference_donors": int(obs["donor_id"].nunique()),
            "reference_cells": int(len(obs)),
            "reference_cells_before_qc_mask": int(reference_mask.sum()),
            "excluded_cells_in_reference": int(
                np.count_nonzero(reference_mask & excluded_mask)
            ),
            "qc_exclusion_mask_applied": excluded_cell_ids is not None,
            "raw_matrix_used": True,
            "gene_name_annotations_unique": len(symbol_to_column) == len(symbols),
            "hox_features_present": present,
        }
        return rows, summary
    finally:
        adata.file.close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=CSV_OUTPUT)
    parser.add_argument("--json", type=Path, default=JSON_OUTPUT)
    parser.add_argument(
        "--exclude-reed-cells",
        type=Path,
        help="CSV manifest with a cell_id column; excluded from Reed summaries only.",
    )
    args = parser.parse_args()

    matrix, wu_genes, wu_metadata = _load_wu()
    wu_rows = _summarize_wu(matrix, wu_genes, wu_metadata)
    excluded_cell_ids: set[str] | None = None
    if args.exclude_reed_cells is not None:
        if not args.exclude_reed_cells.is_file():
            raise FileNotFoundError(
                f"Reed QC exclusion manifest not found: {args.exclude_reed_cells}"
            )
        manifest = pd.read_csv(args.exclude_reed_cells, dtype={"cell_id": str})
        if "cell_id" not in manifest:
            raise RuntimeError("Reed QC exclusion manifest must contain `cell_id`")
        excluded_cell_ids = set(manifest["cell_id"].dropna().astype(str))
        if len(excluded_cell_ids) != len(manifest):
            raise RuntimeError(
                "Reed QC exclusion manifest has missing or duplicate cell IDs"
            )
    reed_rows, reed_summary = _summarize_reed(excluded_cell_ids)
    rows = wu_rows + reed_rows
    if not rows:
        raise RuntimeError("No candidate cell groups were available to summarize")

    args.csv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.csv, index=False)
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": (
            "Descriptive raw-count HOX detectability and donor-coverage screen. "
            "A donor is called detectable when at least one selected cell has a "
            "raw count > 0; a >=10-positive-cell sensitivity threshold is also "
            "reported. An optional Reed-only exclusion manifest defines a "
            "sensitivity analysis and does not modify source matrices. No cells "
            "were normalized, statistically tested, or integrated."
        ),
        "software": {"anndata": version("anndata"), "scanpy": version("scanpy")},
        "definitions": {
            "reed_reference_condition": REED_REFERENCE_CONDITION,
            "reed_qc_exclusion_manifest": (
                args.exclude_reed_cells.name
                if args.exclude_reed_cells is not None
                else None
            ),
            "genes": list(HOX_GENES),
            "detection_thresholds_positive_cells_per_donor": list(
                DONOR_POSITIVE_CELL_THRESHOLDS
            ),
            "wu_groups": WU_GROUPS,
            "reed_groups": REED_GROUPS,
            "csv_report": args.csv.name,
        },
        "wu": {
            "matrix_shape_genes_by_cells": list(matrix.shape),
            "donor_count": int(wu_metadata["orig.ident"].nunique()),
            "cell_count": int(len(wu_metadata)),
            "raw_integer_count_matrix": True,
        },
        "reed": reed_summary,
        "interpretation_note": (
            "Donor detectability depends on cell yield and is not a donor-level "
            "differential-expression result. A single positive cell is a permissive "
            "screen; review both the >=1 and >=10 positive-cell donor counts. "
            "Cross-study populations are candidate lineage matches, not exact "
            "cell-state matches. Reed sample enrichment affects cell numbers."
        ),
    }
    args.json.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"CSV matrix: {args.csv}")
    print(f"JSON metadata: {args.json}")
    print(f"Summary rows: {len(rows)}")
    print("Donor-positive thresholds:", DONOR_POSITIVE_CELL_THRESHOLDS)
    if args.exclude_reed_cells is None:
        print("No QC exclusion mask applied; no integration performed.")
    else:
        print(
            "Applied the QC exclusion manifest to Reed summaries only; "
            "the source H5AD was not modified."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
