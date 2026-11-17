"""Compare supplied QC metadata against counts in the Wu and Reed atlases.

The script does not filter cells, normalize data, or write modified matrices.
Wu counts are read from the archive; Reed counts are read from the H5AD raw
matrix in chunks, leaving the downloaded H5AD unchanged.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import tarfile
from collections import Counter
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread


ROOT = Path(__file__).parent
DEFAULT_WU_ARCHIVE = (
    ROOT
    / "data"
    / "raw"
    / "wu"
    / "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"
)
DEFAULT_REED_FILE = ROOT / "HBCA_Global.h5ad"
DEFAULT_REPORT = ROOT / "data" / "qc" / "cross_atlas_qc.json"
DEFAULT_REED_QC_MASK = ROOT / "data" / "qc" / "reed_qc_exclusion_mask.csv"
CHUNK_SIZE = 20_000
REED_MIN_UMI_COUNT = 600
REED_MAX_MITO_FRACTION = 0.15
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
WU_QC_SOURCE = "https://doi.org/10.1038/s41588-021-00911-1"
REED_QC_SOURCE = "https://doi.org/10.1038/s41588-024-01688-9"


def _read_tar_lines(tar: tarfile.TarFile, suffix: str) -> list[str]:
    members = [member for member in tar.getmembers() if member.name.endswith(suffix)]
    if len(members) != 1:
        raise RuntimeError(f"Expected one archive member ending {suffix!r}")
    stream = tar.extractfile(members[0])
    if stream is None:
        raise RuntimeError(f"Could not read archive member {members[0].name}")
    with io.TextIOWrapper(stream, encoding="utf-8-sig", errors="replace") as text:
        return [line.rstrip("\r\n") for line in text]


def _read_wu() -> tuple[ad.AnnData, dict[str, Any]]:
    if not DEFAULT_WU_ARCHIVE.is_file():
        raise FileNotFoundError(f"Wu archive not found: {DEFAULT_WU_ARCHIVE}")

    with tarfile.open(DEFAULT_WU_ARCHIVE, mode="r:gz") as tar:
        matrix_members = [
            member
            for member in tar.getmembers()
            if member.isfile() and member.name.endswith("/count_matrix_sparse.mtx")
        ]
        if len(matrix_members) != 1:
            raise RuntimeError("Expected one Wu sparse count matrix in the archive")
        matrix_stream = tar.extractfile(matrix_members[0])
        if matrix_stream is None:
            raise RuntimeError("Could not read the Wu sparse count matrix")
        genes = _read_tar_lines(tar, "/count_matrix_genes.tsv")
        barcodes = _read_tar_lines(tar, "/count_matrix_barcodes.tsv")
        metadata_members = [
            member
            for member in tar.getmembers()
            if member.isfile() and member.name.endswith("/metadata.csv")
        ]
        if len(metadata_members) != 1:
            raise RuntimeError("Expected one Wu metadata.csv in the archive")
        metadata_stream = tar.extractfile(metadata_members[0])
        if metadata_stream is None:
            raise RuntimeError("Could not read Wu metadata.csv")
        with io.TextIOWrapper(
            metadata_stream, encoding="utf-8-sig", errors="replace", newline=""
        ) as text:
            reader = csv.DictReader(text)
            rows = list(reader)
            columns = reader.fieldnames or []

        matrix = mmread(matrix_stream, spmatrix=True).tocsr().T.tocsr()

    if matrix.shape != (len(barcodes), len(genes)):
        raise RuntimeError(
            f"Wu matrix shape {matrix.shape} does not match "
            f"{len(barcodes)} barcodes and {len(genes)} genes"
        )
    if not columns:
        raise RuntimeError("Wu metadata has no header")

    cell_id_column = columns[0]
    obs = pd.DataFrame(rows)
    if cell_id_column not in obs:
        raise RuntimeError(f"Wu metadata is missing cell ID column {cell_id_column!r}")
    obs.index = obs[cell_id_column].astype(str)
    obs.index.name = "cell_id"
    if obs.index.tolist() != barcodes:
        raise RuntimeError("Wu metadata cell IDs do not match matrix barcodes in order")
    for column in ("nCount_RNA", "nFeature_RNA", "percent.mito"):
        if column not in obs:
            raise RuntimeError(f"Wu metadata is missing QC column {column!r}")
        obs[column] = obs[column].astype(float)

    var = pd.DataFrame(index=genes)
    var.index.name = "gene_symbol"
    var["mt"] = [gene.upper().startswith("MT-") for gene in genes]
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    metrics = _metric_comparison(
        computed={
            "nCount_RNA": adata.obs["total_counts"].to_numpy(),
            "nFeature_RNA": adata.obs["n_genes_by_counts"].to_numpy(),
            "percent.mito": adata.obs["pct_counts_mt"].to_numpy(),
        },
        supplied={
            "nCount_RNA": adata.obs["nCount_RNA"].to_numpy(),
            "nFeature_RNA": adata.obs["nFeature_RNA"].to_numpy(),
            "percent.mito": adata.obs["percent.mito"].to_numpy(),
        },
        percent_scale=1.0,
    )
    qc = adata.obs
    wu_pass = (
        (qc["nFeature_RNA"] > 200)
        & (qc["nCount_RNA"] > 250)
        & (qc["percent.mito"] < 20)
    )
    summary = {
        "matrix_shape_cells_by_genes": list(adata.shape),
        "gene_symbol_count": len(genes),
        "unique_gene_symbol_count": len(set(genes)),
        "unique_cell_barcode_count": len(set(barcodes)),
        "donor_count": int(adata.obs["orig.ident"].nunique()),
        "cells_by_subtype": dict(sorted(Counter(adata.obs["subtype"]).items())),
        "cells_by_major_cell_type": dict(
            sorted(Counter(adata.obs["celltype_major"]).items())
        ),
        "qc_metric_comparison": metrics,
        "published_qc_validation": {
            "source": WU_QC_SOURCE,
            "criteria": {
                "nFeature_RNA": "> 200",
                "nCount_RNA": "> 250",
                "percent.mito": "< 20 percent",
            },
            "evaluated_against": (
                "Supplied cell metadata; supplied metrics reproduce from "
                "the downloaded count matrix."
            ),
            "cells_before": int(adata.n_obs),
            "cells_passing_all_hard_cutoffs": int(wu_pass.sum()),
            "cells_failing_any_hard_cutoff": int((~wu_pass).sum()),
            "failure_counts_by_criterion": {
                "nFeature_RNA": int((qc["nFeature_RNA"] <= 200).sum()),
                "nCount_RNA": int((qc["nCount_RNA"] <= 250).sum()),
                "percent.mito": int((qc["percent.mito"] >= 20).sum()),
            },
            "filter_applied_by_this_script": False,
        },
        "_gene_symbols": genes,
        "_cell_types": sorted(set(adata.obs["celltype_major"])),
    }
    return adata, summary


def _metric_comparison(
    computed: dict[str, np.ndarray],
    supplied: dict[str, np.ndarray],
    percent_scale: float,
) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for name in computed:
        observed = np.asarray(supplied[name], dtype=np.float64)
        calculated = np.asarray(computed[name], dtype=np.float64)
        if name == "percent.mito":
            observed = observed * percent_scale
        difference = np.abs(calculated - observed)
        result[name] = {
            "max_absolute_difference": float(np.max(difference)),
            "median_absolute_difference": float(np.median(difference)),
            "cells_differing_by_more_than_0_01": int(np.count_nonzero(difference > 0.01)),
        }
    return result


def _read_reed(
    wu_gene_symbols: set[str],
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    if not DEFAULT_REED_FILE.is_file():
        raise FileNotFoundError(f"Reed H5AD not found: {DEFAULT_REED_FILE}")

    adata = ad.read_h5ad(DEFAULT_REED_FILE, backed="r")
    try:
        if adata.raw is None:
            raise RuntimeError("Reed H5AD does not contain a raw count matrix")
        raw = adata.raw
        symbol_column = "gene_name"
        if symbol_column not in adata.var:
            raise RuntimeError(f"Reed var is missing {symbol_column!r}")
        if not adata.var_names.equals(raw.var_names):
            raise RuntimeError("Reed raw and annotated feature indices do not match")

        gene_symbols = adata.var[symbol_column].fillna("").astype(str).to_numpy()
        valid_symbols = {symbol for symbol in gene_symbols if symbol}
        shared_symbols = sorted(wu_gene_symbols & valid_symbols)
        if any(not symbol for symbol in gene_symbols):
            raise RuntimeError("Reed gene_name contains empty gene symbols")
        if len(valid_symbols) != len(gene_symbols):
            raise RuntimeError("Reed gene symbols are not unique")

        mt_mask = np.char.startswith(np.char.upper(gene_symbols.astype(str)), "MT-")
        totals: list[np.ndarray] = []
        detected: list[np.ndarray] = []
        mitochondrial_fractions: list[np.ndarray] = []
        stored_totals: list[np.ndarray] = []
        stored_mito: list[np.ndarray] = []
        stored_detected: list[np.ndarray] = []
        flagged_cells: list[dict[str, Any]] = []
        obs = adata.obs
        for start in range(0, adata.n_obs, CHUNK_SIZE):
            stop = min(start + CHUNK_SIZE, adata.n_obs)
            block = raw.X[start:stop, :]
            if not sparse.issparse(block):
                block = sparse.csr_matrix(block)
            block = block.tocsr()
            row_totals = np.asarray(block.sum(axis=1)).ravel().astype(np.float64)
            row_detected = np.diff(block.indptr).astype(np.int64)
            row_mito = np.asarray(block[:, mt_mask].sum(axis=1)).ravel().astype(
                np.float64
            )
            fraction = np.divide(
                row_mito,
                row_totals,
                out=np.zeros_like(row_mito),
                where=row_totals != 0,
            )
            totals.append(row_totals)
            detected.append(row_detected)
            mitochondrial_fractions.append(fraction)
            stored_totals.append(obs["n_counts"].iloc[start:stop].to_numpy(dtype=float))
            stored_detected.append(obs["n_genes"].iloc[start:stop].to_numpy(dtype=float))
            stored_mito.append(
                obs["percent_mito"].iloc[start:stop].to_numpy(dtype=float)
            )
            failures = (row_totals < REED_MIN_UMI_COUNT) | (
                fraction > REED_MAX_MITO_FRACTION
            )
            for offset in np.flatnonzero(failures):
                position = start + int(offset)
                flagged_cells.append(
                    {
                        "cell_id": str(adata.obs_names[position]),
                        "donor_id": str(obs["donor_id"].iloc[position]),
                        "sample_id": str(obs["sampleID"].iloc[position]),
                        "condition": str(obs["condition"].iloc[position]),
                        "raw_n_counts": float(row_totals[offset]),
                        "stored_n_counts": float(obs["n_counts"].iloc[position]),
                        "raw_n_genes": int(row_detected[offset]),
                        "stored_n_genes": float(obs["n_genes"].iloc[position]),
                        "raw_percent_mito_fraction": float(fraction[offset]),
                        "stored_percent_mito_fraction": float(
                            obs["percent_mito"].iloc[position]
                        ),
                        "failed_umi_cutoff": bool(
                            row_totals[offset] < REED_MIN_UMI_COUNT
                        ),
                        "failed_mito_cutoff": bool(
                            fraction[offset] > REED_MAX_MITO_FRACTION
                        ),
                    }
                )

        all_totals = np.concatenate(totals)
        all_detected = np.concatenate(detected)
        all_mito = np.concatenate(mitochondrial_fractions)
        supplied_totals = np.concatenate(stored_totals)
        supplied_detected = np.concatenate(stored_detected)
        supplied_mito = np.concatenate(stored_mito)
        stored_pass = (
            (supplied_totals >= REED_MIN_UMI_COUNT)
            & (supplied_mito <= REED_MAX_MITO_FRACTION)
        )
        raw_pass = (
            (all_totals >= REED_MIN_UMI_COUNT)
            & (all_mito <= REED_MAX_MITO_FRACTION)
        )
        reference_mask = (
            adata.obs["condition"].astype(str).to_numpy() == "reduction_mammoplasty"
        )
        flagged_mask = ~raw_pass
        reference_flagged_mask = reference_mask & flagged_mask

        metric_comparison = _metric_comparison(
            computed={
                "n_counts": all_totals,
                "n_genes": all_detected,
                "percent_mito": all_mito,
            },
            supplied={
                "n_counts": supplied_totals,
                "n_genes": supplied_detected,
                "percent_mito": supplied_mito,
            },
            percent_scale=1.0,
        )
        return {
            "matrix_shape_cells_by_genes": list(raw.shape),
            "unique_donor_count": int(adata.obs["donor_id"].nunique()),
            "cell_type_count": int(adata.obs["cell_type"].nunique()),
            "top_cell_types": {
                str(key): int(value)
                for key, value in adata.obs["cell_type"].value_counts().head(15).items()
            },
            "risk_status_counts": {
                str(key): int(value)
                for key, value in adata.obs["risk_status"].value_counts(
                    dropna=False
                ).items()
            },
            "normalization": adata.uns.get("normalization"),
            "raw_matrix_is_count_like_sample": _sample_is_integer_like(raw.X),
            "gene_symbol_count": len(gene_symbols),
            "unique_gene_symbol_count": len(valid_symbols),
            "shared_gene_symbol_count": len(shared_symbols),
            "shared_gene_symbol_examples": shared_symbols[:20],
            "hox_gene_presence": {
                gene: gene in valid_symbols and gene in wu_gene_symbols
                for gene in HOX_GENES
            },
            "qc_metric_comparison": metric_comparison,
            "published_qc_validation": {
                "source": REED_QC_SOURCE,
                "criteria": {
                    "n_counts": f">= {REED_MIN_UMI_COUNT} UMIs",
                    "percent_mito": (
                        f"<= {REED_MAX_MITO_FRACTION} fraction "
                        f"({REED_MAX_MITO_FRACTION:.0%})"
                    ),
                    "sample_level_outliers": (
                        "The paper also describes sample-specific MAD-based "
                        "outlier removal; it cannot be fully reproduced from "
                        "this already-filtered release alone."
                    ),
                },
                "release_is_published_post_qc_object": True,
                "cells_in_release": int(adata.n_obs),
                "donors_before_raw_count_mask": int(adata.obs["donor_id"].nunique()),
                "donors_after_raw_count_mask": int(
                    adata.obs.loc[raw_pass, "donor_id"].nunique()
                ),
                "stored_metadata": {
                    "cells_passing_reproducible_hard_cutoffs": int(stored_pass.sum()),
                    "cells_failing_reproducible_hard_cutoffs": int((~stored_pass).sum()),
                },
                "recomputed_from_raw_matrix": {
                    "cells_passing_reproducible_hard_cutoffs": int(raw_pass.sum()),
                    "cells_failing_reproducible_hard_cutoffs": int((~raw_pass).sum()),
                    "cells_below_600_umi": int(
                        (all_totals < REED_MIN_UMI_COUNT).sum()
                    ),
                    "cells_above_15_percent_mito": int(
                        (all_mito > REED_MAX_MITO_FRACTION).sum()
                    ),
                },
                "reduction_mammoplasty_reference": {
                    "cells_before_mask": int(reference_mask.sum()),
                    "flagged_cells": int(reference_flagged_mask.sum()),
                    "cells_after_mask": int(
                        (reference_mask & raw_pass).sum()
                    ),
                    "donors_before_mask": int(
                        adata.obs.loc[reference_mask, "donor_id"].nunique()
                    ),
                    "donors_after_mask": int(
                        adata.obs.loc[reference_mask & raw_pass, "donor_id"].nunique()
                    ),
                },
                "stored_vs_raw_hard_cutoff_classification_disagreements": int(
                    np.count_nonzero(stored_pass != raw_pass)
                ),
                "filter_applied_by_this_script": False,
                "interpretation": (
                    "The stored metadata and the released raw matrix disagree "
                    "on the 600-UMI threshold for some cells. Preserve the "
                    "source object and do not silently filter these cells "
                    "until the metric provenance is resolved."
                ),
            },
            "flagged_cell_manifest": DEFAULT_REED_QC_MASK.name,
            "qc_metadata_summaries": {
                "n_counts": _numeric_summary(all_totals),
                "n_genes": _numeric_summary(all_detected),
                "percent_mito_fraction": _numeric_summary(all_mito),
            },
        }, flagged_cells
    finally:
        adata.file.close()


def _sample_is_integer_like(matrix: Any) -> bool:
    sample = matrix[: min(1000, matrix.shape[0]), : min(100, matrix.shape[1])]
    values = sample.data if sparse.issparse(sample) else np.asarray(sample).ravel()
    return bool(np.allclose(values, np.round(values))) if len(values) else True


def _numeric_summary(values: np.ndarray) -> dict[str, float | int]:
    return {
        "count": int(values.size),
        "min": float(np.min(values)),
        "median": float(np.median(values)),
        "max": float(np.max(values)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    parser.add_argument("--reed-qc-mask", type=Path, default=DEFAULT_REED_QC_MASK)
    args = parser.parse_args()

    wu, wu_summary = _read_wu()
    reed_summary, reed_flagged_cells = _read_reed(set(wu_summary["_gene_symbols"]))
    reed_summary["flagged_cell_manifest"] = args.reed_qc_mask.name
    wu_summary.pop("_gene_symbols")
    wu_summary.pop("_cell_types")
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": (
            "Recomputed cell-level QC summaries from Wu count data and Reed raw "
            "counts in chunks, compared against supplied QC metadata, and "
            "validated reproducible hard cutoffs from each study's published "
            "QC methods. "
            "No cells were filtered, normalized, integrated, or written as "
            "modified expression matrices."
        ),
        "software": {
            "scanpy": version("scanpy"),
            "anndata": version("anndata"),
        },
        "wu": wu_summary,
        "reed": reed_summary,
        "integration_readiness": {
            "shared_gene_symbols": reed_summary["shared_gene_symbol_count"],
            "shared_gene_fraction_of_wu": round(
                reed_summary["shared_gene_symbol_count"]
                / wu_summary["gene_symbol_count"],
                4,
            ),
            "note": (
                "Wu uses gene symbols while Reed uses Ensembl feature IDs with "
                "gene_name annotations. Compare on unique shared gene symbols. "
                "The cohorts are independent; retain study/donor labels and "
                "avoid interpreting study-confounded batch correction as a "
                "causal cancer effect."
            ),
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    args.reed_qc_mask.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        reed_flagged_cells,
        columns=[
            "cell_id",
            "donor_id",
            "sample_id",
            "condition",
            "raw_n_counts",
            "stored_n_counts",
            "raw_n_genes",
            "stored_n_genes",
            "raw_percent_mito_fraction",
            "stored_percent_mito_fraction",
            "failed_umi_cutoff",
            "failed_mito_cutoff",
        ],
    ).to_csv(args.reed_qc_mask, index=False)
    print(f"Cross-atlas QC report written to: {args.output}")
    print(f"Reed QC exclusion mask written to: {args.reed_qc_mask}")
    print("Wu shape:", wu.shape)
    print(
        "Shared gene symbols:",
        reed_summary["shared_gene_symbol_count"],
        f"({report['integration_readiness']['shared_gene_fraction_of_wu']:.1%} of Wu genes)",
    )
    print("The mask is diagnostic; no cells were filtered and no source matrices modified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
