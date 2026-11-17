"""Inspect the Wu processed scRNA-seq archive without extracting its files."""

from __future__ import annotations

import argparse
import csv
import io
import json
import statistics
import tarfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ROOT = Path(__file__).parent
DEFAULT_ARCHIVE = (
    ROOT
    / "data"
    / "raw"
    / "wu"
    / "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"
)
DEFAULT_REPORT = ROOT / "data" / "raw" / "wu" / "wu_initial_qc.json"
EXPECTED_FILES = {
    "count_matrix_sparse.mtx",
    "count_matrix_genes.tsv",
    "count_matrix_barcodes.tsv",
    "metadata.csv",
}
QC_COLUMNS = ("nCount_RNA", "nFeature_RNA", "percent.mito")


def _read_member_lines(tar: tarfile.TarFile, member: tarfile.TarInfo) -> list[str]:
    extracted = tar.extractfile(member)
    if extracted is None:
        raise RuntimeError(f"Could not read archive member: {member.name}")
    with io.TextIOWrapper(extracted, encoding="utf-8-sig", errors="replace") as stream:
        return [line.rstrip("\r\n") for line in stream]


def _matrix_dimensions(
    tar: tarfile.TarFile, member: tarfile.TarInfo
) -> dict[str, int | str]:
    extracted = tar.extractfile(member)
    if extracted is None:
        raise RuntimeError(f"Could not read archive member: {member.name}")
    with io.TextIOWrapper(extracted, encoding="ascii", errors="replace") as stream:
        header = stream.readline().strip()
        if not header.startswith("%%MatrixMarket matrix coordinate"):
            raise RuntimeError(f"Unsupported Matrix Market header: {header}")
        dimensions_line = ""
        for line in stream:
            if line.strip() and not line.lstrip().startswith("%"):
                dimensions_line = line.strip()
                break
    dimensions = dimensions_line.split()
    if len(dimensions) != 3:
        raise RuntimeError(f"Invalid Matrix Market dimensions: {dimensions_line!r}")
    return {
        "format": header,
        "gene_rows": int(dimensions[0]),
        "cell_columns": int(dimensions[1]),
        "nonzero_entries": int(dimensions[2]),
    }


def _counter_summary(values: Counter[str]) -> dict[str, int]:
    return dict(sorted(values.items()))


def _numeric_summary(values: list[float]) -> dict[str, float | int]:
    if not values:
        raise RuntimeError("A required numeric QC column contains no values")
    return {
        "n": len(values),
        "min": min(values),
        "median": statistics.median(values),
        "max": max(values),
    }


def inspect_archive(archive_path: Path) -> dict[str, Any]:
    if not archive_path.is_file():
        raise FileNotFoundError(f"Archive not found: {archive_path}")

    with tarfile.open(archive_path, mode="r:gz") as tar:
        files = {
            member.name.rsplit("/", 1)[-1]: member
            for member in tar.getmembers()
            if member.isfile()
        }
        missing = sorted(EXPECTED_FILES - files.keys())
        if missing:
            raise RuntimeError(f"Missing expected archive files: {missing}")

        genes = _read_member_lines(tar, files["count_matrix_genes.tsv"])
        barcodes = _read_member_lines(tar, files["count_matrix_barcodes.tsv"])
        matrix = _matrix_dimensions(tar, files["count_matrix_sparse.mtx"])

        metadata_member = tar.extractfile(files["metadata.csv"])
        if metadata_member is None:
            raise RuntimeError("Could not read metadata.csv")
        with io.TextIOWrapper(
            metadata_member, encoding="utf-8-sig", errors="replace", newline=""
        ) as stream:
            reader = csv.DictReader(stream)
            columns = reader.fieldnames or []
            if not columns:
                raise RuntimeError("metadata.csv has no header")
            cell_id_column = columns[0]
            missing_columns = sorted(set(QC_COLUMNS) - set(columns))
            if missing_columns:
                raise RuntimeError(f"Metadata is missing QC columns: {missing_columns}")

            metadata_ids: list[str] = []
            donor_counts: Counter[str] = Counter()
            subtype_counts: Counter[str] = Counter()
            cell_type_counts: Counter[str] = Counter()
            qc_values: dict[str, list[float]] = {column: [] for column in QC_COLUMNS}
            missing_values: Counter[str] = Counter()

            for row in reader:
                cell_id = (row.get(cell_id_column) or "").strip()
                metadata_ids.append(cell_id)
                for column, counts in (
                    ("orig.ident", donor_counts),
                    ("subtype", subtype_counts),
                    ("celltype_major", cell_type_counts),
                ):
                    value = (row.get(column) or "").strip()
                    if value:
                        counts[value] += 1
                    else:
                        missing_values[column] += 1

                for column in QC_COLUMNS:
                    value = (row.get(column) or "").strip()
                    if not value:
                        missing_values[column] += 1
                        continue
                    try:
                        qc_values[column].append(float(value))
                    except ValueError as error:
                        raise RuntimeError(
                            f"Non-numeric value in metadata column {column}: {value!r}"
                        ) from error

    checks = {
        "matrix_gene_count_matches_gene_file": matrix["gene_rows"] == len(genes),
        "matrix_cell_count_matches_barcode_file": matrix["cell_columns"] == len(barcodes),
        "metadata_rows_match_barcode_count": len(metadata_ids) == len(barcodes),
        "barcodes_unique": len(set(barcodes)) == len(barcodes),
        "gene_ids_unique": len(set(genes)) == len(genes),
        "metadata_cell_ids_unique": len(set(metadata_ids)) == len(metadata_ids),
        "metadata_cell_ids_match_barcodes_in_order": metadata_ids == barcodes,
    }
    return {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": (
            "Archive inventory and metadata-level checks only. "
            "No files were extracted; matrix values were not fully scanned, "
            "normalized, or filtered."
        ),
        "archive": {
            "path": str(archive_path),
            "size_bytes": archive_path.stat().st_size,
            "member_count": len(files),
            "members": [
                {"name": name, "size_bytes": files[name].size}
                for name in sorted(files)
            ],
        },
        "matrix": matrix,
        "genes": {
            "count": len(genes),
            "unique_count": len(set(genes)),
            "first_five": genes[:5],
        },
        "barcodes": {
            "count": len(barcodes),
            "unique_count": len(set(barcodes)),
            "first_five": barcodes[:5],
        },
        "metadata": {
            "row_count": len(metadata_ids),
            "columns": columns,
            "cell_id_column": cell_id_column,
            "unique_donor_count": len(donor_counts),
            "cells_by_donor": _counter_summary(donor_counts),
            "cells_by_subtype": _counter_summary(subtype_counts),
            "cells_by_major_cell_type": _counter_summary(cell_type_counts),
            "missing_value_counts": dict(sorted(missing_values.items())),
            "qc_metric_summaries": {
                column: _numeric_summary(values)
                for column, values in qc_values.items()
            },
        },
        "checks": checks,
        "all_checks_passed": all(checks.values()),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()

    report = inspect_archive(args.archive)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"QC report written to: {args.output}")
    print(
        f"Matrix: {report['matrix']['gene_rows']:,} genes x "
        f"{report['matrix']['cell_columns']:,} cells; "
        f"{report['matrix']['nonzero_entries']:,} nonzero entries"
    )
    print(f"Unique donors: {report['metadata']['unique_donor_count']}")
    print(f"All structural checks passed: {report['all_checks_passed']}")
    for name, passed in report["checks"].items():
        print(f"  {'PASS' if passed else 'FAIL'} {name}")
    return 0 if report["all_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
