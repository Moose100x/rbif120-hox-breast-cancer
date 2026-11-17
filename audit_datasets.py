"""Audit public data sources for the Wu and Reed breast atlas studies.

This script fetches study metadata and file manifests only. It does not
download expression matrices or sequencing data.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from typing import Any


WU_GEO_ACCESSION = "GSE176078"
WU_GEO_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    "?acc=GSE176078&targ=self&form=text&view=brief"
)
REED_CELLXGENE_COLLECTION = "48259aa8-f168-4bf5-b797-af8e88da6637"
REED_CELLXGENE_URL = (
    "https://api.cellxgene.cziscience.com/curation/v1/collections/"
    f"{REED_CELLXGENE_COLLECTION}"
)
REED_BIOSTUDIES_ACCESSION = "E-MTAB-13664"
REED_BIOSTUDIES_URL = (
    "https://www.ebi.ac.uk/biostudies/api/v1/studies/"
    f"{REED_BIOSTUDIES_ACCESSION}"
)


def fetch_url(url: str) -> bytes:
    request = Request(url, headers={"User-Agent": "RBIF120-data-audit/1.0"})
    try:
        with urlopen(request, timeout=60) as response:
            return response.read()
    except HTTPError as error:
        raise RuntimeError(f"HTTP {error.code} while requesting {url}") from error
    except URLError as error:
        raise RuntimeError(f"Could not request {url}: {error.reason}") from error


def fetch_json(url: str) -> dict[str, Any]:
    try:
        value = json.loads(fetch_url(url))
    except json.JSONDecodeError as error:
        raise RuntimeError(f"Response from {url} was not valid JSON") from error
    if not isinstance(value, dict):
        raise RuntimeError(f"Expected a JSON object from {url}")
    return value


def parse_wu_geo_record(text: str) -> dict[str, Any]:
    fields: dict[str, Any] = {
        "series_accession": WU_GEO_ACCESSION,
        "title": None,
        "overall_design": [],
        "sample_count": 0,
        "supplementary_files": [],
    }
    prefixes = {
        "!Series_title": "title",
        "!Series_overall_design": "overall_design",
        "!Series_supplementary_file": "supplementary_files",
    }
    for line in text.splitlines():
        if line.startswith("!Series_sample_id = "):
            fields["sample_count"] += 1
            continue
        for prefix, field in prefixes.items():
            marker = f"{prefix} = "
            if line.startswith(marker):
                value = line[len(marker) :].strip()
                if field in {"overall_design", "supplementary_files"}:
                    fields[field].append(value)
                else:
                    fields[field] = value
                break
    return fields


def cellxgene_dataset_summary(dataset: dict[str, Any]) -> dict[str, Any]:
    return {
        "dataset_id": dataset.get("dataset_id"),
        "dataset_version_id": dataset.get("dataset_version_id"),
        "title": dataset.get("title"),
        "cell_count": dataset.get("cell_count"),
        "donor_count": len(dataset.get("donor_id", [])),
        "disease": [item.get("label") for item in dataset.get("disease", [])],
        "assay": [item.get("label") for item in dataset.get("assay", [])],
        "cell_type_count": len(dataset.get("cell_type", [])),
        "cell_types": [item.get("label") for item in dataset.get("cell_type", [])],
        "assets": [
            {
                "filetype": asset.get("filetype"),
                "filesize_bytes": asset.get("filesize"),
                "url": asset.get("url"),
            }
            for asset in dataset.get("assets", [])
        ],
    }


def biostudies_summary(study: dict[str, Any]) -> dict[str, Any]:
    section = study.get("section")
    if not isinstance(section, dict):
        section = {}
    attributes = section.get("attributes", study.get("attributes", []))
    summary: dict[str, Any] = {
        "accession": study.get("accno", REED_BIOSTUDIES_ACCESSION),
        "attributes": {},
        "links": section.get("links", []),
    }
    for attribute in attributes:
        if isinstance(attribute, dict) and "name" in attribute:
            summary["attributes"][attribute["name"]] = attribute.get("value")
    return summary


def build_audit() -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    audit: dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Metadata and file manifests only; no expression data downloaded.",
        "studies": {},
    }

    try:
        wu_text = fetch_url(WU_GEO_URL).decode("utf-8", errors="replace")
        audit["studies"]["wu_breast_cancer"] = {
            "paper_doi": "10.1038/s41588-021-00911-1",
            "processed_data_source": WU_GEO_ACCESSION,
            "raw_data_accession": "EGAS00001005173",
            "geo_record": parse_wu_geo_record(wu_text),
        }
    except RuntimeError as error:
        errors.append(f"Wu GEO: {error}")

    reed: dict[str, Any] = {
        "paper_doi": "10.1038/s41588-024-01688-9",
        "processed_data_source": {
            "cellxgene_collection_id": REED_CELLXGENE_COLLECTION,
            "url": (
                "https://cellxgene.cziscience.com/collections/"
                f"{REED_CELLXGENE_COLLECTION}"
            ),
        },
        "sequencing_archive_accession": REED_BIOSTUDIES_ACCESSION,
    }
    try:
        collection = fetch_json(REED_CELLXGENE_URL)
        reed["cellxgene_collection"] = {
            "name": collection.get("name"),
            "collection_version_id": collection.get("collection_version_id"),
            "datasets": [
                cellxgene_dataset_summary(dataset)
                for dataset in collection.get("datasets", [])
            ],
        }
    except RuntimeError as error:
        errors.append(f"Reed CELLxGENE: {error}")

    try:
        reed["sequencing_archive"] = biostudies_summary(
            fetch_json(REED_BIOSTUDIES_URL)
        )
    except RuntimeError as error:
        errors.append(f"Reed BioStudies: {error}")

    audit["studies"]["reed_healthy_breast"] = reed
    return audit, errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("dataset_audit.json"),
        help="Path for the JSON audit report (default: dataset_audit.json beside this script).",
    )
    args = parser.parse_args()

    audit, errors = build_audit()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"Audit report written to: {args.output}")
    print(audit["scope"])
    for study_name, study in audit["studies"].items():
        print(f"- {study_name}:")
        geo_record = study.get("geo_record")
        if geo_record:
            print(f"  GEO samples: {geo_record['sample_count']}")
            print(f"  GEO supplementary files: {len(geo_record['supplementary_files'])}")
        collection = study.get("cellxgene_collection")
        if collection:
            for dataset in collection["datasets"]:
                print(
                    "  CELLxGENE dataset "
                    f"{dataset['dataset_id']}: "
                    f"{dataset['cell_count']} cells, "
                    f"{dataset['donor_count']} donors, "
                    f"{len(dataset['assets'])} asset(s)"
                )
    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
