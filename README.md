# RBIF 120: HOX Programs in Breast Cancer

This repository contains scripts and selected results for the RBIF 120 project
on HOX-associated metabolic and microenvironmental programs in breast cancer.
The QC workflow assesses the downloaded processed Wu and Reed breast
single-cell datasets, validates available cell-level QC metrics and published
cutoffs, and evaluates the Reed metric discrepancy with a separate sensitivity
mask. The source expression matrices are not modified.

## Data

Large source datasets and downloaded papers are intentionally not included.
Obtain the study data from the original sources:

- Wu et al. (GEO GSE176078): <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078>
- Reed et al. (E-MTAB-13664): <https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13664>

Place the Wu archive at `data/raw/wu/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`
and the Reed atlas file at `HBCA_Global.h5ad` before running the analyses.

## Workflow

The scripts expect Python with Scanpy, AnnData, NumPy, pandas, and SciPy.

1. `python qc_atlas_inputs.py` validates input structure, recomputes available
   QC metrics, checks the published hard cutoffs, and writes a diagnostic Reed
   exclusion manifest. It does not filter either source matrix.
2. `python screen_reed_reference.py` summarizes the candidate
   reduction-mammoplasty reference cohort.
3. `python hox_detectability.py` performs the descriptive HOX detectability
   screen. To run the Reed mask sensitivity comparison, use
   `python hox_detectability.py --exclude-reed-cells data/qc/reed_qc_exclusion_mask.csv`.
4. `python compare_hox_qc_sensitivity.py` compares the baseline and masked
   detectability summaries.

The report generator also requires `python-docx`. Run
`python generate_qc_report.py` to build the automated QC report from the
machine-readable outputs.

## Selected outputs

The `data/qc/` directory contains selected JSON/CSV results, the QC narrative,
the anonymized report copy, and a document with the QC figures. The report
describes limits of the processed data and the unresolved discrepancy between
Reed's stored QC metadata and counts recalculated from `.raw.X`.

## References

- Wu et al. (2021), *Nature Genetics*. DOI: <https://doi.org/10.1038/s41588-021-00911-1>
- Reed et al. (2024), *Nature Genetics*. DOI: <https://doi.org/10.1038/s41588-024-01688-9>
