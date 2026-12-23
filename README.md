# Single-cell characterization of HOX-associated metabolic and microenvironmental programs in breast cancer

This repository contains scripts and selected results for the RBIF 120 project
on HOX-associated metabolic and microenvironmental programs in breast cancer.
The QC workflow assesses the downloaded processed Wu and Reed breast
single-cell datasets, validates available cell-level QC metrics and published
cutoffs, and evaluates the Reed metric discrepancy with a separate sensitivity
mask. The source expression matrices are not modified.

## Final report analyses

- [Final figures and tables (PDF)](data/analysis/four_gene_epithelial_comparison/RBIF%20120%20Four-Gene%20Epithelial%20Comparison.pdf) — seven main presentation figures and six backup pages.
- [Four-gene epithelial comparison and matching feasibility](data/analysis/four_gene_epithelial_comparison/README.md) — paired Wu expression comparison, Reed reference, HOXB7 donor composition, and matched-cell coverage.
- [Paired HOXB13 exploratory analysis](data/analysis/four_gene_epithelial_comparison/hoxb13_paired_exploratory/README.md) — donor-blocked differential expression, corrected GSEA, fgsea and both CAMERA fits.
- [HOXB7 methodology and donor-omission audit](data/analysis/wu_hox_programs/week6_methodology_audit/README.md) — corrected enrichment, HOXB9 hypoxia self-overlap correction, and sensitivity results.
- [Original 18-test microenvironment screen](data/analysis/question2_microenvironment/README.md) and [expanded 1,570-test screen](data/analysis/question2_expanded/README.md) — separate exploratory testing families.

The figures and analysis summaries use saved results. Reproducing the statistical fits requires the original input datasets and locally regenerated pseudobulk count matrices. The presentation PDFs include final layout and ordering edits.

## Data

Large source datasets and downloaded papers are intentionally not included.
Obtain the study data from the original sources:

- Wu et al. (GEO GSE176078): <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078>
- Reed et al. (E-MTAB-13664): <https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13664>

Place the Wu archive at `data/raw/wu/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`
and the Reed atlas file at `HBCA_Global.h5ad` before running the analyses.
The analysis scripts also expect the curated human gene-set GMT at
`data/signatures/wu_hox_programs_msigdb_2026.2.Hs.gmt`. This MSigDB-derived
file is not redistributed in the repository; obtain the matching human
MSigDB release from the official site under its terms of use, then retain the
following ten pathway names when preparing the local GMT file:
`HALLMARK_FATTY_ACID_METABOLISM`, `HALLMARK_CHOLESTEROL_HOMEOSTASIS`,
`REACTOME_PHOSPHOLIPID_METABOLISM`, `REACTOME_MEMBRANE_TRAFFICKING`,
`HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION`, `HALLMARK_HYPOXIA`,
`HALLMARK_E2F_TARGETS`, `HALLMARK_G2M_CHECKPOINT`,
`HALLMARK_ANGIOGENESIS`, and
`REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION`.

## Workflow

The scripts expect Python with Scanpy, AnnData, NumPy, pandas, SciPy, and
Matplotlib.
The paired pseudobulk DE step additionally uses PyDESeq2, installed with
`python -m pip install -r requirements-analysis.txt`. The CAMERA step requires
R with the `edgeR`, `limma`, and `jsonlite` packages.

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
5. `python analyze_wu_hox_programs.py` performs the primary Week 4 analysis
   in Wu malignant epithelial cells. It compares donor-level HOX-high versus
   HOX-low pathway scores and includes continuous donor-level association as
   a complementary exploratory analysis.
6. `python summarize_wu_hox_within_donor_feasibility.py` counts, by donor,
   malignant epithelial cells with detected versus undetected raw counts for
   each priority HOX gene and plots the number of donors meeting several
   minimum cell-count thresholds in both arms. This is a feasibility screen,
   not a differential-expression test. It also compares per-cell sequencing
   depth for HOXB7-detected versus undetected cells and summarizes eligible
   donor group sizes by tumor subtype.
7. `python analyze_wu_hoxb7_depth_sensitivity.py` performs a pre-DE matching
   audit for HOXB7. It matches detected and undetected malignant epithelial
   cells within donor on log2 total UMIs **excluding HOXB7**, evaluates a
   caliper ladder, and reports retention and residual QC differences. It does
   not run differential expression.
8. `python build_week4_chart_deck.py` collects the current Week 4 analysis
   figures into a presentation-sized PDF.
9. `python audit_wu_hoxb7_matched_covariates.py` checks mitochondrial fraction
   and annotated epithelial-state balance in the corrected HOXB7-matched cell
   pairs. It also verifies that each matched pair remains within donor.
10. `python analyze_wu_hoxb7_annotation_stratified_matching.py` repeats the
    depth match within donor and `celltype_subset`, retaining the
    HOXB7-excluded UMI matching variable. This is a matching sensitivity
    analysis, not a differential-expression test.
11. `python run_wu_hoxb7_paired_pseudobulk_de.py` sums raw counts from the
    annotation-stratified one-to-one matches at the strict ±0.05 log2
    non-HOXB7 UMI caliper into 24 donor-by-detection-status pseudobulks.
    It excludes HOXB7, filters genes to at least 10 counts in at least 3
    pseudobulks, and runs PyDESeq2 with `~ donor + status` for the
    Detected-versus-Undetected contrast. Install the optional analysis
    dependency with `python -m pip install -r requirements-analysis.txt`.
12. `python run_wu_hoxb7_paired_pseudobulk_gsea.py` performs weighted
    preranked enrichment on the signed Wald statistics from that paired DE
    result, using only the 10 previously specified Hallmark and Reactome
    programs in the existing GMT file. It uses 10,000 random gene-set
    permutations per program and BH-adjusts nominal enrichment p-values over
    those 10 prespecified tests. Because this preranked gene-set permutation
    does not preserve inter-gene correlation, interpret pathway p-values as
    exploratory and seek confirmation with a correlation-aware method.
13. `Rscript run_wu_hoxb7_paired_pseudobulk_camera.R` validates those same
    pathways with full-data `limma::camera()` on the existing filtered
    pseudobulk count matrix. It uses edgeR TMM normalization, limma-voom
    precision weights, the donor-blocked design, and CAMERA's fixed
    inter-gene correlation default (0.01). No extra gene filtering is applied.
    It reports BH-adjusted results across the same ten gene sets and compares
    directions and significance with the prior GSEA. Run
    `python plot_wu_hoxb7_paired_pseudobulk_camera.py` to generate a
    presentation table. The script also runs a distinct `inter.gene.cor=NA`
    sensitivity, which estimates correlation for each set from model
    residuals; this is reported separately and does not replace the fixed-0.01
    primary CAMERA results.

The Week 4 analysis uses donor pseudobulk as the unit of replication. Donor
groups are split at the median pseudobulk expression for each priority HOX
gene; pathway scores use the versioned Hallmark and Reactome gene sets in
`data/signatures/` (downloaded locally as described above). The signatures
operationalize lipid metabolism,
phospholipid/membrane trafficking, EMT, hypoxia, proliferation, angiogenesis,
and extracellular-matrix organization. Membrane trafficking and ECM
organization are related proxies rather than direct measurements of membrane
remodeling or stromal cell activity. HOXD3 is detected in relatively few
malignant epithelial donors and should be interpreted cautiously.

The report generator also requires `python-docx`. Run
`python generate_qc_report.py` to build the automated QC report from the
machine-readable outputs.

## Selected outputs

The `data/qc/` directory contains selected JSON/CSV results, the QC narrative,
the anonymized report copy, and a document with the QC figures. The report
describes limits of the processed data and the unresolved discrepancy between
Reed's stored QC metadata and counts recalculated from `.raw.X`.
The Week 4 donor-level pathway results and figure are written under
`data/analysis/wu_hox_programs/`.
The within-donor feasibility screen writes donor-level and summary CSV files
and a threshold plot to the same directory. Here, HOX-detected cells have a
raw count greater than zero and HOX-undetected cells have a raw count of zero.
This detected-versus-undetected comparison is distinct from the donor-level
median-split HOX-high versus HOX-low pathway analysis. The plotted thresholds
are minimum cell counts required in each arm.
The HOXB7 depth comparison reports raw total UMIs and detected genes per
malignant epithelial cell. It includes a pooled cell-level descriptive
comparison and paired donor-level median comparisons among donors with at
least 20 cells in both HOXB7 groups; the Wilcoxon p-values are exploratory.
Detected cells have substantially greater sequencing depth in this screen,
so a detected-versus-undetected expression analysis must account for library
depth and should not be interpreted as a depth-independent HOXB7 effect.
At the 20-cell-per-arm screen, eligible donors include 5/9 ER+, 3/3 HER2+,
and 4/8 TNBC donors; subtype composition is therefore not proportional to the
full cohort.
The first HOXB7 depth-matching run used total UMI counts that included HOXB7.
That is not the preferred matching variable because HOXB7 counts define the
detection groups. The corrected audit matches on total UMIs with HOXB7 counts
subtracted; it also reports residual differences in full total UMIs, full
detected genes, and detected genes excluding HOXB7. Matching is one-to-one
without replacement within each donor and each tolerance, but different
tolerances are matched independently and can reuse cells across tolerances.
The compact corrected audit is
`data/analysis/wu_hox_programs/wu_hoxb7_depth_sensitivity_excluding_HOXB7_compact_audit.csv`.
The covariate audit computes mitochondrial fraction from raw `MT-*` counts and
confirms it reproduces the Wu `percent.mito` field. In malignant cells,
`celltype_subset` and `celltype_minor` are identical and contain five
epithelial states. Tumor subtype is fixed within donor and both cells of every
matched pair have the same donor and subtype. The epithelial-state annotation
is not exactly matched for every pair; refer to the audit outputs for
within-donor state proportions and pair concordance.
The primary HOXB7 detected-versus-undetected DE uses raw-count pseudobulks
from the donor-and-epithelial-state matched cells at the strict ±0.05
non-HOXB7 UMI caliper. It includes donor as a blocking factor
(`~ donor + status`); donor, not cell or matched cell-pair, is the biological
replicate. HOXB7 is excluded because it defines the groups. Results and
methods metadata are written to `data/analysis/wu_hox_programs/` as
`wu_hoxb7_paired_pseudobulk_de_results_all_genes.csv`,
`wu_hoxb7_paired_pseudobulk_de_results_fdr05.csv`,
`wu_hoxb7_paired_pseudobulk_de_report.json`, and presentation-ready volcano
and top-gene plots. The per-sample model diagnostics include fitted size
factors. This exploratory comparison has 12 donors, is restricted to the
depth-overlap subset, and estimates association rather than causation.
The accompanying preranked enrichment tests those same paired DE results
against the 10 project-prespecified Hallmark and Reactome programs; it does
not change the gene-level model or use a wider pathway search. Its results
are saved as `wu_hoxb7_paired_pseudobulk_gsea_results.csv`,
`wu_hoxb7_paired_pseudobulk_gsea_report.json`, and
`wu_hoxb7_paired_pseudobulk_gsea_enrichment.png`, with a standalone
presentation table at `wu_hoxb7_paired_pseudobulk_gsea_table.png`. This random gene-set
permutation approach does not preserve inter-gene correlation, so its
pathway-level p-values are exploratory, not definitive evidence.
The correlation-aware complementary CAMERA analysis uses the same fixed
gene universe and ten pathways. In this analysis no pathway passed BH q < 0.05;
report this as a lack of confirmation by CAMERA, not proof that the pathways
are absent. The side-by-side results are saved as
`wu_hoxb7_paired_pseudobulk_camera_results.csv`,
`wu_hoxb7_paired_pseudobulk_camera_report.json`, and
`wu_hoxb7_paired_pseudobulk_camera_comparison_table.png`.
The fixed 0.01 inter-gene correlation is limma CAMERA's documented default,
described as a compromise between strict error-rate control and ranking
biologically interpretable sets; it was not chosen because estimating
correlation was impossible. A separate per-pathway estimated-correlation
sensitivity is saved as
`wu_hoxb7_paired_pseudobulk_camera_estimated_correlation_sensitivity.csv`.
That estimation is computable here, but has only 11 residual degrees of
freedom (24 samples minus 13 design coefficients), so its estimates should be
treated as uncertain rather than as an automatically better primary result.
The annotation-stratified sensitivity analysis requires exact agreement on
both donor and `celltype_subset` while matching on log2 non-HOXB7 UMIs. It
reports eligible and matched donor-state strata and residual differences in
total UMIs, detected genes, and mitochondrial fraction. For a future paired
pseudobulk analysis, matched cells can be summed across states into one
detected and one undetected pseudobulk per donor: because matches are
one-to-one within each donor-state, the epithelial-state composition is then
identical within donor between arms. The primary paired contrast should block
on donor (`~ donor + detection_status`), preserving the 12 donor pairs.
State-specific models would need to account for repeated donor-state strata
within donor. Matched cells or pairs must not be treated as independent
biological replicates.
The presentation figure collection is
`data/analysis/wu_hox_programs/wu_week4_analysis_charts.pdf`. It includes the
current donor-expression, pathway, feasibility, sequencing-depth, donor
composition, corrected HOXB7-excluded matching, and matched-covariate audit
figures, plus the donor-and-epithelial-state matching sensitivity. The
superseded matching figure that included HOXB7 in total-UMI matching is
intentionally excluded. The current deck also includes the paired HOXB7 DE
volcano, top nominal-association plot, and a comparison table for the
preranked GSEA and full-data CAMERA pathway results.

## References

- Wu et al. (2021), *Nature Genetics*. DOI: <https://doi.org/10.1038/s41588-021-00911-1>
- Reed et al. (2024), *Nature Genetics*. DOI: <https://doi.org/10.1038/s41588-024-01688-9>
- Squair et al. (2021), donor-aware single-cell differential-expression methods, *Nature Communications*. DOI: <https://doi.org/10.1038/s41467-021-25960-2>
- Muzellec et al. (2023), PyDESeq2, *Bioinformatics*. DOI: <https://doi.org/10.1093/bioinformatics/btad547>
- Subramanian et al. (2005), gene set enrichment analysis, *PNAS*. DOI: <https://doi.org/10.1073/pnas.0506580102>
- Wu & Smyth (2012), CAMERA, *Nucleic Acids Research*. DOI: <https://doi.org/10.1093/nar/gks461>
- Law et al. (2014), voom, *Genome Biology*. DOI: <https://doi.org/10.1186/gb-2014-15-2-r29>
- Ritchie et al. (2015), limma, *Nucleic Acids Research*. DOI: <https://doi.org/10.1093/nar/gkv007>
- Robinson & Oshlack (2010), TMM normalization, *Genome Biology*. DOI: <https://doi.org/10.1186/gb-2010-11-3-r25>
- MSigDB Hallmark collection: Liberzon et al. (2015), *Cell Systems*.
  <https://doi.org/10.1016/j.cels.2015.12.004>
- MSigDB gene sets, human release 2026.2.Hs:
  <https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp>
- Reactome Pathway Knowledgebase: Gillespie et al. (2022), *Nucleic Acids Research*. DOI: <https://doi.org/10.1093/nar/gkab1028>

## Contributors

- [OpenAI Codex](https://github.com/codex) (AI-assisted methodological review, reproducibility checks, analysis scripts, figures, and repository finalization).
