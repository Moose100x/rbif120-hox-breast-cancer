# RBIF 120 HOX Family Feasibility Screen

This exploratory screen measures whether the Wu breast cancer atlas and the Reed reduction-mammoplasty reference contain enough detected cells and donors to support follow-up on the 39 canonical human HOX genes. HOXC9 and HOXC8 are compared with the four original pathway candidates, HOXB7, HOXB9, HOXB13, and HOXD3.

**HOXC9 leads the six-gene comparison for paired malignant epithelial feasibility.** That comparison includes HOXC9, HOXC8, HOXB7, HOXB9, HOXB13, and HOXD3. HOXC9 ranks third across all 39 genes, behind HOXB2 and HOXC10. Literature also motivated the focus on HOXC9 and HOXC8. Breast cancer experiments support specific questions about the proliferation–invasion trade-off and cadherin-11-mediated adhesion and invasion, respectively. [HOXC9 perturbation study](https://www.jcancer.org/v07p0768.pdf) · [HOXC8 and CDH11 perturbation study](https://pubmed.ncbi.nlm.nih.gov/24810778/)

The original Wu analysis tested HOXB7, HOXB9, HOXB13, and HOXD3 against transcriptional signatures for fatty acid metabolism, cholesterol homeostasis, phospholipid metabolism, and membrane trafficking, among other programs. The paired HOXB7 analysis revisited the same signatures. This screen measures HOXC9 and HOXC8 detectability and donor coverage. Whether either gene is associated with those pathway scores in Wu remains open. [Original pathway analysis script](../../../analyze_wu_hox_programs.py) · [Paired HOXB7 pathway audit](../wu_hox_programs/week6_methodology_audit/README.md)

## Scope and role in Week 6

The existing paired HOXB7 analysis remains the primary refined analysis for the Week 6 Main Results Report. The original four-HOX donor-level analyses provide broader biological context. The 39-gene screen contributes descriptive supporting evidence and identifies hypotheses for future research. Detection frequency and donor coverage describe whether the atlas can support a comparison. They cannot establish biological importance or causality.

The separate methodology audit corrected and benchmarked the existing preranked GSEA, removed HOXB9 from its own hypoxia outcome in the donor-level analysis, and assessed leave-one-donor-out sensitivity for the paired HOXB7 analysis. The family screen itself includes no differential-expression, enrichment, or significance tests. [Week 6 methodology audit](../wu_hox_programs/week6_methodology_audit/README.md)

## Results

Wu contains all 39 HOX symbols. Reed contains 38. HOXD12 is absent under its official symbol, known alias HOX4H, and Ensembl ID ENSG00000170178 in both Reed feature tables. No other panel symbol was ambiguous or case-mismatched. Wu counts cover 48,445 cells and Reed counts cover 317,674 cells across the selected populations. The nine-gene benchmark reproduced 99 overlapping gene–population rows and reproduced every original Wu malignant epithelial feasibility threshold for all four original candidates. The Wu vascular count also reconciles to the legacy endothelial count when the separately displayed lymphatic cells are added back. [HOXD12 gene identifiers](https://www.ncbi.nlm.nih.gov/gene/3238/)

| Gene | Wu malignant cells detected | Donors with ≥1 detected cell | Donors with ≥10 detected cells | Mean UMIs per detected cell | Median donor CPM | Donors with ≥20 cells per arm | Donors with ≥50 cells per arm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HOXC9 | 13.13% | 20/20 | 16/20 | 1.33 | 9.03 | 13 | 12 |
| HOXC8 | 4.56% | 18/20 | 15/20 | 1.17 | 2.73 | 11 | 4 |
| HOXB7 | 12.01% | 19/20 | 14/20 | 1.57 | 12.72 | 12 | 11 |
| HOXB9 | 0.85% | 11/20 | 4/20 | 1.19 | 0.028 | 3 | 1 |
| HOXB13 | 7.53% | 13/20 | 10/20 | 1.25 | 1.12 | 9 | 6 |
| HOXD3 | 0.26% | 7/20 | 3/20 | 1.02 | 0.00 | 1 | 0 |

HOXC9 is detected in more malignant epithelial cells and donors than HOXB7, while HOXB7 has higher median donor CPM and more UMIs per detected cell. Detection frequency and expression magnitude therefore give different rankings.

The full ranking sorts by the number of donors with at least 20 detected and 20 undetected cells, then by the number with at least 10 detected cells, then by median donor detection percentage, all in descending order. Remaining ties sort alphabetically by gene. HOXB2 and HOXC10 are tied at 15 eligible donors, and HOXB2 ranks first because 17 donors had at least 10 detected cells versus 16 for HOXC10. HOXC9 and HOXC6 are tied at 13 eligible donors, and HOXC9 ranks third because 16 donors had at least 10 detected cells versus 15 for HOXC6. The 50-cell threshold is reported as a stricter feasibility check. [Full 39-gene ranking](wu_malignant_epithelial_ranked.csv)

| Rank | Gene | Detected cells | Donors with ≥20 cells per arm | Donors with ≥10 detected cells | Donors with ≥50 cells per arm |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | HOXB2 | 32.48% | 15 | 17 | 14 |
| 2 | HOXC10 | 27.18% | 15 | 16 | 15 |
| 3 | HOXC9 | 13.13% | 13 | 16 | 12 |
| 4 | HOXC6 | 5.81% | 13 | 15 | 11 |
| 5 | HOXB7 | 12.01% | 12 | 14 | 11 |

HOXC9 detection is similar across Wu malignant epithelium (13.13%), CAFs (14.71%), and perivascular-like cells (13.68%). The pooled pattern does not establish malignant-cell enrichment. Both HOXC9 and HOXC8 are more frequently detected in Wu CAFs than in blood vascular endothelial cells.

| Population | HOXC9 detected cells | HOXC8 detected cells | HOXC9 / HOXC8 donors with ≥20 cells per arm |
| --- | ---: | ---: | ---: |
| Wu malignant epithelium | 13.13% | 4.56% | 13 / 11 |
| Wu annotated normal epithelium | 6.70% | 1.31% | 4 / 1 |
| Wu CAFs | 14.71% | 9.97% | 13 / 10 |
| Wu blood vascular endothelium | 1.23% | 0.57% | 2 / 0 |
| Wu perivascular-like | 13.68% | 5.55% | 9 / 4 |
| Reed pooled epithelium | 7.49% | 2.01% | 22 / 20 |
| Reed homeostatic fibroblasts | 10.06% | 6.52% | 21 / 21 |
| Reed blood vascular endothelium | 0.49% | 0.28% | 3 / 1 |
| Reed perivascular cells | 8.69% | 3.66% | 20 / 18 |
| Reed mural cells | 10.14% | 6.72% | 0 / 0 |

## Technical interpretation

- **Depth.** In Wu malignant epithelium, HOXC9 detection rose from 1.22% below 1,000 non-HOX UMIs to 33.18% at 30,000 or more. HOXC8 rose from 0.00% to 10.23% across those bins. Detection also increased with depth in Reed epithelium. The bins show a strong depth association, and cellular composition may vary across bins. Any paired follow-up should verify depth overlap and residual balance within donors and report which donors and cells remain after matching.
- **Population size.** Reed malignant comparison is unavailable, and the normal epithelial reference has 152,871 cells across 22 donors compared with 24,489 malignant epithelial cells across 20 Wu donors. Reed epithelial HOXC8 qualifies in 20 donors despite its lower detection frequency. Reed mural cells illustrate the other extreme: both genes reach 6% or more pooled detection, yet neither has a donor with 20 cells in both arms. In Wu, HOXC9's 13.13% pooled malignant detection falls to 9.28% when summarized as the median donor detection percentage.
- **Tumor subtype.** Wu malignant epithelial HOXC9 detection was 15.38% in ER+, 13.86% in HER2+, and 10.54% in TNBC. The eligible-donor counts were 5/9, 3/3, and 5/8, respectively. For HOXC8 the detection rates were 4.45%, 5.30%, and 4.56%, with eligibility of 4/9, 3/3, and 4/8. Subtype and depth are unadjusted and the HER2+ group includes only three donors.
- **Study and capture protocol.** Reed epithelial HOXC9 detection ranged from 6.44% in stroma-enriched samples to 8.26% in LASP-sorted epithelial-enriched samples. Enrichment protocols select different cell mixtures and donor subsets. Both atlases use independently processed counts, donor selection, and annotations. Cross-atlas percentages therefore provide descriptive context, with cancer status, study, and cell composition confounded. CPM addresses total library size only.

## Candidates for follow-up

1. **HOXB2 and HOXC10** lead full-family feasibility and may warrant follow-up. HOXB2 regulated ECM-related genes *MATN3* and *ECM2* in triple-negative breast cancer models and reduced tumor growth and lung metastasis in mouse models. This supports an ECM hypothesis, and the Wu screen also found 13 eligible CAF donors and 12 eligible blood vascular endothelial donors at 20 cells per arm. For HOXC10, experiments linked epigenetic silencing to adaptation to estrogen deprivation, and expression was lower in four of five matched recurrences after aromatase inhibitor therapy. That evidence motivates a treatment-specific hypothesis. Neither mechanism was evaluated in the Wu feasibility screen. [HOXB2 ECM study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10845296/) · [HOXC10 endocrine-resistance study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4277862/)
2. **HOXC9** remains the strongest paired candidate within the six-gene comparison. Perturbation experiments in breast cancer cell lines motivate a proliferation–invasion question. The Wu coverage justifies evaluating depth and cell-state overlap if that question is pursued. [HOXC9 perturbation study](https://www.jcancer.org/v07p0768.pdf)
3. **HOXC8** remains a biologically motivated secondary candidate for a focused CDH11 adhesion and invasion hypothesis. Only four malignant donors reach 50 cells per arm, and none reach 20 cells per arm in Wu blood vascular endothelium. [HOXC8 and CDH11 perturbation study](https://pubmed.ncbi.nlm.nih.gov/24810778/)

Defer additional candidate selection and association testing until after the Week 6 submission. The 20-cell-per-arm counts are preliminary until sequencing-depth and epithelial-state matching have been evaluated. For a future association analysis:

1. Verify the relevant primary literature.
2. Document candidate genes, cell populations, planned contrasts, and pathway endpoints before examining new outcome results.
3. Perform the planned analyses.
4. Report all gene–pathway tests and apply the appropriate multiple-testing correction across the declared testing family.

Testing six genes against ten pathways produces 60 tests per analysis family. Testing all 39 against the same ten pathways produces 390 tests in one population.

## Cohorts and measurements

- Wu uses the released raw count matrix for malignant epithelium, annotated normal epithelium, cancer-associated fibroblasts, blood vascular endothelium, perivascular-like cells, and lymphatic endothelium. The vascular column excludes the Wu LYVE1 lymphatic annotation, which is displayed separately.
- Reed uses raw counts from `.raw.X` for the 22 reduction-mammoplasty donors in the existing reference screen. Epithelial subtypes are pooled. Mammary fibroblasts, blood vascular endothelium, perivascular cells, mural cells, and lymphatic endothelium retain their separate author labels. Reed has no malignant epithelial comparison group in this cohort. The historical 600-UMI discrepancy mask was not applied, matching the project's baseline reference screen. [Wu atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC9044823/) · [Reed atlas](https://doi.org/10.1038/s41588-024-01688-9)
- The feature inventory uses exact gene symbols and records missing, ambiguous, and case-variant matches. Reed features are mapped by raw feature ID or the matching raw annotation. Unavailable symbols produce blank values instead of zero. The panel comprises the canonical HOXA, HOXB, HOXC, and HOXD protein-coding genes. [Primary 39-gene breast tissue profiling study](https://pubmed.ncbi.nlm.nih.gov/15756441/)
- A cell is detected when its raw gene count is at least one UMI. Detection is summarized both as the pooled percentage and as the median of donor-level percentages. Magnitude is summarized as mean raw gene UMIs across all cells, mean and median per detected cell, pooled counts per million total UMIs (CPM), and median donor pseudobulk CPM across all donors with cells in that population, including zeros.
- Donor coverage counts donors with one or more positive cells and donors with at least 10 positive cells. Paired feasibility counts donors with at least 5, 10, 20, 50, or 100 cells **in each arm** within the indicated population. This is a count-based eligibility screen before depth, annotation-state, or sample matching.
- The malignancy-specific ranking sorts by donors with at least 20 cells in each arm, then donors with at least 10 positive cells, then median donor detection percentage. The ranking measures feasibility. The heatmap displays pooled cell detection with a nonlinear color scale to keep low detection rates visible.
- Technical context uses fixed per-cell UMI bins of <1,000, 1,000–2,999, 3,000–9,999, 10,000–29,999, and ≥30,000. The depth metric subtracts the measured HOX panel's UMIs. The same output includes within-Wu tumor subtype and within-Reed enrichment protocol summaries, with cell and donor denominators. The stratified results are descriptive and do not adjust simultaneously for depth, composition, or study.

## Primary studies for the six candidates

| Gene | Experimental or human tissue evidence | Open question for the atlas analysis |
| --- | --- | --- |
| **HOXC9** | Perturbation of breast cancer cell lines increased invasion and decreased proliferation with higher HOXC9. An independent endothelial study linked HOXC9 to quiescence and reduced IL-8 signaling in endothelial and zebrafish models. | Whether malignant epithelial HOXC9 detection tracks an invasion program in the Wu donors, and whether the signal is shared with vascular or stromal cells. The endothelial mechanism and breast tumor cell phenotype come from different model systems. [Breast cancer study](https://www.jcancer.org/v07p0768.pdf) · [Endothelial study](https://pubmed.ncbi.nlm.nih.gov/21493894/) |
| **HOXC8** | A CDH11 promoter study in breast cancer cells used HOXC8 depletion and CDH11 rescue to link the axis to migration, invasion, and metastasis in experimental models. A human tumor microarray analysis supported coexpression. | Whether the same HOXC8–CDH11 relationship is detectable within malignant epithelium or other well-sampled populations in Wu. [CDH11 study](https://pubmed.ncbi.nlm.nih.gov/24810778/) |
| **HOXB7** | Breast cancer model studies support EMT and TGFβ/SMAD signaling effects, and ER-positive models support an ERα/HER2 mechanism related to endocrine resistance. | Whether naturally detected HOXB7 marks reproducible EMT or metabolic programs in this cohort. [TGFβ study](https://aacrjournals.org/cancerres/article/75/4/709/606489/HOXB7-Promotes-Malignant-Progression-by-Activating) · [ERα/HER2 study](https://aacrjournals.org/cancerdiscovery/article-abstract/5/9/944/5330) |
| **HOXB9** | A human tissue and model study found elevated expression in a subset of tumors and linked HOXB9 perturbation to EMT, angiogenesis, and lung metastasis. | Whether the relationship holds within particular Wu subtypes and across enough donors with measurable counts. [Breast cancer study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2824265/) |
| **HOXB13** | ER-positive breast cancer cell and xenograft studies linked HOXB13 to tamoxifen resistance, ERα suppression, and IL-6. Clinical research also studied the HOXB13:IL17BR ratio. | Whether HOXB13 detection tracks an epithelial program in Wu. Clinical evidence for the two-gene ratio does not validate a single-gene detection contrast. [Mechanism study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3967590/) · [Clinical ratio study](https://www.sciencedirect.com/science/article/pii/S1535610804001412) |
| **HOXD3** | A primary invasive breast cancer immunohistochemistry study associated higher HOXD3 with shorter survival. Separate endothelial experiments linked HOXD3 to an angiogenic phenotype. | Whether the breast survival association and vascular findings reflect a detectable program in any Wu lineage. They do not establish a causal mechanism in human breast tumors. [Breast tissue study](https://pubmed.ncbi.nlm.nih.gov/22935821/) · [Endothelial study](https://pubmed.ncbi.nlm.nih.gov/9314544/) |

## Outputs and reproduction

Run `& .\.venv\Scripts\python.exe -B run_hox_family_feasibility.py` from the RBIF 120 project root. The script reads the same Wu archive and Reed H5AD as the original project and writes the outputs in this directory.

- [Ranked Wu malignant epithelial feasibility](wu_malignant_epithelial_ranked.csv)
- [Six-gene comparison across populations](six_gene_comparison.csv)
- [All 39 genes by population](population_metrics.csv) and [per-donor observations](donor_metrics.csv)
- [Depth, tumor subtype, and enrichment protocol summaries](depth_and_stratum_metrics.csv)
- [Raw feature inventory](feature_inventory.csv) and [input and software provenance](provenance.json)
- [HOX detectability heatmap](hox_detectability_heatmap.png)

No differential-expression, pathway-enrichment, or other significance testing was performed as part of this 39-gene feasibility screen. The Week 6 methodology audit is a separate analysis.
