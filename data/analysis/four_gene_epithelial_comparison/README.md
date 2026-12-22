# Four-gene epithelial expression comparison

This opening figure compares Wu malignant epithelial cells from 20 donors with Reed reduction-mammoplasty epithelium from 22 donors. It uses the original four HOX candidates. Each point represents one donor, with expression measured as log2(CPM + 1). CPM is calculated from the summed gene counts and total raw UMIs in that donor's epithelial pseudobulk. The bars show medians on the plotted scale. A donor is counted as detected when at least one cell has at least one raw UMI for that gene. The two atlases pool their respective epithelial annotations. Tissue status and atlas are confounded, and the comparison is descriptive.

The expression and detection values were already available in the [feasibility donor table](../hox_family_feasibility/donor_metrics.csv). The new [donor table](donor_expression_and_detection.csv), [cohort summary](cohort_summary.csv), and [slide figure](four_gene_epithelial_comparison.png) filter to Wu malignant_epithelial and Reed epithelial_all for the four genes. The cohort summary reports raw CPM medians and quartiles and detection counts. Those medians and counts were checked against the [saved population results](../hox_family_feasibility/population_metrics.csv).

## Paired comparison within Wu

The [paired figure](wu_paired_epithelial_comparison.png) compares malignant and normal-labeled epithelium from the same Wu donors. Both populations come from the Wu tumor atlas. Eleven donors contributed both populations. Eight passed the library thresholds in both populations, with at least 20 total cells and 20,000 non-HOX UMIs per pseudobulk. These thresholds match the existing expanded screen's library-quality criteria. Here, groups are defined by epithelial annotation and paired by donor.

Expression uses the same log2(CPM + 1) measure as the cross-atlas figure, with total raw pseudobulk UMIs as the CPM denominator. The paired effect is malignant minus normal-labeled expression for each donor. The two-sided exact sign test uses the number of positive and negative differences, drops zero differences, and tests whether the two directions are equally frequent among non-tied pairs. Benjamini–Hochberg correction covers the four prespecified genes. Detection counts are descriptive.

HOXB7 expression was higher in malignant epithelium in six of eight donors, with a median paired difference of +1.174 log2(CPM + 1) units. HOXB13 was higher in six donors, lower in one, and tied in one. None of the four genes passed BH q < 0.05 (all q = 0.375). The eight-pair sample and the ties limit test resolution. Differences in the mixture of epithelial states can contribute to the observed expression differences. Reed provides external nonmalignant context in the separate cross-atlas figure.

- [Donor eligibility and library counts](wu_paired_donor_eligibility.csv)
- [Paired donor expression and detection](wu_paired_donor_expression.csv)
- [Gene-level summaries and tests](wu_paired_gene_summary.csv)
- [Reproduction script](build_wu_paired_comparison.py), run with the project Python environment

## Cell composition of the original HOXB7 donor groups

Page 2 of the [combined PDF](RBIF%20120%20Four-Gene%20Epithelial%20Comparison.pdf) shows captured-cell composition for each of the 20 Wu donors in the original median split. Group assignment uses malignant epithelial HOXB7 log2(CPM + 1), with values above the original median of 3.77698 assigned to the high group. Within each donor, the denominator is all observed cells in the nine major Wu annotations. This uses the observed counts before filtering for the expanded association analysis.

The median donor T-cell-group share was 33.5% for HOXB7-high and 10.4% for HOXB7-low. This major Wu annotation includes NK and NKT cells. All three HER2-positive donors were in the high group. The proportions describe the cells captured in the profiled samples.

- [Slide-ready composition figure](wu_hoxb7_high_low_cell_composition.png)
- [Donor-level counts and percentages](wu_hoxb7_high_low_donor_composition.csv)
- [Median proportions by group](wu_hoxb7_high_low_composition_medians.csv)
- [Reproduction script](build_wu_hoxb7_composition.py)

## HOXB7 cell state and pathway results

Page 4 of the [combined PDF](RBIF%20120%20Four-Gene%20Epithelial%20Comparison.pdf) summarizes the saved 2,164 cell pairs from 12 Wu donors. A pair shares its donor and annotated epithelial state and meets the ±0.05 log2 UMI depth caliper, calculated excluding HOXB7. The [paired DE state counts](../wu_hox_programs/wu_hoxb7_paired_pseudobulk_de_donor_state_cell_counts.csv) give equal counts between detection groups within each donor and state, including 329 cells per group labeled Cancer Cycling. State counts sum to the [paired sample metadata](../wu_hox_programs/wu_hoxb7_paired_pseudobulk_de_sample_metadata.csv).

The pathway table highlights the two cell-cycle programs from the ten prespecified signatures. E2F targets and G2M checkpoint favored HOXB7-detected cells in corrected preranked GSEA. Neither passed BH q < 0.05 in either full-cohort CAMERA fit. The pathway tests pooled the matched epithelial states. See the [Week 6 audit](../wu_hox_programs/week6_methodology_audit/README.md#preranked-gsea), [slide PNG](wu_hoxb7_matched_cell_state.png), and [reproduction script](build_wu_hoxb7_cell_state.py).

Backup pages 10 and 11 bring in the paired HOXB7 differential-expression plot and the corrected ten-pathway GSEA and CAMERA comparison from pages 5 and 6 of the [Week 6 deck](../RBIF%20120%20Week%206%20Main%20Results%20Figures%20and%20Tables.pdf). These give the gene-level result and full pathway context before the four-gene matching feasibility and HOXB13 follow-up.

Backup page 12 brings forward the Week 4 slide 10 enrichment plot using the corrected Week 6 q-values. The Week 4 slide 9 summary is covered by the matched cell-state slide on page 4. Use the [corrected HOXB7 enrichment PNG](wu_hoxb7_corrected_preranked_gsea_enrichment.png) alongside the full pathway table.

## Microenvironment and closing pathway figures

Page 6 of the combined PDF illustrates two lipid-program associations from the [expanded Wu testing family](../question2_expanded/tested_associations.csv). It displays the subtype-adjusted correlation and the correlation after technical and cell-state adjustment. The connecting segment shows the change between those two estimates. The two examples shared the lowest global BH q (0.05233) among the 1,570 tests. See the [slide PNG](wu_microenvironment_lipid_associations.png) and [reproduction script](build_wu_microenvironment_slide.py).

Page 7 reuses the corrected four-gene pathway heatmap from page 2 of the [Week 6 deck](../RBIF%20120%20Week%206%20Main%20Results%20Figures%20and%20Tables.pdf). It shows the malignant epithelial donor-level median-split and continuous associations, with the corrected HOXB9 hypoxia score. Neither panel had a BH-significant association.

## Matched feasibility across the four original genes

The [matching summary](matching_feasibility/matching_summary.csv) evaluates whether the slide 11 paired workflow can be extended to HOXB9, HOXB13, and HOXD3. For each predictor, the [script](../../../run_four_gene_matching_feasibility.py) first required at least 20 detected and 20 undetected cells within a Wu malignant epithelial donor. It used the original one-to-one matching algorithm within each donor and epithelial state, with a 0.05 log2 UMI caliper after subtracting the predictor gene's own counts from each cell's total. It verified the regenerated HOXB7 pair identities against the original saved matches.

The summary reports both donors with any match and those retaining at least 20 matched cell pairs. Pair totals include all matched donors. Every matched donor retained at least 20 pairs. Page 3 of the combined PDF presents the results as a [slide-ready table](wu_four_gene_matching_feasibility_table.png). See the [donor screening counts](matching_feasibility/matching_by_donor.csv) and [matched cell pairs](matching_feasibility/matched_cell_pairs.csv). These are feasibility measures for a later pseudobulk analysis.

HOXB13 was carried forward into a separate [exploratory paired analysis](hoxb13_paired_exploratory/README.md) using the nine retained donors and the same ten pathways. Backup page 13 and main-talk page 5 show the [ten-pathway summary table](hoxb13_paired_exploratory/hoxb13_pathway_summary_table.png) and the [corrected GSEA enrichment plot](hoxb13_paired_exploratory/hoxb13_preranked_gsea_enrichment.png).

## Wrap-up

The original donor-level heatmap yielded no BH-significant associations. The matched HOXB13 analysis yielded an exploratory fatty acid metabolism signal that was sensitive to how CAMERA handled inter-gene correlation (estimated-correlation BH q = 0.17).

## Presentation order

The seven main-talk slides come first in the combined PDF. Six backup figures and tables follow under their own bookmark.

1. Show the four-gene paired Wu expression and detection comparison, with the Wu–Reed comparison as external context.
2. Compare the cell composition of the original Wu HOXB7-high and HOXB7-low donor groups. The [donor pseudobulks](../wu_hox_programs/wu_hox_donor_pseudobulk.csv) define the median split used in the [original tests](../wu_hox_programs/wu_hox_high_low_results.csv). The [expanded donor QC ledger](../question2_expanded/donor_qc.csv) contains observed cell counts by [author-defined major annotation](../question2_expanded/population_inventory.csv). A descriptive check used all observed major-population counts, including QC-excluded counts, and zero-filled unobserved lineages. With 10 donors per group, the median donor share in the Wu T-cell major annotation was 33.5% in the high group and 10.4% in the low group. The median malignant epithelial share was 26.0% and 31.9%, respectively. The high group contained 5 ER-positive, 3 HER2-positive, and 2 triple-negative donors. The low group contained 4 ER-positive and 6 triple-negative donors. These are captured-cell proportions and the subtype imbalance limits interpretation. No formal composition test was run. The existing detected-versus-undetected matched balance outputs address the cell-state comparison below.
3. Present the within-donor HOXB7-detected versus undetected analysis. The [matching summary](../wu_hox_programs/wu_hoxb7_donor_state_matching_summary.csv) documents matching on epithelial state and depth. The [paired sample metadata](../wu_hox_programs/wu_hoxb7_paired_pseudobulk_de_sample_metadata.csv) describe the 24 pseudobulks from 12 donors. The [Week 6 audit](../wu_hox_programs/week6_methodology_audit/README.md) reports the corrected exploratory cell-cycle findings and the full-cohort CAMERA check.
4. Close with the four-gene, ten-pathway heatmap in the [Week 6 figures deck](../RBIF%20120%20Week%206%20Main%20Results%20Figures%20and%20Tables.pdf). Neither Wu malignant epithelial panel had an association pass BH correction. For the microenvironment aim, the [expanded screen](../question2_expanded/README.md#leading-exploratory-patterns) highlights an exploratory blood endothelial HOXD9 and fatty acid metabolism association (24 donors, rho 0.756, global BH q 0.05233). The 39-gene detectability heatmap fits in backup, with row-wise z-scoring reserved for that display.
