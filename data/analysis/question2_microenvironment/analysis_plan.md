# Secondary Question Analysis Plan

This plan was written before calculating the new associations. The question is whether HOX expression covaries with lipid, membrane, or remodeling transcriptional programs in selected Wu tumor microenvironment populations.

| Population | Predictor | Reason to examine it |
| --- | --- | --- |
| Cancer-associated fibroblasts (CAFs) | HOXC9 | Broad donor coverage in the saved screen and a separate proliferation–invasion rationale from breast cancer models. |
| Blood vascular endothelium | HOXB7 | Donor coverage in the saved screen and continuity with the malignant epithelial analysis. Exclude the LYVE1 lymphatic annotation to match the family screen. |
| Perivascular-like cells | HOXC9 | Available donor coverage for a second stromal lineage and a direct comparison of the same HOX predictor across two lineages. |

Use six previously specified pathway signatures for each pair: fatty acid metabolism, cholesterol homeostasis, phospholipid metabolism, membrane trafficking, extracellular matrix organization, and angiogenesis. These scores represent transcriptional programs. They do not measure pathway activity or vascular function directly.

Aggregate raw Wu counts separately for each donor and population using the existing release labels. Include all donors with the annotated population, with zero observed HOX counts retained. Require at least ten donors with at least ten HOX-positive cells per population before interpreting the planned tests. Tabulate cells, UMI depth, and donor coverage. Inspect the author annotations for an adipose or adipocyte population. Reed remains descriptive reference context.

Normalize each donor pseudobulk by total UMI count to counts per million and use log₂(CPM+1). For each program, exclude both tested HOX genes from score membership where present, standardize each variable mapped gene across donors within population, and average its standardized expression across the set. Require at least ten variable members. Preserve the source gene set file.

For each of the 18 planned tests, correlate the ranks of HOX pseudobulk expression and the program score after centering ranks within clinical subtype. Obtain a two-sided p-value by comparing the observed absolute correlation with 99,999 random permutations of the predictor ranks within subtype. Use seed 20261208 and BH correction across the 18 tests together. Donor is the unit of replication. The permutation test assumes exchangeability within subtype under the null. Because donors recur across lineages and pathways overlap, the tests can be dependent. Report the whole testing family.

Sensitivity summaries give the unadjusted Spearman correlation, the subtype-adjusted rank correlation with additional adjustment for ranked donor median non-predictor UMI depth and cell count, and the range when each donor is omitted and ranks recomputed on the remaining donors. Sensitivity coefficients are descriptive. Subtype stratification limits one source of confounding. Residual technical effects, cell-state composition, and the observational design limit biological interpretation.
