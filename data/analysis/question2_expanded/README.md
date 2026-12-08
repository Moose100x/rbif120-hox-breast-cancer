# Expanded Wu HOX Microenvironment Results

**None of the 1,570 prespecified tumor microenvironment comparisons passed BH q < 0.05.** The smallest BH q was 0.05233, shared by six comparisons. The smallest dependence-sensitive Benjamini–Yekutieli q was 0.41534. The original 18-test Question 2 analysis and this expanded screen are separate exploratory testing families, each with its own BH correction. Neither family reported a BH-significant association. The original malignant epithelial analysis remains separate as well. [Original 18-test Question 2 analysis](../question2_microenvironment/README.md)

## Inventory and eligibility

The Wu release provides 87 author-defined labels across the major, minor, and subset levels. The inventory adds a blood endothelial pool that excludes LYVE1 lymphatic cells, plus an explicit unavailable row for adipose-associated cells. Across those 89 inventory rows, 66 have distinct observed cell memberships, 22 are exact aliases, and one is unavailable. Forty observed populations meet the population-level donor and subtype criteria. Thirty-four tumor microenvironment populations contribute tests, and two epithelial populations contribute descriptive estimates. A population can pass library and donor quality checks while having no HOX gene with adequate coverage.

| Major compartment | Tested populations | Tested comparisons |
| --- | ---: | ---: |
| Cancer-associated fibroblasts | 5 | 534 |
| Endothelial, including the blood pool | 5 | 522 |
| Myeloid | 6 | 90 |
| Perivascular-like | 4 | 270 |
| Plasmablasts | 1 | 6 |
| T-cell major group, including NK and NKT annotations | 13 | 148 |
| **Total** | **34** | **1,570** |

The screen evaluated all 39 canonical HOX genes and tested 27 at least once. The 210 epithelial context estimates cover pooled malignant epithelium and the Cancer Cycling state. They carry effect estimates without inferential p- or q-values. The B-cell populations contributed no eligible gene–pathway combinations. The LYVE1 lymphatic group is observed, but zero donors met the pseudobulk quality and subtype requirements. No matching adipose-associated annotation was present. These are eligibility or annotation findings and should be distinguished from nonsignificant tests. [Wu atlas](https://www.nature.com/articles/s41588-021-00911-1)

The [analysis plan](analysis_plan.md) and [frozen manifest](frozen_manifest.json) specify the donor quality requirements, HOX variability and coverage checks, pathway gene coverage, and the full testing family. The manifest was created before computing associations. The minimum 20 cells applies to the **entire donor pseudobulk**, with no detected-versus-undetected split.

## Leading exploratory patterns

The following six comparisons share the smallest BH q (0.05233). They are ordered by nominal permutation p. The broader endothelial group and the blood endothelial pool share cells, so their similar HOXD9 estimates describe overlapping populations.

| Population | HOX | Program | Donors | Primary ρ | Nominal p | ρ after technical adjustment | ρ after technical and state adjustment |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Macrophage | HOXB6 | Phospholipid metabolism | 25 | 0.765 | 0.00006 | 0.328 | 0.305 |
| Blood vascular endothelium | HOXD9 | Fatty acid metabolism | 24 | 0.756 | 0.00011 | 0.635 | 0.488 |
| Perivascular-like | HOXA1 | Phospholipid metabolism | 23 | 0.768 | 0.00017 | 0.619 | 0.620 |
| Broad endothelium | HOXD9 | Fatty acid metabolism | 24 | 0.752 | 0.00019 | 0.620 | 0.487 |
| Myeloid | HOXB4 | Fatty acid metabolism | 26 | 0.683 | 0.00020 | 0.680 | 0.675 |
| Macrophage | HOXB6 | Membrane trafficking | 25 | 0.737 | 0.00020 | 0.297 | 0.268 |

All six stayed positive in every donor omission. In the descriptive sensitivity fits, macrophage HOXB6 effects attenuated considerably after accounting for depth, cell count, mitochondrial fraction, and cell-state composition. The myeloid HOXB4 association was similar under those adjustments. Blood endothelial HOXD9 and perivascular HOXA1 retained positive effects after both technical and state adjustments. Across the full family, 344 effects changed sign after technical adjustment and 422 had omission ranges that crossed zero. The smallest nominal p-values come from few extreme Monte Carlo draws, so near-threshold ranks and q-values warrant caution.

The earlier endothelial **HOXB7–fatty acid metabolism** lead remained positive in the expanded screen (24 retained donors, ρ = 0.450, BH q = 0.300). It attenuated to ρ = 0.128 after technical and state adjustment. **HOXB2–ECM organization** was estimable in CAFs, blood vascular endothelium, and perivascular-like cells. The primary correlations were 0.119, 0.209, and 0.159, respectively, and all had BH q ≥ 0.660. These estimates do not constitute formal differences between populations.

Pathway scores are transcriptional proxies. The study is observational, and residual confounding and conditionally exchangeable donors within subtype remain considerations for interpreting the results. Correlation, even when stable across the sensitivity checks, does not establish a HOX-driven pathway mechanism.

## Files and reproduction

- [All tested and excluded comparisons](all_comparisons.csv), [tested results](tested_associations.csv), and [untested comparisons and reasons](untested_comparisons.csv)
- [Full population inventory](population_inventory.csv), [donor quality ledger](donor_qc.csv), [gene eligibility](gene_eligibility.csv), and [pathway coverage and eligibility](pathway_eligibility.csv)
- [Frozen comparison manifest](comparison_manifest.csv)
- [Bookmarked population and cross-population heatmaps](expanded_HOX_heatmaps.pdf), [plot population key](plot_population_key.csv), and [cross-population comparison table](cross_population_comparison.csv)

The heatmaps show the same 39 genes across six programs for each adequately sampled population. Cross-population pages align the same gene and program where at least two tumor microenvironment estimates are available. Colored tiles show estimable correlations. Light gray marks ineligibility, darker gray marks unavailable measurements, and a dagger marks epithelial context. The tables retain nominal permutation p-values, global BH and BY q-values, and the sensitivity coefficients.

To reproduce from source, use a separate project checkout with the [Wu archive and licensed GMT supplied locally](../../../README.md#data). In that copy, rename the published `frozen_manifest.json` to `frozen_manifest.published.json` before running `prepare`. The command protects an existing frozen manifest against replacement. The prepared donor-score intermediate stays local and is generated by `prepare`. Before testing, compare the regenerated eligibility and prepared-input hashes with the published manifest using the recorded Windows software versions. The `associate` step checks the plan, prepared inputs, and original 18-test result hashes against the newly frozen manifest.

```powershell
& .\.venv\Scripts\python.exe -B run_expanded_question2.py prepare
& .\.venv\Scripts\python.exe -B run_expanded_question2.py associate
& .\.venv\Scripts\python.exe -B plot_expanded_question2.py
```
