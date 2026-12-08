# Secondary Question Results in the Wu Tumor Microenvironment

**None of the 18 planned HOX–pathway associations passed BH q < 0.05.** The analysis directly addresses the secondary question in Wu cancer-associated fibroblasts (CAFs), blood vascular endothelium, and perivascular-like cells. It follows the [analysis plan](analysis_plan.md), written before computing the new associations.

## Donor coverage and design

| Wu population | HOX predictor | Cells | Donors with cells | Donors with ≥1 positive cell | Donors with ≥10 positive cells |
| --- | --- | ---: | ---: | ---: | ---: |
| CAFs | HOXC9 | 6,573 | 26 | 25 | 17 |
| Blood vascular endothelium | HOXB7 | 7,402 | 26 | 26 | 19 |
| Perivascular-like | HOXC9 | 5,423 | 26 | 24 | 11 |

Each population included 11 ER-positive, five HER2-positive, and ten triple-negative donors. The analysis retained donors with zero observed HOX counts. It compared continuous HOX expression and pathway scores in donor pseudobulks, using subtype-adjusted rank correlations and two-sided permutations within subtype. BH correction covered all six pathways across all three gene–population pairs. The pathway scores used 33 to 605 variable mapped genes. Neither tested HOX predictor overlapped any of the six signatures. The three lineages use the Wu authors' annotations. Lymphatic endothelium was excluded from the blood endothelial analysis. [Wu atlas methods](https://www.nature.com/articles/s41588-021-00911-1)

## Results

| Population and gene | Largest observed association in that population | Subtype-adjusted ρ | Permutation p | BH q | ρ after additional depth and cell-count adjustment | ρ across donor omissions |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| CAFs · HOXC9 | Fatty acid metabolism | +0.264 | 0.210 | 0.798 | +0.419 | +0.182 to +0.358 |
| Blood vascular endothelium · HOXB7 | Fatty acid metabolism | +0.486 | 0.0142 | 0.255 | +0.454 | +0.413 to +0.564 |
| Perivascular-like · HOXC9 | Cholesterol homeostasis | +0.233 | 0.262 | 0.798 | +0.201 | +0.151 to +0.370 |

The strongest observed association was between endothelial HOXB7 and the fatty acid metabolism score. Its sign persisted after additional adjustment for median non-HOXB7 UMI depth and cell count and after omitting each donor in turn. Its q-value of 0.255 keeps it at the level of a follow-up hypothesis. Each omission recomputed ranks and the subtype-adjusted association on the remaining donors, with the pathway scores held at their original definitions and scaling.

Effects are observational correlations in selected gene–population pairs. They can reflect cell-state composition, technical variation, or other donor characteristics. The results address coordinated expression of gene signatures. They do not measure lipid flux, membrane remodeling, or vessel function. No adipose or adipocyte annotation was found in the Wu release used here. Reed remains descriptive reference context and was not used to test associations in the tumor microenvironment. [Wu annotation inventory](wu_annotation_inventory.csv)

## Material for the report

The heatmap summarizes all 18 tests in one supporting figure. A short results paragraph can report the absence of BH-significant associations across the three lineages. The endothelial HOXB7–fatty acid result can be included as the largest observed exploratory association, with its adjusted q-value. This analysis extends the secondary question and leaves the original paired HOXB7 malignant epithelial analysis as the primary refined result.

- [Heatmap of all 18 associations](question2_association_heatmap.png)
- [Complete results and sensitivity coefficients](question2_associations.csv)
- [Donor pseudobulks and pathway scores](question2_donor_pseudobulks_and_scores.csv)
- [Module gene coverage](question2_module_coverage.csv) and [donor omissions](question2_leave_one_donor_out.csv)
- [Input fingerprints, seed, and software versions](provenance.json)

Run `& .\.venv\Scripts\python.exe -B run_question2_microenvironment.py` from the RBIF 120 project directory to reproduce the results from the original Wu archive and saved gene sets.
