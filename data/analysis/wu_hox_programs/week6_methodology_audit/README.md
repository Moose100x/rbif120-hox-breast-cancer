# RBIF 120 Week 6 Methodology Audit

The corrected preranked analysis and the maintained benchmark both identify the same five pathways as the original preranked run at BH q < 0.05. The full-cohort CAMERA analyses continue to report no pathways below that threshold. Excluding HOXB9 from its own hypoxia score leaves both donor-level tests nonsignificant.

## Preranked GSEA

The audit reproduced the original custom enrichment score (ES), normalized enrichment score (NES), p-values, BH q-values, and leading edges from the saved paired PyDESeq2 results. The ranking contains all 13,748 original finite signed Wald statistics, with no exact ties. The audit uses the ten project-prespecified Hallmark and Reactome sets from MSigDB 2026.2.Hs and preserves their mapped membership.

The original custom test divided the count of null scores at least as extreme in the observed direction, plus one, by **all** 10,000 null draws plus one. The correction divides by the number of null scores with the observed sign plus one. Holding the null draws fixed isolates the effect of changing the denominator. All ten p-values and BH q-values increased, while ES and NES stayed the same. The benchmark uses Bioconductor `fgseaSimple` 1.36.2 with 10,000 permutations, weight exponent 1, and seed 20261121. It generates its own null draws and matches every observed ES to numerical precision. Its largest absolute NES difference from the corrected custom run is 0.00693. [Original GSEA methods](https://software.broadinstitute.org/gsea/doc/subramanian_tamayo_gsea_pnas.pdf) · [Bioconductor fgsea reference](https://www.bioconductor.org/packages/release/bioc/manuals/fgsea/man/fgsea.pdf#page=12)

| Program | Original p | Corrected p | fgsea p | Original q | Corrected q | fgsea q | Custom NES | fgsea NES |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fatty acid metabolism | 0.05019 | 0.1278 | 0.1245 | 0.08366 | 0.2131 | 0.2076 | −1.1837 | −1.1856 |
| Cholesterol homeostasis | 0.1415 | 0.3418 | 0.3421 | 0.1816 | 0.4883 | 0.4887 | −1.0600 | −1.0571 |
| Phospholipid metabolism | 0.3483 | 0.5640 | 0.5493 | 0.3483 | 0.5640 | 0.5493 | +0.9566 | +0.9588 |
| Membrane trafficking | 0.1453 | 0.4959 | 0.5007 | 0.1816 | 0.5510 | 0.5493 | −0.9899 | −0.9915 |
| EMT | 0.000300 | 0.000480 | 0.000479 | 0.001000 | 0.001601 | 0.001598 | +1.6414 | +1.6357 |
| Hypoxia | 0.000100 | 0.000263 | 0.000272 | 0.000500 | 0.001317 | 0.001362 | −1.8831 | −1.8781 |
| E2F targets | 0.000100 | 0.000160 | 0.000157 | 0.000500 | 0.001317 | 0.001362 | +1.7758 | +1.7718 |
| G2M checkpoint | 0.006499 | 0.01020 | 0.009611 | 0.01300 | 0.02041 | 0.01922 | +1.4300 | +1.4271 |
| Angiogenesis | 0.2589 | 0.4668 | 0.4789 | 0.2876 | 0.5510 | 0.5493 | +0.9899 | +0.9829 |
| ECM organization | 0.004800 | 0.007557 | 0.007837 | 0.01200 | 0.01889 | 0.01922 | +1.4274 | +1.4248 |

Positive NES favors HOXB7-detected cells. Negative NES favors HOXB7-undetected cells. Both preranked methods use random gene sets, which do not preserve inter-gene correlation. EMT, E2F targets, G2M checkpoint, and ECM organization favor the detected arm, and hypoxia favors the undetected arm. Their p-values support exploratory rank enrichment. Neither full-cohort CAMERA run confirms a pathway at BH q < 0.05. [Full-precision GSEA comparison and differences](gsea_implementation_comparison.csv)

## HOXB9 and donor-level hypoxia

HOXB9 was the only one of the four tested HOX genes present in any of the ten scoring signatures. It contributed to the hypoxia score used as the outcome of its own association test. The original score averaged 192 variable mapped genes after per-gene standardization across donors. The correction multiplies that mean by 192, subtracts the HOXB9 standardized log₂(CPM+1) for that donor, and divides by 191. It preserves the original normalization and HOXB9 predictor and applies only to the HOXB9–hypoxia comparison. The shared GMT and the hypoxia scores used for the other HOX genes stay intact.

| Donor-level test | Original effect | Corrected effect | Original and corrected p | Original and corrected BH q |
| --- | ---: | ---: | ---: | ---: |
| Median-split difference in median module score | −0.02996 | −0.03317 | 0.52052 | 0.89259 |
| Continuous Spearman ρ | +0.25067 | +0.25067 | 0.28642 | 0.94132 |

Both original test families were reproduced from the saved 20-donor scores. Removing HOXB9 did not change the group-test statistic or the donor score rank order used by Spearman. The BH adjustments were recalculated over all 40 tests in each family. Both families still have 0 hits at BH q < 0.05. [Targeted comparison](hoxb9_hypoxia_comparison.csv) · [Original and corrected donor scores](hoxb9_hypoxia_donor_scores.csv)

## Leave-one-donor-out sensitivity

Each fit omits both pseudobulks from one donor, then refits normalization and the donor-blocked detected-versus-undetected contrast to 11 donor pairs. The sensitivities use the original 13,748-gene universe and 24 pseudobulks as inputs. The original count filter and matching criteria are preserved. No gene becomes all-zero in any omission.

PyDESeq2 had no FDR hits in 11 of 12 omissions. UBE2C crossed the threshold only when CID3921 was omitted (log₂ fold change +1.167, adjusted p = 0.02739). Its full-cohort log₂ fold change was +0.880 with adjusted p = 0.99982, and its fold change stayed positive in all 12 omission fits (+0.676 to +1.167). The omitted-donor Wald rankings had Spearman correlations of 0.903–0.983 with the full-cohort ranking. All genes converged for fold-change estimation in every fit. [DE summary](paired_de_leave_one_donor_out_summary.csv) · [Gene-level refits](paired_de_leave_one_donor_out_genes.csv.gz)

Both full-cohort CAMERA baselines reproduced to floating-point precision. Fixed-correlation CAMERA crossed BH q < 0.05 in 3 of 12 omissions. The per-set estimated-correlation CAMERA had 0 hits in every omission, with a minimum q of 0.0898. The full-cohort directions for all five exploratory GSEA pathways persisted under all 12 omissions in both CAMERA variants. Directional consistency and threshold sensitivity can coexist. The omission results are diagnostic and do not justify excluding a donor from the primary analysis.

| Omitted donor | Fixed-correlation CAMERA pathway | BH q within omission |
| --- | --- | ---: |
| CID3921 | Hypoxia | 0.00542 |
| CID3921 | E2F targets | 0.02039 |
| CID44971 | EMT | 0.01524 |
| CID44971 | ECM organization | 0.04660 |
| CID4530N | Hypoxia | 0.03023 |

[Full cohort and 12 CAMERA omissions](camera_leave_one_donor_out.csv)

## Reproduction

Run from the RBIF 120 project root using the existing Python environment and R with `fgsea`, `BiocParallel`, `edgeR`, and `limma`.

Rebuild the filtered HOXB7 pseudobulk count matrix locally from the original Wu data and saved matches before running the R and leave-one-donor-out steps. The published result tables and audit inputs retain the original p-values and corrected comparisons.

```powershell
& .\.venv\Scripts\python.exe -B week6_methodology_audit.py
Rscript week6_pathway_audit.R
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
& .\.venv\Scripts\python.exe -B week6_paired_de_lodo.py --workers 6
```

Outputs are separate from the original analysis files. Input SHA-256 values and Python package versions are recorded in [Python provenance](python_provenance.json), and [R session information](r_session_info.txt) records the benchmark and CAMERA package versions.
