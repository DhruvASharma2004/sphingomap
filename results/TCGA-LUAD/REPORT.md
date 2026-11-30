# Sphingolipid pathway report — TCGA-LUAD

_sphingomap v0.1.0, generated 2026-11-30_

## Cohort

- Tumor samples: **517**  
- Normal samples: **59** (58 matched pairs)
- Pathway genes found: 46 (44 expressed)

## Differential expression (Welch t-test, BH FDR)

19 genes with FDR < 0.05 and |log2FC| ≥ 0.5.

- Up in tumor: SGPP2, SGPL1, ASAH2, CERS1, CERS6, SMPD4, GBA1
- Down in tumor: S1PR1, S1PR4, S1PR5, SPNS2, SGMS2, SPTLC3, ASAH1, SGMS1

![pathway](figures/pathway_map.png)

![volcano](figures/volcano.png)

| Gene | Module | log2FC | FDR |
|---|---|---:|---:|
| SGPL1 | S1P axis | +0.95 | 3.14e-51 |
| CERT1 | Ceramide transport | -0.70 | 1.83e-50 |
| S1PR1 | S1P axis | -2.95 | 6.95e-45 |
| SGMS1 | Sphingomyelin cycle | -0.82 | 4.64e-42 |
| SPNS2 | S1P axis | -1.31 | 3.38e-39 |
| ASAH1 | Ceramide catabolism | -0.96 | 4.40e-38 |
| KDSR | De novo synthesis | -0.52 | 2.10e-37 |
| SMPD4 | Sphingomyelin cycle | +0.61 | 3.38e-35 |
| S1PR4 | S1P axis | -1.90 | 1.45e-33 |
| ACER3 | Ceramide catabolism | -0.77 | 3.66e-27 |
| CERS6 | De novo synthesis | +0.78 | 1.55e-24 |
| SPTLC3 | De novo synthesis | -1.06 | 2.06e-21 |
| S1PR5 | S1P axis | -1.83 | 4.72e-20 |
| GBA1 | Glycosphingolipid branch | +0.57 | 4.72e-20 |
| SMPD1 | Sphingomyelin cycle | -0.42 | 3.03e-18 |
| SGPP2 | S1P axis | +1.45 | 4.07e-18 |
| SGMS2 | Sphingomyelin cycle | -1.26 | 2.48e-14 |
| CERS4 | De novo synthesis | -0.53 | 3.66e-12 |
| ASAH2 | Ceramide catabolism | +0.93 | 1.93e-11 |
| HEXB | Glycosphingolipid branch | -0.41 | 1.52e-07 |

## Module scores and rheostat index

Scores are mean z-scores relative to normal tissue.

| Score | Tumor − Normal | FDR |
|---|---:|---:|
| ceramide_catabolism | -1.13 | 0.00e+00 |
| rheostat_index | -1.75 | 0.00e+00 |
| sphingomyelin_cycle | -0.63 | 0.00e+00 |
| s1p_axis | -0.58 | 0.00e+00 |
| de_novo_synthesis | -0.47 | 0.00e+00 |
| glycosphingolipid_branch | -0.07 | 2.09e-01 |

![scores](figures/module_scores.png)

![heatmap](figures/heatmap.png)

## Association with pathologic stage (tumors)

| Score | n | Kruskal p | Spearman ρ | Spearman p |
|---|---:|---:|---:|---:|
| de_novo_synthesis | 509 | 0.000328 | -0.16 | 0.000261 |
| sphingomyelin_cycle | 509 | 0.155 | -0.10 | 0.0262 |
| ceramide_catabolism | 509 | 0.288 | -0.08 | 0.0723 |
| s1p_axis | 509 | 0.493 | -0.04 | 0.332 |
| glycosphingolipid_branch | 509 | 0.0981 | -0.11 | 0.0146 |
| rheostat_index | 509 | 0.754 | -0.03 | 0.475 |

## Overall survival

Median split on rheostat index: n = 504, events = 182, log-rank p = 0.639; Cox HR per unit = 0.97 (95% CI 0.86–1.10, p = 0.672).

![km](figures/km_rheostat.png)

## Caveats

- Transcript abundance is not enzyme activity or lipid level; confirm with lipidomics.
- The rheostat index is an exploratory heuristic, not a validated biomarker.
- Unpaired tests treat tumor and normal as independent; see paired columns where available.
