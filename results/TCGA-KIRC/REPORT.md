# Sphingolipid pathway report — TCGA-KIRC

_sphingomap v0.1.0, generated 2026-11-30_

## Cohort

- Tumor samples: **533**  
- Normal samples: **72** (72 matched pairs)
- Pathway genes found: 46 (44 expressed)

## Differential expression (Welch t-test, BH FDR)

22 genes with FDR < 0.05 and |log2FC| ≥ 0.5.

- Up in tumor: S1PR5, S1PR4, SPHK1, DEGS1, ST3GAL5, A4GALT, S1PR1, CERS1
- Down in tumor: DEGS2, SGPP1, B4GALT6, GLB1, SPHK2, SGPP2, SPNS2, SMPD1

![pathway](figures/pathway_map.png)

![volcano](figures/volcano.png)

| Gene | Module | log2FC | FDR |
|---|---|---:|---:|
| GLB1 | Glycosphingolipid branch | -1.06 | 1.16e-67 |
| SGPP1 | S1P axis | -1.35 | 2.74e-59 |
| DEGS1 | De novo synthesis | +1.16 | 1.58e-44 |
| S1PR5 | S1P axis | +2.36 | 2.69e-36 |
| SGMS1 | Sphingomyelin cycle | -0.88 | 5.49e-36 |
| B4GALT6 | Glycosphingolipid branch | -1.08 | 7.06e-36 |
| SMPD1 | Sphingomyelin cycle | -0.94 | 2.88e-35 |
| SPTLC2 | De novo synthesis | -0.90 | 1.83e-30 |
| S1PR4 | S1P axis | +1.87 | 1.72e-28 |
| SGPP2 | S1P axis | -1.01 | 1.02e-27 |
| SPNS2 | S1P axis | -1.00 | 1.81e-26 |
| ASAH1 | Ceramide catabolism | -0.82 | 2.46e-24 |
| ST3GAL5 | Glycosphingolipid branch | +0.87 | 1.24e-23 |
| DEGS2 | De novo synthesis | -2.88 | 1.39e-23 |
| SPHK2 | S1P axis | -1.01 | 5.07e-23 |
| SPTLC1 | De novo synthesis | -0.40 | 3.06e-20 |
| HEXB | Glycosphingolipid branch | +0.47 | 2.35e-19 |
| GBA1 | Glycosphingolipid branch | +0.32 | 2.98e-19 |
| SMPD4 | Sphingomyelin cycle | +0.37 | 8.36e-19 |
| SPHK1 | S1P axis | +1.66 | 4.64e-18 |

## Module scores and rheostat index

Scores are mean z-scores relative to normal tissue.

| Score | Tumor − Normal | FDR |
|---|---:|---:|
| sphingomyelin_cycle | -0.62 | 0.00e+00 |
| ceramide_catabolism | -0.75 | 0.00e+00 |
| s1p_axis | -0.33 | 0.00e+00 |
| rheostat_index | +0.33 | 1.00e-06 |
| de_novo_synthesis | -0.07 | 1.80e-01 |
| glycosphingolipid_branch | +0.04 | 5.17e-01 |

![scores](figures/module_scores.png)

![heatmap](figures/heatmap.png)

## Association with pathologic stage (tumors)

| Score | n | Kruskal p | Spearman ρ | Spearman p |
|---|---:|---:|---:|---:|
| de_novo_synthesis | 531 | 0.207 | -0.09 | 0.0359 |
| sphingomyelin_cycle | 531 | 0.00114 | +0.15 | 0.000529 |
| ceramide_catabolism | 531 | 0.000487 | -0.17 | 6.7e-05 |
| s1p_axis | 531 | 0.806 | -0.01 | 0.861 |
| glycosphingolipid_branch | 531 | 0.0617 | +0.11 | 0.0123 |
| rheostat_index | 531 | 0.00417 | -0.16 | 0.000316 |

## Overall survival

Median split on rheostat index: n = 531, events = 175, log-rank p = 0.0022; Cox HR per unit = 0.71 (95% CI 0.61–0.83, p = 2.01e-05).

![km](figures/km_rheostat.png)

## Caveats

- Transcript abundance is not enzyme activity or lipid level; confirm with lipidomics.
- The rheostat index is an exploratory heuristic, not a validated biomarker.
- Unpaired tests treat tumor and normal as independent; see paired columns where available.
