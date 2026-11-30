# Sphingolipid pathway report — TCGA-BRCA

_sphingomap v0.1.0, generated 2026-11-30_

## Cohort

- Tumor samples: **1097**  
- Normal samples: **114** (114 matched pairs)
- Pathway genes found: 46 (46 expressed)

## Differential expression (Welch t-test, BH FDR)

21 genes with FDR < 0.05 and |log2FC| ≥ 0.5.

- Up in tumor: DEGS2, CERS2, SMPD2, GBA1, CERS4, CERS6, SGPL1, SMPD4
- Down in tumor: S1PR1, B4GALT6, CERS3, ACER2, SPNS2, CERT1, SPTLC3, SGMS2

![pathway](figures/pathway_map.png)

![volcano](figures/volcano.png)

| Gene | Module | log2FC | FDR |
|---|---|---:|---:|
| CERS2 | De novo synthesis | +1.18 | 4.98e-91 |
| S1PR1 | S1P axis | -2.20 | 4.15e-56 |
| GBA1 | Glycosphingolipid branch | +0.78 | 2.80e-52 |
| SMPD4 | Sphingomyelin cycle | +0.58 | 8.04e-52 |
| B4GALT6 | Glycosphingolipid branch | -1.47 | 2.65e-50 |
| SPNS2 | S1P axis | -1.15 | 1.15e-40 |
| CERT1 | Ceramide transport | -1.00 | 2.52e-39 |
| KDSR | De novo synthesis | -0.56 | 2.32e-37 |
| SGPL1 | S1P axis | +0.59 | 2.22e-36 |
| GLB1 | Glycosphingolipid branch | +0.57 | 2.22e-36 |
| SPTLC3 | De novo synthesis | -0.74 | 3.92e-35 |
| ACER2 | Ceramide catabolism | -1.17 | 6.98e-27 |
| SMPD2 | Sphingomyelin cycle | +0.79 | 2.18e-26 |
| SGPP1 | S1P axis | -0.65 | 1.78e-25 |
| B4GALT5 | Glycosphingolipid branch | -0.35 | 1.39e-22 |
| DEGS2 | De novo synthesis | +2.18 | 1.16e-19 |
| CERS3 | De novo synthesis | -1.32 | 4.84e-17 |
| SGMS2 | Sphingomyelin cycle | -0.73 | 7.78e-16 |
| CERS6 | De novo synthesis | +0.68 | 1.31e-15 |
| SGMS1 | Sphingomyelin cycle | -0.35 | 7.19e-14 |

## Module scores and rheostat index

Scores are mean z-scores relative to normal tissue.

| Score | Tumor − Normal | FDR |
|---|---:|---:|
| rheostat_index | -2.00 | 0.00e+00 |
| sphingomyelin_cycle | +0.37 | 0.00e+00 |
| ceramide_catabolism | -0.47 | 0.00e+00 |
| s1p_axis | -0.29 | 0.00e+00 |
| de_novo_synthesis | +0.21 | 2.18e-04 |
| glycosphingolipid_branch | -0.03 | 5.12e-01 |

![scores](figures/module_scores.png)

![heatmap](figures/heatmap.png)

## Association with pathologic stage (tumors)

| Score | n | Kruskal p | Spearman ρ | Spearman p |
|---|---:|---:|---:|---:|
| de_novo_synthesis | 1073 | 0.00198 | -0.00 | 0.884 |
| sphingomyelin_cycle | 1073 | 0.17 | +0.01 | 0.624 |
| ceramide_catabolism | 1073 | 0.558 | +0.02 | 0.619 |
| s1p_axis | 1073 | 0.0711 | -0.00 | 0.888 |
| glycosphingolipid_branch | 1073 | 0.47 | -0.03 | 0.304 |
| rheostat_index | 1073 | 0.535 | -0.04 | 0.244 |

## Overall survival

Median split on rheostat index: n = 1081, events = 151, log-rank p = 0.25; Cox HR per unit = 1.01 (95% CI 0.87–1.16, p = 0.943).

![km](figures/km_rheostat.png)

## Caveats

- Transcript abundance is not enzyme activity or lipid level; confirm with lipidomics.
- The rheostat index is an exploratory heuristic, not a validated biomarker.
- Unpaired tests treat tumor and normal as independent; see paired columns where available.
