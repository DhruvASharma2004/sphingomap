# Sphingolipid pathway report — TCGA-LIHC

_sphingomap v0.1.0, generated 2026-11-30_

## Cohort

- Tumor samples: **373**  
- Normal samples: **50** (50 matched pairs)
- Pathway genes found: 46 (45 expressed)

## Differential expression (Welch t-test, BH FDR)

24 genes with FDR < 0.05 and |log2FC| ≥ 0.5.

- Up in tumor: CERS1, GBA1, GLA, SPHK1, A4GALT, CERS5, SMPD4, SMPD2
- Down in tumor: SMPD3, SGMS2, ACER2, SPTLC3, SPNS2, KDSR, SGPP1, UGCG

![pathway](figures/pathway_map.png)

![volcano](figures/volcano.png)

| Gene | Module | log2FC | FDR |
|---|---|---:|---:|
| GBA1 | Glycosphingolipid branch | +1.26 | 1.27e-61 |
| SMPD4 | Sphingomyelin cycle | +0.62 | 3.57e-45 |
| GLA | Glycosphingolipid branch | +1.04 | 1.38e-24 |
| SMPD3 | Sphingomyelin cycle | -2.33 | 2.95e-22 |
| SGPP1 | S1P axis | -0.85 | 1.79e-21 |
| KDSR | De novo synthesis | -0.90 | 1.10e-20 |
| SMPD1 | Sphingomyelin cycle | -0.71 | 6.39e-18 |
| CERT1 | Ceramide transport | -0.58 | 7.58e-18 |
| SPTLC3 | De novo synthesis | -1.07 | 1.25e-17 |
| CERS1 | De novo synthesis | +1.61 | 8.20e-17 |
| CERS5 | De novo synthesis | +0.64 | 8.06e-16 |
| SPNS2 | S1P axis | -0.97 | 3.04e-14 |
| SMPD2 | Sphingomyelin cycle | +0.56 | 3.20e-13 |
| GBA2 | Glycosphingolipid branch | +0.53 | 7.22e-13 |
| DEGS1 | De novo synthesis | +0.43 | 2.57e-12 |
| HEXB | Glycosphingolipid branch | +0.38 | 2.16e-11 |
| SGMS2 | Sphingomyelin cycle | -1.46 | 3.67e-11 |
| S1PR1 | S1P axis | -0.69 | 4.97e-10 |
| ACER2 | Ceramide catabolism | -1.10 | 4.97e-10 |
| HEXA | Glycosphingolipid branch | +0.38 | 1.76e-09 |

## Module scores and rheostat index

Scores are mean z-scores relative to normal tissue.

| Score | Tumor − Normal | FDR |
|---|---:|---:|
| glycosphingolipid_branch | +1.01 | 0.00e+00 |
| s1p_axis | -0.68 | 0.00e+00 |
| rheostat_index | -0.74 | 0.00e+00 |
| ceramide_catabolism | -0.57 | 0.00e+00 |
| sphingomyelin_cycle | -0.14 | 2.55e-02 |
| de_novo_synthesis | +0.05 | 4.42e-01 |

![scores](figures/module_scores.png)

![heatmap](figures/heatmap.png)

## Association with pathologic stage (tumors)

| Score | n | Kruskal p | Spearman ρ | Spearman p |
|---|---:|---:|---:|---:|
| de_novo_synthesis | 349 | 0.0533 | +0.14 | 0.00987 |
| sphingomyelin_cycle | 349 | 0.305 | +0.09 | 0.107 |
| ceramide_catabolism | 349 | 0.78 | +0.04 | 0.514 |
| s1p_axis | 349 | 0.224 | +0.01 | 0.839 |
| glycosphingolipid_branch | 349 | 0.0713 | +0.07 | 0.192 |
| rheostat_index | 349 | 0.522 | -0.04 | 0.43 |

## Overall survival

Median split on rheostat index: n = 367, events = 130, log-rank p = 0.172; Cox HR per unit = 0.88 (95% CI 0.74–1.03, p = 0.115).

![km](figures/km_rheostat.png)

## Caveats

- Transcript abundance is not enzyme activity or lipid level; confirm with lipidomics.
- The rheostat index is an exploratory heuristic, not a validated biomarker.
- Unpaired tests treat tumor and normal as independent; see paired columns where available.
