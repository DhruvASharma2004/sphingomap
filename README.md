# sphingomap

**Sphingolipid pathway expression analysis for cancer transcriptomes: tumor vs. normal, pathway scores and clinical outcome across TCGA liver, breast, kidney and lung cancer.**

[![tests](https://github.com/DhruvASharma2004/sphingomap/actions/workflows/ci.yml/badge.svg)](https://github.com/DhruvASharma2004/sphingomap/actions/workflows/ci.yml)
[![TCGA analysis](https://github.com/DhruvASharma2004/sphingomap/actions/workflows/tcga.yml/badge.svg)](https://github.com/DhruvASharma2004/sphingomap/actions/workflows/tcga.yml)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)

<p align="center"><img src="results/TCGA-LIHC/figures/pathway_map.png" width="720" alt="Sphingolipid pathway map coloured by tumor-vs-normal fold change in TCGA liver cancer"></p>

## Why

Ceramide, sphingosine‑1‑phosphate (S1P) and glycosphingolipids such as lactosylceramide are
bioactive lipids with opposing effects on cell fate: ceramide pushes cells toward growth arrest
and apoptosis, while S1P and the glycosphingolipid branch support proliferation, survival,
migration and angiogenesis. This balance, the *sphingolipid rheostat*, is a recurring theme in
cancer biology, and many of its enzymes (SPHK1, UGCG, the ceramide synthases, acid ceramidase)
are drug targets.

Lipidomics is expensive and rarely available for large cohorts, but transcriptomes are. **sphingomap**
asks a focused question of public RNA‑seq: *how is the expression of the sphingolipid machinery
re-wired in tumors, does the pattern differ between tissues, and does it track with stage or survival?*

## What it does

| Step | Method |
|---|---|
| **Curated gene sets** | 46 enzymes, transporters and receptors in 6 modules: de novo synthesis, sphingomyelin cycle, ceramide catabolism, S1P axis, glycosphingolipid (GlcCer/LacCer) branch, ceramide transport. Retired symbols (`LASS2`, `GBA`, `COL4A3BP`…) are harmonised automatically. |
| **Data access** | One command downloads TCGA expression (RSEM, log2), clinical and survival tables from the UCSC Xena hub. Any genes × samples table also works. |
| **Tumor vs. normal** | Welch's *t*‑test + Mann–Whitney U, Benjamini–Hochberg FDR; **paired** *t*/Wilcoxon on patients with matched normal tissue. |
| **Pathway scores** | Per-sample module scores (mean *z* relative to normal tissue) and a **rheostat index** = pro‑survival (S1P/GSL) minus pro‑ceramide gene score. |
| **Clinical links** | Kruskal–Wallis and Spearman trend across pathologic stage I–IV; Kaplan–Meier, log‑rank and Cox regression for overall survival. |
| **Output** | Markdown report, tidy CSVs, JSON summary, and figures: pathway map, volcano plot, clustered heatmap, score box plots, KM curves. |
| **Engineering** | Installable package + CLI, unit/integration tests, GitHub Actions CI, and a workflow that re-runs the real TCGA analysis on every change and commits the results. |

## Cohorts

| Cohort | Cancer | Report |
|---|---|---|
| TCGA-LIHC | Liver hepatocellular carcinoma | [`results/TCGA-LIHC/REPORT.md`](results/TCGA-LIHC/REPORT.md) |
| TCGA-BRCA | Breast invasive carcinoma | [`results/TCGA-BRCA/REPORT.md`](results/TCGA-BRCA/REPORT.md) |
| TCGA-KIRC | Kidney renal clear cell carcinoma | [`results/TCGA-KIRC/REPORT.md`](results/TCGA-KIRC/REPORT.md) |
| TCGA-LUAD | Lung adenocarcinoma | [`results/TCGA-LUAD/REPORT.md`](results/TCGA-LUAD/REPORT.md) |

All four have enough solid-tissue normal samples for tumor-vs-normal and matched-pair tests.
Each report is regenerated automatically by the [TCGA workflow](.github/workflows/tcga.yml).

## Results

| Cohort | Tumors | Normals (matched pairs) | Pathway genes changed* | Rheostat index, tumor vs normal | Rheostat and overall survival |
|---|---:|---:|---:|---:|---|
| Kidney (KIRC) | 533 | 72 (72) | 22 of 44 | **+0.33 SD** | **Higher index, better survival:** Cox HR 0.71 per unit (95% CI 0.61–0.83), p = 2×10⁻⁵ |
| Liver (LIHC) | 373 | 50 (50) | 24 of 45 | −0.74 SD | Not significant (Cox p = 0.12) |
| Lung (LUAD) | 517 | 59 (58) | 19 of 44 | −1.75 SD | Not significant (Cox p = 0.67) |
| Breast (BRCA) | 1,097 | 114 (114) | 21 of 46 | −2.00 SD | Not significant (Cox p = 0.94) |

\*FDR < 0.05 and |log2FC| ≥ 0.5, among expressed genes. All tumor-vs-normal rheostat shifts have FDR < 10⁻⁵.

- **The rheostat moves in different directions by tissue.** Kidney tumors shift toward the pro-survival (S1P/glycosphingolipid) side; liver, lung and breast tumors shift the other way. A single "cancer sphingolipid signature" does not hold across tissues.
- **Kidney cancer is the clearest clinical signal.** The rheostat index falls with advancing stage (Spearman ρ = −0.16, p = 0.0003), and tumors above the median live longer (log-rank p = 0.002).
- **The S1P exporter *SPNS2* is among the largest decreases in all four cancers**, and *SPTLC3* and *SGMS2* fall in liver, lung and breast.

These are transcript-level, exploratory associations; see [Limitations](#limitations).

## Quick start

```bash
git clone https://github.com/DhruvASharma2004/sphingomap.git
cd sphingomap
pip install -e .

# Real data: TCGA liver hepatocellular carcinoma (downloads from UCSC Xena)
sphingomap tcga LIHC -o results/TCGA-LIHC

# Offline demo on a synthetic TCGA-formatted cohort
sphingomap demo -o results/demo

# Your own data (genes x samples, log-scale; TCGA-style barcodes define tumor/normal)
sphingomap run -e expr.tsv -c clinical.tsv -s survival.tsv -l "My cohort" -o results/mine

# Inspect the gene sets
sphingomap genes
```

Results land in the output folder:

```
REPORT.md                    human-readable summary with figures
differential_expression.csv  per-gene log2FC, unpaired + paired tests, FDR
sample_scores.csv            module scores + rheostat index per sample
score_tumor_vs_normal.csv    module-level tumor vs normal tests
stage_association.csv        stage I-IV tests (tumors only)
summary.json                 machine-readable summary
figures/                     pathway_map, volcano, heatmap, module_scores, km_rheostat
```

**Pipeline demo (synthetic data):** the figures below come from the simulated cohort in
`sphingomap/simulate.py`, which has planted effects so you can see that the pipeline recovers them.
They are *not* biological findings.

| | |
|---|---|
| ![volcano](docs/figures/volcano.png) | ![scores](docs/figures/module_scores.png) |
| ![heatmap](docs/figures/heatmap.png) | ![km](docs/figures/km_rheostat.png) |

## Methods notes

- **Input scale.** Xena `HiSeqV2` values are log2(RSEM normalized count + 1); fold changes are differences of group means on that scale. Genes with mean log2 expression ≤ 1 in both groups are dropped before testing.
- **Sample groups.** TCGA barcode sample-type codes `01` (primary tumor) and `11` (solid tissue normal) define groups; patients with both give matched pairs.
- **Scores.** Each gene is z‑scored against the normal samples, then averaged within a module, so a score of +1 means "one normal-tissue SD above normal on average".
- **Rheostat index.** Pro-survival: SPHK1, SPHK2, S1PR1, SPNS2, UGCG, B4GALT5, B4GALT6, ACER2. Pro-ceramide: CERS2, CERS5, CERS6, SMPD1, SMPD3, SGPP1, SGPL1, GBA1. This is an exploratory, transcript-level heuristic, not a validated biomarker.
- **Survival.** Tumors are split at the median rheostat index for KM/log‑rank; Cox HR is reported per unit of the continuous index.
- **Each cohort is analysed separately**, with its own normal tissue as the reference. Scores are not directly comparable across tissues.

## Limitations

mRNA abundance does not equal enzyme activity or lipid levels; several enzymes are regulated
post‑translationally and by substrate availability. Bulk tumor RNA mixes cancer, stromal and
immune cells. Findings here are hypothesis-generating and should be followed up with
lipidomics (LC‑MS/MS, HPTLC) and functional experiments.

## Roadmap

- [ ] Cross-tissue comparison of module scores
- [ ] Subtype stratification (e.g. PAM50 for breast)
- [ ] Single-cell deconvolution of pathway expression by cell type
- [ ] Multivariable Cox models adjusting for stage and age

## Project layout

```
sphingomap/
  genesets.py   curated modules, aliases, rheostat genes, pathway layout
  io.py         Xena download, loaders, TCGA barcode parsing
  stats.py      Welch / Mann-Whitney / paired tests, BH-FDR, stage association
  scores.py     module scores and rheostat index
  survival.py   Kaplan-Meier, log-rank, Cox
  plots.py      figures
  pipeline.py   end-to-end run + Markdown report
  simulate.py   synthetic TCGA-format cohort for tests and demos
  cli.py        command-line interface
tests/          pytest suite
```

## References

- Cuvillier O. *et al.* Suppression of ceramide-mediated programmed cell death by sphingosine-1-phosphate. *Nature* 381, 800–803 (1996).
- Hannun Y. A. & Obeid L. M. Sphingolipids and their metabolism in physiology and disease. *Nat. Rev. Mol. Cell Biol.* 19, 175–191 (2018).
- Ogretmen B. Sphingolipid metabolism in cancer signalling and therapy. *Nat. Rev. Cancer* 18, 33–50 (2018).
- Weinstein J. N. *et al.* The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* 45, 1113–1120 (2013).
- Goldman M. J. *et al.* Visualizing and interpreting cancer genomics data via the Xena platform. *Nat. Biotechnol.* 38, 675–678 (2020).

## Author

**Dhruv Sharma**, M.S. Biotechnology, Johns Hopkins University. Part of [Dhruva](https://dhruvasharma2004.github.io/dhruva/), a set of free, open-source life-science tools.

MIT licensed. Data from TCGA via UCSC Xena are subject to their respective terms of use.
