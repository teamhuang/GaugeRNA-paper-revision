# GaugeRNA revision | datasets and random seeds

This repository documents the data accession and random seeds for the December 2026 revision of *GaugeRNA: Auditing Normalization-Dependent Identifiability in RNA-seq*. The analysis files referenced below are distributed with the manuscript's Supplementary Software archive.

## SEQC reference data

Use [GEO GSE47774](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47774) for the SEQC/MAQC-III RNA-seq benchmark. The revised analysis uses the 34,335-gene count matrix for 160 UHR/HBR libraries (80 per condition), with columns matched to the archived GEO sample metadata. Figure 2A–B uses the observed count matrix. The main GIS benchmark uses a separate, generated series of sample-wise perturbations.

## Random seeds by analysis

| Analysis | Seed | Script or output in the supplementary materials |
| --- | --- | --- |
| SEQC variance decomposition and fitted offsets | Deterministic | `reproduce_seqc_panels.R`; Figure 2A–B |
| SEQC perturbations, four-arm ablation and draw-count sensitivity | `456` | `revision/seqc_ablation_final.R` |
| SEQC alternative perturbation distributions | `456` | `revision/seqc_stream_robustness.R`; Supplementary Table 12 |
| SEQC split-sample analysis | `2024` for allocation; `456` for perturbations | `revision/seqc_split_resume.R`; Table 4 |
| SEQC bootstrap confidence intervals | `2026` | `revision/seqc_ablation_final.R`; Figure 3A and Supplementary Table 3 |
| Nested SEQC library subsets | `20261210` for subset ordering; `456` for the full-library perturbation stream | `reproduce_figure_4c.R`; Figure 4C |
| Five simulation scenarios | `20261210` | `reproduce_figure_5.py`; Figure 5, Supplementary Table 5 and Supplementary Figures 6–9 |
| SEQC flow-cell and centring analyses | `456` for perturbations | `reproduce_seqc_panels.R`; Supplementary Figures 1, 5 and 10 |
| GSE77288 iPSC comparison and replicate sensitivity | `42` for perturbations; `7` for gene-label permutations | `revision/gse77288_batch_overlap.R`; Figure 6A and Supplementary Table 13 |
| GSE77288 quality summaries and log contrasts | Deterministic | `reproduce_corrected_panels.py`; Supplementary Figures 11–12 |
| GSE77288 ComBat comparison | `42` in the archived analysis | `benchmarks/results_v2/p1_batch_effect.rds`; Figure 6C–D and Supplementary Table 10 |
| SEQC runtime and memory benchmark | `456` for matched perturbations | `reproduce_corrected_panels.py`; Supplementary Figure 17 |

Supplementary Table 9 records the inputs, outputs and seeds for each analysis. The same seed value can be used by separate scripts, such as `20261210` for both the SEQC subset ordering and the Figure 5 simulations.
