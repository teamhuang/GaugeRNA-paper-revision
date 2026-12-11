# GaugeRNA revision | datasets and random seeds

This repository provides the GaugeRNA R package and analysis code for the December 2026 revision of *GaugeRNA: Auditing Normalization-Dependent Identifiability in RNA-seq*. The manuscript's Supplementary Software archive supplies the processed data and additional reference outputs.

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

## Install GaugeRNA

From the repository root, run `R CMD INSTALL GaugeRNA`. For all seven SEQC
workflows, install `edgeR`, `EDASeq` and `RUVSeq` from Bioconductor.
See [the package README](GaugeRNA/README.md) for the Docker recipe and usage.

## Verify Definition 2 on SEQC

Place these two files from the manuscript's Supplementary Software archive in
`data_acquisition/processed_data/`:

- `seqc_uhr_hbr.rds`
- `seqc_ercc.rds`

Run the following command from the repository root:

    Rscript revision/verify_definition2_seqc.R

The script invokes the same `compute_gis()` implementation exported by the
package. It selects 300 genes before perturbation and applies 20 Gaussian
sample-wise shifts (SD 1, seed 456), matching SEQC arm (iv). The score is the
mean per-gene sample SD of the absolute-statistic ranks. Count-based methods
reconstruct counts and refit their normalization on every draw.

[Verification results](revision/results/definition2_seqc_arm_iv.csv) compare all seven workflows with
[the archived Table 3 values](revision/results/s456f_seqc_ablation_arms.csv) at full precision. The verification
was run with R 4.3.3, edgeR 4.0.16, EDASeq 2.36.0 and RUVSeq 1.36.0.
edgeR emitted intermediate TMM NaN warnings on the reconstructed counts. All seven reported GIS values were finite and matched the archived results within numerical precision.
