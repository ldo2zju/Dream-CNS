# Whole-transcriptome spatial analyses

Reproduce Figure 2 and Supplementary Figure S5 from gene-level counts for 192 regional libraries. Each developmental stage (22, 48 and 72 hpf) has two biological replicates, eight AP sections and four LR compartments (L2, L1, R1 and R2). The paired LR direction used for scoring is right minus left.

## Run

From the root of the code release, pass the input data directory, a new or empty output directory, and the bulk environment's Rscript executable.

```sh
python3 analysis/bulk/run.py /path/to/data /path/to/results/bulk /path/to/r_bulk/bin/Rscript
```

The runner writes 30 vector panels under `figures/` and their computational source tables under `tables/`. Figure 2G and Supplementary Figure S5E have one SVG per gene. WISH microscopy for Figure 2G is supplied separately from the transcriptomic grids.

| Panels | Analysis | Selected output |
|---|---|---|
| 2A–C, S5A–B | Select the 3,000 most variable eligible genes from TMM-normalized log expression. Correlate replicate-specific section profiles, compute PCA, and assess the incremental association between PC scores and each experimental axis. | 48-by-48 correlation matrix, PCA scores, variance, 60 PC–axis tests. |
| 2D | Project genes with directionally concordant scores across both replicates on all three axes. Coordinates are winsorized, standardized and clipped to the displayed range. | 12,925 gene coordinates. |
| 2E, S5D | Score gene profiles separately by replicate. For each axis, show replicate agreement and the top 45 concordant genes per direction. | Replicate scores, ranked genes and 2,340 displayed heatmap values. |
| 2F–G | Trace six representative genes across stages, AP sections or LR compartments. Estimate their stage-specific spatial expression from both replicates using effective library sizes. | 60 displayed replicate-profile coordinates and 576 spatial grid values. |
| S5C | Fit three edgeR quasi-likelihood pseudobulk contrasts. Stage compares 72 with 22 hpf. AP compares S7–S8 with S1–S2 and LR compares right with left, each paired within stage and biological replicate. | All 72,115 tested gene–contrast combinations, adjusted P values and marked genes in the three MA plots. |
| S5E | Calculate regional expression for 12 illustrated genes using the supplied gene-symbol-level count matrix and its corresponding TMM effective library sizes. | 1,152 spatial grid values and 2,304 sample-level measurements. |

The first twelve bulk input files comprise six count tables and six matched DGEList objects in `data/bulk/`. The DGEList objects supply gene annotations and previously estimated sample-specific TMM factors for expression summaries. The S5C models calculate TMM factors again after aggregating raw counts into pseudobulks. S5E reads three additional files in `data/bulk/`: `bulk_sample_manifest.csv`, `bulk_counts_gene_symbol_collapsed.rds`, and `01_TMM_normalization_QC.csv`. Using the corresponding effective library sizes preserves the expression scale of the symbol-level grid.
