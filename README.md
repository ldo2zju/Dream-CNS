# DREAM-CNS

Analysis code for *A spatiotemporal transcriptomic atlas of laterality in the developing zebrafish head*, by Hai-Rong Pu, Zi-Xin Jin, Xiang-Bo Chen, Xiang Liu, Tao Cheng and Peng-Fei Xu. This version follows the 2 December 2026 manuscript.

The study profiles 192 zebrafish head libraries at 22, 48 and 72 hours post-fertilization. The workflow compares expression across time, anterior–posterior position and paired left–right compartments, then uses a single-cell reference to estimate composition and examine local differences within cell programs.

## Find the code for a figure

| Manuscript figure | Where to start |
|---|---|
| Fig. 1 | Sampling schematics, microscopy and image-derived profiles. See the [panel inventory](docs/panel_index.tsv) for material types. |
| Fig. 2 and Fig. S5 | [Bulk expression, PCA, paired contrasts and spatial profiles](analysis/bulk/README.md) |
| Figs. 3–4 and Figs. S6–S8 | [Fit MuSiC and map reference cells](analysis/models/README.md), then [generate trajectory, spatial and candidate panels](analysis/mapping/README.md) |
| Fig. 5 and Fig. S9 | [Dorsal habenula scores, marker overlap and replicate effects](analysis/qc_markers/README.md) |
| Figs. S1–S4 | [Library quality and regional expression grids](analysis/qc_markers/README.md) |

The [figure guide](docs/figures.md) explains the analyses. The [panel index](docs/panel_index.tsv) lists the plotting script, output filename and source table for each computational component, alongside the microscopy and illustration panels.

## Try the paired left–right comparison

From the repository root, run the example with Python 3.11 or later. It uses eight included records and Python's standard library.

```sh
python3 demo/paired_effect.py
```

In medial S1 at 72 hpf, the olfactory-bulb share of the mapped telencephalon/forebrain program is higher on the right in both replicates. The differences are **+12.4931** and **+6.5265 percentage points**, with a mean of **+9.5098** (Fig. 4B/C).

## Reproduce the manuscript analyses

1. From the manuscript release, obtain the processed input archive named `DREAM-inputs.zip`. Save it in the parent directory of the checkout. [Input data and checksums](docs/inputs.md)
2. Set up the two R 4.4.3 environments. The [environment guide](environment/README.md) gives platform specifications and commands to locate each Rscript executable.
3. From the repository root, run the commands below. Substitute your Rscript paths and use a new or empty results directory.

```sh
unzip -q ../DREAM-inputs.zip -d ..
python3 reproduce.py --data ../DREAM-inputs --out ../DREAM-results \
  --r-bulk /path/to/bulk/bin/Rscript --r-scrna /path/to/singlecell/bin/Rscript
python3 verify.py ../DREAM-results
```

The workflow verifies all 25 inputs before fitting. It writes a run log with module exit codes and elapsed times to `../DREAM-results/run_status.tsv`. The reference run used Apple Silicon macOS and required more than 1 GiB for individual single-cell arrays. The [verification guide](docs/verification.md) describes the numerical and figure checks.

To reproduce Fig. 2 and Fig. S5 on their own, use the same input directory and the bulk R environment:

```sh
python3 analysis/bulk/run.py ../DREAM-inputs ../DREAM-bulk-results /path/to/bulk/bin/Rscript
```

## Data and citation

The manuscript lists the bulk sequencing data under [GEO GSE356387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE356387). The published single-cell atlas is [Raj et al., GSE158142](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158142). The processed archive contains the count matrices, reference objects and annotations used by this code. When citing the analysis, include the manuscript and the release tag used.
