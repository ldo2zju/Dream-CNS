# Analytical inputs

The manuscript release uses the processed archive `DREAM-inputs.zip` (138,783,222 bytes). From the GitHub repository, open **Releases**, select the tag for the manuscript version, and download the archive under **Assets**. Keep the archive and the unpacked `DREAM-inputs/` directory next to your repository checkout.

From the repository root on macOS, verify the archive before extraction:

```sh
expected=$(cut -d " " -f 1 docs/DREAM-inputs.sha256)
printf "%s  %s\n" "$expected" ../DREAM-inputs.zip | shasum -a 256 -c -
```

The full workflow also checks the size and SHA-256 of each of the 25 files against the [input manifest](input_files.tsv) before fitting models. The companion archive includes the same manifest.

| Folder | Contents and use |
|---|---|
| bulk | Six gene-ID count matrices and their six edgeR DGEList objects. The sample manifest identifies all 192 libraries. The symbol-collapsed matrix and its matching effective library sizes reproduce the Figure S5E estimator. |
| reference | Processed reference expression, cell and cluster annotations, feature-name crosswalk, stage-matched cells in the original atlas UMAP coordinates, annotation adjustments, broad-program grouping, bulk gene annotations and library QC covariates used to set mapping capacities. |
| markers | Reference marker definitions for the dorsal habenula regional scoring and paired candidate screen. |

The study's bulk experiments span 22, 48 and 72 hours post-fertilization. Each stage has two biological replicates, eight anterior–posterior sections and four compartments (L2, L1, R1, R2). The stage-matched single-cell reference comes from the Raj et al. zebrafish atlas. Its reference objects and coordinates in this bundle are processed analysis inputs. The bulk experiment, curated annotation rules and calculated weights are part of the present study. [Atlas publication](https://doi.org/10.1016/j.neuron.2020.09.023) · [Atlas accession GSE158142](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158142).

The input matrices start after read alignment and counting. The release covers the computational panels. Representative HCR and WISH microscopy, intensity profiles extracted from microscope images, and final figure layouts have separate experimental source materials.

Bulk stages 22, 48 and 72 hpf use reference stages 24 hpf, 2 dpf and 3 dpf, respectively (201 stage-specific clusters, 41,953 cells). Figure 3C1 and Figure S8A display those cells in the existing atlas embedding. The feature-name dictionary covers the 23,049 rows of the supplied expression matrix.
