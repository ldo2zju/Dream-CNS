# Library quality, regional expression and habenula candidates

Each executable accepts the data and output paths as arguments. The Python entry point runs the QC, expression-grid and habenula scripts in the bulk RNA-seq environment. The models module must first generate three gene-identity inputs and the stage-specific TMM CPM matrix used in the habenula screen.

```sh
python3 analysis/qc_markers/run.py --data DATA --out OUTPUT/qc_markers \
  --model OUTPUT/models --r-bulk /path/to/r_bulk/bin/Rscript
```

Use `--step qc` for Fig. S1, `--step regional` for Figs. S2–S4 and `--step habenula` for the habenula results. The first two steps can run independently of the fitted models.

| Panels | Inputs | Outputs, relative to the requested output directory |
|---|---|---|
| S1B–G | Six feature-count matrices and six corresponding edgeR DGEList objects in `DATA/bulk/` | `FigS1/figures/FigS1B-G_library_quality.svg`, six individually named panels in `FigS1/figures/individual_panels/`, and source tables in `FigS1/tables/` |
| S2, S3, S4 | The same expression files and the 35 regional markers specified in the script | `FigS2-S4/FigS2_22hpf_regional_markers.svg`, `FigS2-S4/FigS3_48hpf_regional_markers.svg`, `FigS2-S4/FigS4_72hpf_regional_markers.svg`; individual gene plots and `FigS2-S4/tables/neural_marker_heatmap_source_data.csv` |
| 5D/E | Shared 70-marker scores across compartments and sections | `Fig5/figures/Fig5D_region_scores.svg`, `Fig5/figures/Fig5E_spatial_score_70markers.svg`; `Fig5/source_data/sample_marker_scores.csv` and `inner_section_scores.csv` |
| 5F/G | Marker overlap and all-gene MA plot in medial S2 at 72 hpf | `Fig5/figures/`; membership and effect sizes in `Fig5/source_data/all_gene_screen.csv` |
| S9F | Replicate-specific effects of expression-eligible genes from the Fig. 5 screen | `FigS9F/FigS9F_replicate_concordance_90x86mm.svg` |

### Quantities and expected observations

* Fig. S1 summarizes 192 libraries. For each library, raw CPM > 0.25 defines detected genes. The dashed lines in the ranked displays mark medians. Expected detection at retention fraction *f* sums 1 − (1 − *f*)ᶜ over genes with count *c*. The pooled rarefaction curve and ribbon display the median and interquartile range across libraries at each fraction. Panel G uses 96 pairs matched by stage, section and compartment.
* Figs. S2–S4 each contain 35 markers × 8 sections × 4 compartments (1,120 expression estimates per stage). For each gene, the colour range spans all three stages. The displayed value is log₂ of the effective-library-size-weighted mean TMM CPM plus one.
* Fig. 5D and 5E use all 70 fixed reference markers to score 72 hpf compartments. One marker maps to two gene IDs, which are pooled for scoring. Section scores average L1 and R1 within each replicate. The two S2 scores are 0.6111 and 0.5841.
* The gene screen uses the 69 unambiguously mapped markers. It requires mean CPM ≥ 1, pooled log₂[(R1 + 0.5)/(L1 + 0.5)] ≥ 1, and positive effects in both replicates. Fig. 5F displays all 70 reference markers. Of these, 12 uniquely match a right-associated bulk gene and 58 fall outside the confirmed overlap. The latter comprise 57 uniquely matched markers and one marker (si:ch211-256e16.11) with two bulk IDs, both below the expression cutoff. The remaining 1,421 right-associated bulk genes fall outside the overlap. This overlap is an effect-size screen with direction checks and no fitted significance test.
* Fig. S1A and the HCR images in Figs. 4, 5 and S9 are experimental image panels.
