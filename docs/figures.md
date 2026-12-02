# Figure guide

This release follows the 2 December 2026 manuscript. The [panel index](panel_index.tsv) gives the plotting script, output SVG and source table for every computational component. Paths in the last two columns start at the directory passed to `--out`. For multi-gene panels each grid has its own entry. Schematics, microscopy and fluorescence profiles have separate entries with their material type. Full-paper page assembly is external to the computational workflow.

| Figure | Panels and analysis | Results directory |
|---|---|---|
| 1 | A and K show sampling and anatomical schematics. B–J use HCR, intensity profiles and image-derived annotations. | Experimental and manually assembled material |
| 2 | A–C section correlations and PCA, D three-axis projection, E replicate effects, F developmental and spatial profiles, G six regional grids paired with WISH | `bulk/figures`, `bulk/tables`; WISH from microscopy |
| 3 | A workflow schematic, B MuSiC composition, C full matched atlas and re-embedded neuronal subset, D Monocle graph, E pseudotime distributions, F reference markers, G bulk expression | `mapping/fig3`, `mapping/source_data` |
| 4 | A screening schematic, B replicate effects, C ranked candidates, D medial S1 olfactory MA plot, E/G/I/K expression grids, F/H/J/L HCR and line profiles | `mapping/fig4`, `mapping/source_data`; imaging from experiments |
| 5 | A–C and H–I HCR, D section scores, E compartment scores, F marker overlap, G all-gene medial S2 MA plot | `qc_markers/Fig5/figures`, `qc_markers/Fig5/source_data` |
| S1 | A stained sections, B–G library quality, depth, detection, rarefaction, complexity and replicate correlations | `qc_markers/FigS1` |
| S2, S3, S4 | A in each figure, regional grids for 35 markers at 22, 48 and 72 hpf, respectively | `qc_markers/FigS2-S4` |
| S5 | A–B PCA summaries, C three edgeR MA plots, D replicate-concordant ranked heatmaps, E 12 regional gene grids | `bulk/figures`, `bulk/tables` |
| S6 | A deconvolution fractions, B mapping mass by concentration tier | `mapping/FigS6` |
| S7 | A reference populations by stage in two blocks, B AP profiles in three stage-specific blocks | `mapping/FigS7-S8` |
| S8 | A nine families in the stage-matched atlas, B stage/AP/LR maps on the neuronal subset, C replicate Pearson correlations across all mapped cells | `mapping/FigS7-S8` |
| S9 | A–E and G additional HCR images, F the two replicate gene effects from the same medial S2 screen as Fig. 5F/G | `qc_markers/FigS9F`; screen in `qc_markers/Fig5/source_data` |

## Shared calculations

The model module constructs the gene-ID matrices, stage-matched MuSiC fits and cell weights. The mapping module uses these outputs for Figs. 3, 4 and S6–S8. The bulk module runs the edgeR models for S5C before drawing its MA plots. The QC/marker module builds one medial S2 screen for Figs. 5D–G and S9F. The individual module guides give the input definitions and run order.

Fig. 5D/E score 70 named marker units. One marker maps to two gene IDs, which are pooled for scoring and excluded from the gene-level intersection. Fig. 5F displays all 70 reference markers. Of these, 12 uniquely match a right-associated bulk gene and 58 fall outside the confirmed overlap. The latter comprise 57 uniquely matched markers and one marker (si:ch211-256e16.11) with two bulk IDs, both below the expression cutoff. The remaining 1,421 right-associated bulk genes fall outside the overlap. Fig. 5G shows all 32,057 genes, labels the 12 candidates and marks two kctd comparators. S9F displays replicate effects for the 17,522 genes meeting the expression cutoff. The Figs. 5G and S9F keys are also exported separately for layout.

Fig. S8A uses 41,953 cells from the three matched reference stages. Fig. S8B uses 6,989 neuronal cells. Fig. S8C uses all mapped cells at each stage (9,105, 15,558 and 17,290 cells), and reports all-compartment L–R, medial L–R and A–P agreement. Its source file contains the nine displayed values. `replicate_agreement_by_scope.csv` additionally records the neuronal-subset diagnostic.
