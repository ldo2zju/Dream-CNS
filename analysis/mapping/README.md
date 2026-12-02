# Neural reference states, paired LR effects and manuscript figures

Run after the deconvolution and mapping models. The script uses the model outputs, the original atlas UMAP and the supplied stage-matched single-cell reference. It fits the neuronal trajectory and learns fine-state reference markers during this run.

```sh
python3 analysis/mapping/run.py --data /path/to/DREAM-inputs \
  --models /path/to/results/models --out /path/to/results/mapping \
  --r-bulk /path/to/bulk/Rscript --r-scrna /path/to/scrna/Rscript
```

| Manuscript display | Analysis | Output |
|---|---|---|
| Fig. 3B–F | 01 fits the Monocle3 graph on the neuronal reference. 02 renders per-replicate MuSiC family fractions, the three matched stages in atlas coordinates, the weighted neuronal UMAP, the graph, known states and marker expression. | fig3/, source_data/fig3/, trajectory/ |
| Fig. 4B–C | 03 screens paired R−L effects within preselected neural programs. Fine-state support is the fraction of its parent program's mapped mass. Effects are calculated separately by replicate, stage, AP section and inner/outer pair. Bulk evidence for a reference state comes from its reference markers in the same comparison. | fig4/, source_data/fig4_BC/ |
| Fig. 3G and Fig. 4D, E, G, I, K | 04 records gene identity and feature use. 05 draws the neural bulk expression heatmap, olfactory candidate MA plot and four regional expression maps. | fig3/, fig4/, source_data/fig3_G/, source_data/fig4_bulk/ |
| Fig. S6 | 06 exports sample-level MuSiC composition and the absolute mapping mass by confidence tier. | FigS6/ |
| Figs. S7–S8 | 07 exports the replicate-resolved stage and AP inventories, atlas context, neuronal stage/AP/LR projections and replicate agreement. | FigS7-S8/ |
| Main-figure numerical checks | 08 reads SVGs and source data. It checks gene identity, plotted values, transforms, dimensions and the links between the MA panel and the four expression maps. | QA/exported_panel_delivery_checks.csv |

**Trajectory.** The neuronal graph is learned from expression in 6,989 stage-matched atlas cells. Known cell-state categories are used for interpretation, and early annotated progenitors orient the pseudotime origin. The 13 prespecified marker genes are excluded from graph learning; Fig. 3F displays eight of them. The three numbered graph junctions are chosen near local pseudotime values 0.25, 0.50 and 0.75. The reference data give a Kendall correlation of approximately 0.5783 between the known neuronal state ranks and pseudotime.

**Paired screen.** The two replicate effects must have matching signs, an absolute difference of at least 0.01 each, mean abundance of at least 0.02 and a smaller/larger absolute effect ratio of at least 0.25. This rule is applied first to program fractions and then to state fractions within qualifying programs. With the supplied data, 32 of 496 parent combinations qualify, 72 state combinations are evaluated, 15 pass the within-parent rule, and 13 retain at least one directionally supported bulk marker. The 72 hpf S1 inner olfactory-bulb candidate has nine distinct marker genes. Nested state fractions, cell weights and bulk gene effects have different denominators. The original measurements remain the paired bulk compartments.

The stage-matched atlas view and the neuronal subset embedding use different coordinates. The latter is recomputed from expression. Microscopy panels and the dorsal habenula comparisons belong to the corresponding experimental and QC/marker modules.
