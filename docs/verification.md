# Verification

The 2 December 2026 release was run from the companion input archive into an empty results directory on macOS arm64 with the documented bulk and single-cell R environments. The four modules completed. All 25 registered analytical inputs were checksum-verified before fitting.

Run the following from the repository root after the analysis:

```sh
python3 verify.py ../DREAM-results
```

The verifier checks the numerical results in the regenerated tables and all 68 indexed computational SVG components and associated source files. The index covers the 75 lettered panels across the five main and nine supplementary figures, including imaging and composite panels. The tests also check the three S5C contrasts, the 6,989-cell trajectory, 72 evaluated and 13 retained state combinations, the nine olfactory markers, all 16 medial section means shared between Fig. 5D and E, the Fig. 5F intersection, the candidate and comparator identities in 5G, and all nine S8C correlations and their denominators. The mapping module writes its detailed SVG and source-data checks under `mapping/QA`. The reference run used the same analysis scripts and analytical inputs as this repository. The small GitHub Actions check runs the Fig. 4B/C example.

The computational exports provide the data layers used in the manuscript. Manual assembly can change label positions, spacing, typography and image crops. The Fig. 5F Venn graphic is drawn from the regenerated counts; Fig. S8A uses the 41,953 cells in the three matched reference stages.

A positive within-parent R−L effect and a positive bulk expression effect are different quantities. The paired-state screen measures a change in the reference state's share of its parent program. The bulk plots use gene expression in anatomical compartments and provide separate supporting evidence.
