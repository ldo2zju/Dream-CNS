"""Reproduce figures 2 and S5 from the accompanying bulk input data."""
import argparse
import os
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("data", type=Path, help="directory containing the bulk/ inputs")
parser.add_argument("output", type=Path, help="new or empty module output directory")
parser.add_argument("rscript", help="Rscript in the bulk analysis environment")
args = parser.parse_args()
source = Path(__file__).resolve().parent
inputs, output = args.data.resolve(), args.output.resolve()
if not (inputs/"bulk").is_dir():
    parser.error("Expected a bulk/ folder in the data directory.")
if output.exists() and (not output.is_dir() or any(output.iterdir())):
    parser.error("Choose a new or empty module output directory.")
output.mkdir(parents=True, exist_ok=True)
scripts = [
    "Fig2ABC_S5AB_global_correlation_PCA.R",
    "Fig2E_S5D_axis_effect_ranking.R",
    "Fig2D_three_axis_gene_projection.R",
    "Fig2F_stage_AP_LR_profiles.R",
    "Fig2G_regional_expression_grids.R",
    "S5C_fit_pseudobulk_edgeR.R",
    "S5C_plot_MA_contrasts.R",
    "S5E_regional_expression_grids.R",
]
env = {**os.environ, "OPENBLAS_NUM_THREADS":"1", "OMP_NUM_THREADS":"1",
       "VECLIB_MAXIMUM_THREADS":"1", "R_DATATABLE_NUM_THREADS":"1","VROOM_THREADS":"2"}
for script in scripts:
    print(f"Running {script}", flush=True)
    subprocess.run([args.rscript,"--vanilla",str(source/script),str(inputs),str(output)],
                   env=env,cwd=output,check=True)
num_svgs = len(list((output/"figures").glob("*.svg")))
if num_svgs != 30:
    raise RuntimeError(f"Expected 30 panel SVGs; found {num_svgs}.")
