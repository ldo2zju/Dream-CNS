"""Run the manuscript analysis with explicit input, output and R environments."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--data", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
parser.add_argument("--r-scrna", required=True)
parser.add_argument("--r-bulk", required=True)
parser.add_argument("--models", required=True, type=Path)
args = parser.parse_args()
code = Path(__file__).resolve().parent
data = args.data.resolve()
output = args.out.resolve()
if not (data / "reference").is_dir() or not (data / "bulk").is_dir():
    parser.error("Expected reference and bulk subdirectories under --data")
if output.exists() and (not output.is_dir() or any(output.iterdir())):
    parser.error("Choose a new or empty output directory.")
for name in (args.r_bulk, args.r_scrna):
    if not shutil.which(name):
        parser.error(f"Rscript executable unavailable: {name}")
output.mkdir(parents=True, exist_ok=True)
logs = output / "logs"
logs.mkdir()
env = os.environ.copy()
env.update(DREAM_DATA_ROOT=str(data), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", VROOM_THREADS="2")
models = args.models.resolve()
if not (models / "bulk_evidence" / "01_TMM_CPM_by_gene_id.rds").is_file():
    parser.error("Model outputs must be built first.")
env.update(DREAM_MODELS=str(models), DREAM_PANEL_RESULTS=str(output))
steps = [
    ("01_fit_neuronal_trajectory.R", args.r_scrna),
    ("02_plot_fig3_composition_and_trajectory.R", args.r_bulk),
    ("03_screen_fig4_paired_states.R", args.r_scrna),
    ("04_identify_bulk_marker_features.R", args.r_bulk),
    ("05_plot_fig3g_fig4_bulk_expression.R", args.r_bulk),
    ("06_plot_figs6_deconvolution_and_capacity.R", args.r_bulk),
    ("07_plot_figs7_s8_state_inventories.R", args.r_bulk),
    ("08_validate_figure_source_data.R", args.r_bulk),
]
for script, rscript in steps:
    print(script, flush=True)
    log = logs / (Path(script).stem + ".log")
    with log.open("w") as stream:
        run = subprocess.run([shutil.which(rscript), "--vanilla", str(code / script)],
                             env=env, cwd=output, stdout=stream, stderr=subprocess.STDOUT)
    if run.returncode:
        raise SystemExit(f"{script} failed. See {log}")
