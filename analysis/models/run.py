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
env["DREAM_MODELS"] = str(output)
steps = [
    ("01_annotate_reference.R", args.r_scrna),
    ("02_align_gene_ids.R", args.r_scrna),
    ("03_fit_music.R", args.r_scrna),
    ("04_map_reference_cells.R", args.r_scrna),
    ("05_summarize_bulk_expression.R", args.r_bulk),
]
for script, rscript in steps:
    print(script, flush=True)
    log = logs / (Path(script).stem + ".log")
    with log.open("w") as stream:
        run = subprocess.run([shutil.which(rscript), "--vanilla", str(code / script)],
                             env=env, cwd=output, stdout=stream, stderr=subprocess.STDOUT)
    if run.returncode:
        raise SystemExit(f"{script} failed. See {log}")
