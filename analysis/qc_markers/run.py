"""Generate library QC, regional marker heatmaps and the dorsal habenula screen."""
import argparse
from pathlib import Path
import shutil
import subprocess

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--data", required=True, type=Path, help="Input data directory with bulk/ and markers/")
p.add_argument("--out", required=True, type=Path, help="Output directory for the requested figures")
p.add_argument("--model", type=Path, help="Model output with inputs/ and bulk_evidence/ (required for the habenula screen)")
p.add_argument("--r-bulk", default="Rscript", help="Rscript executable in the bulk RNA-seq environment")
p.add_argument("--step", choices=["all","qc","regional","habenula"], default="all")
args = p.parse_args()
data = args.data.resolve()
out = args.out.resolve()
rscript = shutil.which(args.r_bulk)
if rscript is None:
    p.error("Could not locate the executable passed to --r-bulk.")
if args.step in ("all","habenula") and args.model is None:
    p.error("--model is required for the habenula screen.")
out.mkdir(exist_ok=True,parents=True)

code = Path(__file__).resolve().parent
def execute(script, *arguments):
    print(script, flush=True)
    subprocess.run([rscript,"--vanilla",code/script,*arguments], cwd=out, check=True)

if args.step in ("all","qc"):
    execute("FigS1_library_quality.R",data,out/"FigS1")
if args.step in ("all","regional"):
    execute("FigS2-S4_regional_marker_expression.R",data,out/"FigS2-S4")
if args.step in ("all","habenula"):
    habenula = out / "Fig5"
    tables = habenula / "source_data"
    execute("Fig5D_F_habenula_scores_and_overlap.R", data, habenula, args.model.resolve())
    execute("Fig5E_compartment_scores.R", tables, habenula / "figures")
    execute("Fig5G_all_gene_MA_candidates_kctd.R", tables / "all_gene_screen.csv", habenula / "figures")
    execute("FigS9F_replicate_concordance_portrait.R", tables / "all_gene_screen.csv", out / "FigS9F")
