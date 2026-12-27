"""Build a new, verified result directory. Run from anywhere inside the original workspace."""
from pathlib import Path
import argparse
import shutil
import subprocess
import sys
import tempfile

folder = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, help="New destination, default CRC_continuous/reproduction")
args = parser.parse_args()
target = (args.output or folder/"reproduction").resolve()
if target.exists():
    parser.error("Choose an unused --output path to preserve existing results")
target.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=target.parent,prefix=".continuous-") as tmp:
    staging = Path(tmp)/"results"
    for name in ("prepare.py","analyze.R","compare.R","robustness.R","figures.R","verify.py","presentation.py"):
        tool = ["Rscript","--vanilla"] if name.endswith(".R") else [sys.executable,"-B"]
        subprocess.run([*tool,str(folder/"scripts"/name),str(staging)], cwd=folder.parent, check=True)
    shutil.rmtree(staging/"work")
    staging.rename(target)
print("Verified output:",target)
