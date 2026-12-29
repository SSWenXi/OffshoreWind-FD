"""Run the public numerical checks in separate processes with one BLAS thread."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name] = "1"

parser = argparse.ArgumentParser()
parser.add_argument("--repeat", type=int, default=1, help="timing trials per method and grid")
parser.add_argument("--case22", action="store_true", help="only the independent coupled 22 MW calculation")
parser.add_argument("--plots", action="store_true", help="also redraw the 41 case overview plots")
args = parser.parse_args()
if args.repeat < 1:
    parser.error("repeat must be positive")


def run(script, *flags):
    print("\nRunning", script, *flags, flush=True)
    subprocess.run([sys.executable, str(root / script), *flags], check=True)


if args.case22:
    run("iteration.py")
    sys.exit(0)

run("../verify.py")
run("sampling.py")
run("rotor.py")
run("drag.py")
run("iteration.py")
run("solve.py", "--coarse", "--repeat", str(args.repeat))
run("solve.py", "--repeat", str(args.repeat))
run("response.py")
if args.plots:
    run("plots.py")
print("Checks passed. See method/results.")
