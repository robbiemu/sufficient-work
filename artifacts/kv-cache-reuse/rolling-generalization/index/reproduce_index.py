"""CPU-only reproduction from complete capture directories, run at the repository root."""
import argparse
import os
from pathlib import Path
import subprocess
import sys


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("captures",type=Path,help="parent containing qwen2/, qwen3/, smollm3/")
    p.add_argument("output",type=Path,help="destination for independent receipts")
    p.add_argument("--available",action="store_true",help="summarize only already completed cells")
    p.add_argument("--historical",type=Path,help="optional seventh-panel BF16 capture directory")
    p.add_argument("--rolling-receipts",type=Path,help="optional all-layer rolling holdout receipt directory")
    a=p.parse_args()
    root=Path(__file__).resolve().parent
    a.output.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    for k in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
        env[k]="1"
    def run(name,*args):
        subprocess.run([sys.executable,"-B",str(root/name),*map(str,args)],check=True,env=env)
    if a.historical:
        run("replay_index.py",a.output/"historical.json.gz","--old",a.historical)
    captures=a.captures.resolve()
    out=a.output.resolve()
    rows=out/"rows"
    run("run_batch.py",captures,rows)
    strict=[] if a.available else ["--require-complete"]
    run("summarize_index.py",rows,out/"summary.json.gz",*strict)
    run("check_pivots.py",captures,rows,out/"funded-pivots.json.gz")
    run("run_paid_controls.py",captures,rows,out)
    run("transferred_bands.py",captures,rows,out/"bands")
    run("run_seed_check.py",captures,rows,out/"seed_check")
    run("summarize_controls.py",out,out/"controls-summary.json.gz",*strict)
    if a.rolling_receipts:
        run("compare_rolling_keys.py",rows,a.rolling_receipts,out/"rolling-keys.json.gz",*strict)
    if not a.available:
        run("render_results.py",out)


if __name__=="__main__":
    main()
