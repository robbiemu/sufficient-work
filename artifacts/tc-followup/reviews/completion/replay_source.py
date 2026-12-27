"""Reproduce the complete published result in a disposable directory beside this script."""
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy

from check import grams, PROXY


def compare_sums(selection):
    sys.path.insert(0,str(selection))
    import policy

    count = 0
    for task,loss in policy.tasks():
        if int(task[-1]) < 2:
            continue
        path = selection/"grams"/f"{task}-{loss}.json.gz"
        _, table = policy.read(path)
        raw = json.loads(gzip.decompress(path.read_bytes()))
        kept = [i for i,name in enumerate(raw["groups"]) if name in PROXY]
        rest = [i for i,name in enumerate(raw["groups"]) if name not in PROXY]
        for ids, aggregate in ((range(len(table)),table.sum(0)),(kept,table[kept].sum(0)),
                               (rest,table[rest].sum(0))):
            independent, scale = grams(raw["grams"][i] for i in ids)
            for row, same in zip(aggregate,independent,strict=True):
                for a,b in zip(row,same,strict=True):
                    num,den = a.as_integer_ratio()
                    assert num*scale == b*den
            count += 1
    assert count == 144
    return count


if __name__ == "__main__":
    assert __debug__
    review = Path(__file__).resolve().parent
    selection = review.parents[1]/"selection"
    with tempfile.TemporaryDirectory(dir=review) as folder:
        target = Path(folder)/"paid.json"
        run = subprocess.run([sys.executable,"-B",str(selection/"paid.py"),str(selection/"grams"),
                              str(target)],check=True,capture_output=True,text=True)
        assert target.read_bytes() == (selection/"results/paid.json").read_bytes()
    print(f"Python {sys.version.split()[0]}, NumPy {numpy.__version__}")
    print(run.stdout,end="")
    print("Byte comparison with selection/results/paid.json passed.")
    print(f"All entries in {compare_sums(selection)} held aggregate matrices agree exactly with NumPy.")
