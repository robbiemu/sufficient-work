"""Frozen current-implementation int64 overflow witness; use --expect guard to test a repaired reader."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("packet", type=Path)
ap.add_argument("--expect", choices=("unsafe","guard"), default="unsafe")
args = ap.parse_args()
sys.path.insert(0,str(args.packet))
import physical_rows as p

dimension = 128
basis = np.eye(dimension, dtype=np.int64) * 512
widths = np.full(dimension, 2, dtype=np.int64)
words = np.zeros((129,dimension), dtype=np.uint16)
words[:128,0] = 0x4280  # +64 BF16
words[128,0] = 0x3f80   # +1 exact suffix
q_words = np.zeros((1,dimension), dtype=np.uint16)
q_words[0,0] = 0x5000   # +2^33 BF16
q = (q_words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
assert q[0,0] == 2**33
record = p.Records(basis,widths)
record.write(words[:128])
versions = {name:hashlib.sha256((args.packet/name).read_bytes()).hexdigest()
            for name in ("physical_rows.py","row_cells.py","polytope.py")}
try:
    reader = p.Reader(record,q)
    keys = p.wire.RawKeys(q,words,128)
    shift, low, winners = p.choose_pivot(keys, reader)
    page_cap = float(reader.pages[0,0])
    row_cap = float(reader.block(0)[0][0,0])
except (AssertionError, ValueError, OverflowError, ArithmeticError) as e:
    result = {"outcome":"guard","exception":type(e).__name__,"message":str(e),"versions":versions}
else:
    status = "unsafe" if winners == [128] else "guard"
    result = dict(outcome=status, page_cap=page_cap, row_cap=row_cap, winner=winners,
                  true_score=2**39 / np.sqrt(128), true_best_rows="0..127", versions=versions)
print(json.dumps(result,sort_keys=True))
assert result["outcome"] == args.expect

