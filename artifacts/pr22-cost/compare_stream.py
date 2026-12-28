"""Characterize an interrupted capture. Release counts and errors, no input values."""
from hashlib import sha256
from pathlib import Path
import json
import sys

from night_guard import poll
from overlap import fingerprint
from stream_capture import write_json


def distances(x, y):
    import numpy as np
    assert x.shape == y.shape and x.dtype == y.dtype
    if x.dtype == np.uint16:
        def unpack(a):
            return (a.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
        x, y = unpack(x), unpack(y)
    a, b = float((x*x).sum()), float((y*y).sum())
    delta = x-y
    squ = float((delta*delta).sum())
    return dict(elements=x.size, different=int(np.count_nonzero(delta)),
                max_abs=float(np.max(np.abs(delta))), relative_l2=(squ/a)**0.5 if a else None,
                cosine=float((x*y).sum()/(a*b)**0.5) if a and b else None)


def compare(left, right, name):
    import numpy as np
    folder = Path("inputs")/f".{left}.stream"
    prev = json.loads((folder/"progress.json").read_bytes())
    state = prev["state"]
    assert fingerprint(state) == prev["sha256"]
    rhs = Path("receipts")/(right+".json")
    ref = json.loads(rhs.read_bytes())
    path = Path("inputs")/(right+".npz")
    rows = {}
    with np.load(folder/f"slot{state['done']%2}.npz", allow_pickle=False) as old, np.load(
            path, allow_pickle=False) as new:
        for k, d in state["banks"].items():
            poll()
            a, b = old[k], new[k]
            assert sha256(a).hexdigest() == d and sha256(b).hexdigest() == ref["banks"][k]
            row = rows[k] = distances(a,b)
            assert (row["different"] == 0) == (d == ref["banks"][k])
    data = dict(a=left,b=right,previous=prev, receipt=sha256(rhs.read_bytes()).hexdigest(),rows=rows)
    print("counts", len(rows), sum(r["different"] for r in rows.values()),
          sum(r["elements"] for r in rows.values()), max(r["relative_l2"] for r in rows.values()))
    for k in ("b00_qkv","b00_o","b00_gate_up","b00_down",max(rows,key=lambda s:rows[s]["relative_l2"])):
        if k in rows:
            print(k, rows[k])
    poll(force=True)
    write_json(Path("receipts",name+".json"),data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    poll(force=True)
    compare(*sys.argv[1:])
