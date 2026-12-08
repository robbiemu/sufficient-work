"""Tiny-score example for two frozen, independently valid rank policies."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pilot", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    sys.path.insert(0, str(args.pilot))
    from rank_runs import RankRuns
    from scaled_audit import ranked
    m = 8192
    k = np.zeros((m, 128), dtype="<u2")
    k[m//2:, 0] = 0x3f80
    q = np.zeros((4, 128))
    q[:, 0] = 2.**-60
    snapshot = np.frombuffer(ranked(k, m, [q])[0], dtype="<u4")
    store = RankRuns([q, q])
    store.append(k, m)
    run = np.frombuffer(store.read(0)[0], dtype="<u4")
    assert np.array_equal(snapshot, np.arange(m//2))
    assert np.array_equal(run, np.arange(m//2, m))
    args.out.write_text(json.dumps(dict(pool=m, score_difference=2.**-60,
        snapshot_first_and_last=snapshot[[0, -1]].tolist(), runs_first_and_last=run[[0, -1]].tolist(),
        common_ids=len(np.intersect1d(snapshot, run))), indent=2) + "\n")


if __name__ == "__main__":
    main()
