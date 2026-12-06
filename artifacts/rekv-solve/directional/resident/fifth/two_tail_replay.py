"""Replay the guarded reader with at most two ranked post-cover entries."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import swap_replay


def main():
    full_rank = swap_replay.proposal

    def shorter(ids, gain, need):
        order = full_rank(ids,gain,need)
        need = need.astype(np.float32)
        if (need>0).sum()<=1:
            return order
        size = len(swap_replay.build_seed(gain,need))
        prefix = order[:size+2]
        return np.r_[prefix,ids[~np.isin(ids,prefix)]]

    swap_replay.proposal = shorter
    try:
        swap_replay.main()
    finally:
        swap_replay.proposal = full_rank


if __name__=="__main__":
    main()
