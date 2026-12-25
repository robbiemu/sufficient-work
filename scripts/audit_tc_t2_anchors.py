#!/usr/bin/env python3
"""Upper bound coverage of any single small-displacement anchor on a pinned head."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from replay_tc_t2_certified import digest, load_kernel, logits, max_norm, trace_data


def separate(x, w, lib, probes=128, block=32):
    # Necessary test for a common anchor: range(W (x−x')) ≤ 1. Using only
    # the first few head rows relaxes this. Floor the computed sample logits
    # on a fine lattice to keep the pair comparisons entirely integral.
    z, error = logits(lib, "fp64", w[:probes], x, max_norm(w[:probes]))
    scale = 1 << 20
    if error.max()*scale > 1 or np.abs(z).max() >= 1 << 30:
        raise ArithmeticError("need a finer head computation or coarser grid")
    code = np.floor(z*scale).astype(np.int64)
    n = len(x)
    neighbors = np.zeros(n, dtype=int)
    identical = np.zeros(n, dtype=int)
    survivors = []
    # Four individual true logits contribute. For each, its scaled true
    # value minus the floor is in [-1,2]. A signed range loses at most 6.
    minimum = None
    for lo in range(0, n, block):
        diff = code[lo:lo+block, None] - code[None]
        span = diff.max(axis=2) - diff.min(axis=2)
        uncertain = span <= scale+6
        neighbors[lo:lo+block] = uncertain.sum(axis=1)
        for i, j in zip(*np.nonzero(uncertain), strict=True):
            if np.array_equal(x[lo+i], x[j]):
                identical[lo+i] += 1
            elif lo+i < j:
                survivors.append((lo+i, j))
        distinct = span[~uncertain]
        if distinct.size:
            value = int(distinct.min())-6
            minimum = value if minimum is None else min(value, minimum)
    # Refine just the surviving distinct pairs using the full coordinate
    # ranges in the actual displacement test. Every nonzero binary32 value
    # is at least 2^-32 in magnitude, so scaling by 2^55 is exact.
    if survivors:
        def exact(a):
            return list(map(int, np.ldexp(a.astype(np.float64), 55)))
        ranges = [a-b for a, b in zip(exact(w.max(axis=0)), exact(w.min(axis=0)), strict=True)]
        distances = []
        for i, j in survivors:
            d = sum(g*abs(a-b) for g, a, b in zip(ranges, exact(x[i]), exact(x[j]), strict=True))
            distances.append(d)
            if d > 1 << 110:
                neighbors[i] -= 1
                neighbors[j] -= 1
    # Every set served by one anchor is a clique. Its size is at most
    # the largest closed neighborhood and at least one duplicate group
    # is geometrically feasible by choosing the common feature itself.
    return dict(probes=len(w[:probes]), scale=scale, max_logit_radius=float(error.max()),
                min_certified_separation_units=minimum, pairs=n*(n-1)//2,
                exact_refinements=len(survivors), min_distance_units=min(distances) if survivors else None,
                distance_scale=1 << 110,
                possible_pairs=int(neighbors.sum()-n)//2, duplicate_pairs=int(identical.sum()-n)//2,
                max_group_lower=int(identical.max()), max_group_upper=int(neighbors.max()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, nargs="+", required=True)
    parser.add_argument("--lib", type=Path, required=True)
    args = parser.parse_args()
    lib = load_kernel(args.lib)
    for path in args.trace:
        (w, x, *_), meta = trace_data(path)
        start = perf_counter()
        result = separate(x, w, lib)
        print(json.dumps(dict(trace=path.name, input_sha256=meta["input_sha256"], candidates=len(x),
                              script_sha256=digest(Path(__file__)), kernel_binary=digest(args.lib),
                              seconds=perf_counter()-start, **result)), flush=True)
        del w, x


if __name__ == "__main__":
    main()
