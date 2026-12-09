"""Boundary replays on the reviewed paid reader. Accepts the repo and candidate source paths."""
import importlib.util
import math
from pathlib import Path
import sys
import warnings

import numpy as np


def load(path):
    spec = importlib.util.spec_from_file_location("dither", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    repo, source = map(Path, sys.argv[1:])
    reader = load(source)
    reader.setup(repo)
    q = np.ones((1, 128), dtype=float)
    k = np.zeros((3, 128), dtype="<u2")
    k[1, 0] = 0xc280  # BF16 -64, omitted score -64/sqrt(128).
    ids = np.array([0])
    mass = np.array([0.004])
    assert math.exp(-64 / math.sqrt(128)) < mass[0]
    chosen = reader.raw_subset(q, k, ids, 2, 3)
    seed = reader.pr.ref.seed_for(("smollm3", "example", 3, 17, 0, 2), 0)
    for case, vmax in (("all-original-values-zero", 0.), ("energy-unknown", 1.)):
        v = np.zeros_like(k)
        if vmax:
            v[1, 0] = 0x3f80
        store = reader.issuer.ValueStore(v, 2)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                state = reader.issue(q, store, ids, 2, 3, chosen, mass, seed, vmax)
        except (ZeroDivisionError, AssertionError, ValueError) as exc:
            state = f"exception {type(exc).__name__}: {exc}"
        print(case, "sparse", state)
        try:
            dense = reader.complete(q, k, v, 2, chosen, store, 128)
        except (ZeroDivisionError, AssertionError, ValueError) as exc:
            dense = f"exception {type(exc).__name__}: {exc}"
        print(case, "dense", dense)

    # Every residue is a cyclic permutation of these centered 16-bit grid points.
    u = np.arange(65536)
    target_num = 65535 - 2*u
    for residue in (0, 1, 127, 917, 32767, 32768, 65534, 65535):
        code = (residue + u) // 65536
        error_twice = 131072 * code + 65535 - 2*u - 2*residue
        assert np.array_equal(np.sort(error_twice), target_num[::-1])
    print("centered-grid residue permutations", 8, "uniform digits", len(u))

    # Two true unit weights with the same rounded code can have different decoded weights.
    assert all((x // 65536) == 0 for x in (0, 65535))
    print("same-code de-dithered endpoints", 65535/131072, -65535/131072)


if __name__ == "__main__":
    main()
