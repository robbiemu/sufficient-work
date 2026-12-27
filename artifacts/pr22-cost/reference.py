"""Independent W4A8 loss audit using the original CPU dyadic arithmetic."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if (HERE.parent / "tc-overnight").is_dir():
    sys.path.insert(0, str(HERE.parent / "tc-overnight/shared"))
import dyadic


def evaluate(wraw, xraw, tick=lambda: None):
    """Return [tile][option] pairs of exact task losses in units of 2^-532.

    Both arrays hold BF16 values in float32. Activation columns are rows of
    xraw, with the first 32 belonging to task one. Recipes are /7 then /8.
    """
    if not __debug__:
        raise RuntimeError("enable the dyadic arithmetic assertions")
    if any(a.ndim != 2 or a.dtype != np.float32 or not a.flags.c_contiguous
           for a in (wraw, xraw)):
        raise ValueError("need contiguous float32 matrices")
    m, k = wraw.shape
    if not m or not 0 < k < 1 << 30 or xraw.shape != (64, k):
        raise ValueError("incompatible or excessive dimensions")

    tick()
    x = dyadic.checked(xraw)
    qx, sx, _ = dyadic.quantize(x, 127, 127)
    table = []
    for first in range(0, m, 256):
        tick()
        w = dyadic.checked(wraw[first:first+256])
        # Each digit dot product fits exactly in binary64, including for the
        # widest map. The combined products below are arrays of Python ints.
        target, e, _ = dyadic.exact_target(w, x)
        # Two BF16 operands have product exponent at least -266. The target
        # and both decoded products share unit 2^e before squaring.
        shift = 532 + 2*e
        assert shift >= 0
        starts = np.arange(0, len(w), 64)
        tiles = [[] for _ in starts]
        for divisor in (7, 8):
            tick()
            qw, sw, _ = dyadic.quantize(w, 7, divisor)
            decoded = dyadic.decoded(qw, sw, qx, sx, e)
            rows = np.square(target - decoded).reshape(-1, 2, 32).sum(axis=2)
            sums = np.add.reduceat(rows, starts, axis=0)
            for tile, (a, b) in zip(tiles, sums, strict=True):
                tile.append((a << shift, b << shift))
        table.extend(tiles)
    return table
