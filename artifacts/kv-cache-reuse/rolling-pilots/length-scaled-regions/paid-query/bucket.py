"""Deterministic native BF16 attention via inclusive integer halfspace sums."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic").resolve()))
from terminal import _emit, _slow_coefficient

DIM = 128
STEP = 1 << 263
BOUND = 1 << 529
ZEROS = (0,)*DIM


def units(row):
    """Original finite little-endian BF16 words, in units 2^-133."""
    w = np.asarray(row)
    if w.dtype != "<u2" or w.shape != (DIM,):
        raise ValueError("expected a native 128-coordinate BF16 row")
    result = []
    for cell in w:
        x = int(cell)
        e, f = divmod(x & 32767, 128)
        if e == 255:
            raise ValueError("nonfinite BF16 operand")
        m = ((128+f) << (e-1)) if e else f
        result.append(-m if x & 32768 else m)
    return tuple(result)


def head(n, q_words, ge):
    """ge(q, T) returns an exact count and signed 128-vector in value units.
    The oracle owns and charges all backing reads. No raw keys or values enter here.
    """
    assert type(n) is int and n > 0
    q = units(q_words)
    calls = 0
    left, right = -BOUND, BOUND
    while right-left > 1:
        mid = (left+right)//2
        count, _ = ge(q, mid)
        calls += 1
        if count:
            left = mid
        else:
            right = mid
    maximum = left
    assert calls == 530
    precision = n.bit_length()+24
    total = before = 0
    prev = ZEROS
    numer = [0]*DIM
    occupied = []
    for j in range(96*precision):
        count, sums = ge(q, maximum-(j+1)*STEP+1)
        calls += 1
        assert 0 <= before <= count <= n
        if count > before:
            coeff = _slow_coefficient(-(j+1)*STEP, precision)
            assert coeff >= 0
            occupied.append((j, count-before, coeff))
            total += coeff*(count-before)
            for i in range(DIM):
                numer[i] += coeff*(int(sums[i])-int(prev[i]))
        else:
            assert sums == prev
        before, prev = count, sums
        if count == n:
            break
    assert total > 0 and occupied[0][0] == 0
    return _emit(numer, total), dict(maximum=str(maximum), calls=calls, precision=precision,
                                      bins=occupied, tail=n-before, weighted_count=hex(total))
