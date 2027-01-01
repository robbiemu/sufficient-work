"""Reproduce the six row-memory trials. Use NumPy 2 and enable assertions."""

from fractions import Fraction
from math import isqrt

import numpy as np

from adaptive_check import adversary, signed_walsh, template
from triple_checks import Products, pairs, peak, twisted


def build(A):
    n = A.n
    k = n.bit_length() - 1
    h = isqrt(n - 1) + 1
    assert n == 1 << k
    code = np.zeros(n, dtype=np.int64)
    idx = np.arange(n)
    y = A(np.ones(n, dtype=np.int64))
    old, lengths = [], []
    for t in range(k + 1):
        p = int(abs(y).argmax())
        row = A.line(p)
        if t:
            code += (row * base < 0) << (t - 1)
        else:
            base = row
        old.append(p)
        b = base * A(y.clip(-h, h), tr=True)
        order = np.lexsort((idx, b, code))
        counts = np.bincount(code, minlength=1 << t)
        ends = counts.cumsum()
        starts = ends - counts
        rank = idx - starts[code[order]]
        z = np.zeros(n, dtype=np.int64)
        if (counts == 1).all():
            z = base * pairs(code)
        else:
            use = rank < 2 * (counts[code[order]] // 2)
            I = order[use]
            z[I] = base[I] * template(rank[use])
        y = A(z)
        if (counts == 1).all():
            assert peak(y[old]) <= 2*h
        else:
            assert peak(y[old]) == 0
        mass = int(z @ z)
        peak0 = peak(y)
        if mass == 0:
            break
        length = Fraction(n * mass, max(n, peak0**2))
        lengths.append(length)
        if peak0 <= 2 * h:
            break
    print(A.name, n, "first and best squared lengths", lengths[0], max(lengths))
    return max(lengths)


def examples():
    for n in (16, 2**16):
        idx = np.arange(n)
        q = 2 * (idx // 2) + (template(idx) < 0)
        yield Products("trap", n, signed_walsh(q, np.ones_like(idx))), n // 4, 3, 4
    for s in (4, 8):
        sigma = np.ones((s, 4096), dtype=np.int64)
        if s == 4:
            sigma[3] = pairs(np.arange(4096))
            sigma[3, :1536] = 1
        else:
            sigma[6] = pairs(np.arange(4096))
            sigma[3] = pairs(np.arange(4096) % 16)
            sigma[3, 8:16] *= -1
        expected = Fraction(16384, 9) if s == 4 else Fraction(22282240, 10443)
        k = sigma.size.bit_length() - 1
        yield Products("twist" + str(s), sigma.size, twisted(sigma)), expected, k + 2, 2*k + 2
    for n, length in [(2**18, 2), (2**16, 16)]:
        apply, _ = adversary(n, length)
        k = n.bit_length() - 1
        yield Products("preset" + str(length), n, apply), n, k + 2, 2*k + 2


if __name__ == "__main__":
    for A, expected, f, t in examples():
        result = build(A)
        assert result == expected
        A.report([f, t, 0, 0])
