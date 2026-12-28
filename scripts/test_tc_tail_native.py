"""Check the native front end, independently of elimination and prefix validity."""
import json
import random
import sys

import numpy as np
from tc_tail_native import contract, load


def lift(array):
    ratios = [[x.as_integer_ratio() for x in row] for row in array.tolist()]
    scale = max(d for row in ratios for _, d in row)
    return [[n*(scale//d) for n, d in row] for row in ratios], scale.bit_length()-1


def reference(x, raw, prefix):
    a, sx = lift(x)
    b, sb = lift(raw)
    q = prefix.tolist()
    p, d = len(q[0]), len(a[0])
    peaks = [max(map(abs, row)) or 1 for row in b]
    energy = sum(z*z for row in a for z in row)
    gram, cross = [], []
    for j in range(p, d):
        t = [sum(row[j]*row[k] for row in a) for k in range(j+1)]
        gram.append(t[p:])
        cross.append([sum(t[k]*(peak*c[k]-3*r[k]) for k in range(p))
                      for r, c, peak in zip(b, q, peaks, strict=True)])
    return energy, gram, cross, [row[p:] for row in b], peaks, sx, sb


def check(lib):
    if not __debug__:
        raise RuntimeError("enable Python assertions")
    seed = 531827
    rng = random.Random(seed)
    passed = refused = 0
    largest = smallest = 0

    def compare(x, b, q):
        nonlocal passed, largest, smallest
        expected = reference(x, b, q)
        *values, meta = contract(lib, x, b, q)
        assert (*values, meta["x_shift"], meta["raw_shift"]) == expected
        n, d = x.shape
        m, p = q.shape
        w = d-p
        assert meta["scratch_bytes"] == 8*(n+m)*d + 16*d
        assert meta["output_bytes"] == 8 + 8*m*(w+1) + 16*(1+w*(w+1)//2+2*w*m)
        for row in values[2]:
            largest = max(largest, max(row))
            smallest = min(smallest, min(row))
        passed += 1

    def reject(x, b, q):
        nonlocal refused
        try:
            contract(lib, x, b, q)
        except ValueError:
            refused += 1
        else:
            raise AssertionError("unsupported input accepted")

    def f(a):
        return np.array(a, np.float32)

    def i(a):
        return np.array(a, np.int8)

    def bits(a):
        return np.array(a, np.uint32).view(np.float32)

    hi, peak = 2**52 - 2**28, 2**31 - 2**7
    compare(f([[3, 1]]), f([[169, 180]]), i([[3]]))
    compare(f([[hi, -hi], [3, 5]]), f([[-peak, peak], [peak, -peak], [0, 0]]),
            i([[3], [-3], [0]]))
    assert largest.bit_length() > 128 and smallest.bit_length() > 128
    compare(bits([[1, 0x80000001, 0x7fffff, 0x800000, 0x80000000]]),
            bits([[2, 0x80000004, 0x807ffffe, 0x80800000, 0]]), i([[-3]]))
    compare(f([[2**-51, 1, -1, 0]]), f([[2**-30, 1, -1, 0]]), i([[]]))
    compare(f([[1]]), f([[-0.0], [0.0]]), i([[], []]))
    compare(f([[hi, -hi]]*1024), f([[peak, -peak]]), i([[-3]]))
    compare(f([[hi]*1024]), f([[-peak]*1024]), i([[3]*1020]))
    compare(f([[hi, -hi]]), f([[peak, -peak]]*1024), i([[-3]]*1024))

    def float_rows(rows, d, span):
        # Within one bank, bound exponent spread to keep every lifted value legal.
        start = rng.randint(0, 150-span)
        def word():
            e = rng.randint(start, start+span)
            return rng.getrandbits(1) << 31 | e << 23 | rng.getrandbits(23)
        return bits([[word() for _ in range(d)] for _ in range(rows)])

    for _ in range(96):
        d = rng.randrange(1, 15)
        x = float_rows(rng.randrange(1, 6), d, 28)
        b = float_rows(rng.randrange(1, 6), d, 7)
        for w in range(1, min(4, d)+1):
            q = i([[rng.randint(-3, 3) for _ in range(d-w)] for _ in b])
            compare(x, b, q)

    x, b, q = f([[1, 0]]), f([[0, 1]]), i([[1]])
    for bad in (np.inf, -np.inf, np.nan, 2**52, -2**52):
        reject(f([[1, bad]]), b, q)
    for bad in (np.inf, -np.inf, np.nan, 2**31, -2**31):
        reject(x, f([[1, bad]]), q)
    reject(f([[1, 2**-52]]), b, q)
    reject(x, f([[1, 2**-31]]), q)
    reject(bits([[1, 0x7f7fffff]]), b, q)
    reject(f([[-0., 0]]), b, q)
    for code in (-128, -4, 4, 127):
        reject(x, b, i([[code]]))
    reject(x[:, ::-1], b, q)
    reject(x, b[:, ::-1], q)
    reject(x, b, q.astype(np.uint8))
    reject(x.astype(np.float64), b, q)
    reject(x, b.astype(np.dtype("f4").newbyteorder("S")), q)
    reject(x.tolist(), b, q)
    reject(x.ravel(), b, q)
    reject(x[:0], b, q)
    reject(x, b[:0], q[:0])
    reject(x, f([[1]]), q)
    reject(x, b, i([[1, 2]]))
    reject(f([[1]*5]), f([[1]*5]), i([[]]))
    reject(f([[1]*1025]), f([[1]*1025]), i([[1]*1024]))
    reject(f([[1, 0]]*1025), b, q)
    reject(x, f([[1, 0]]*1025), i([[0]]*1025))
    return dict(seed=seed, comparisons=passed, rejected=refused,
                max_positive_cross_bits=largest.bit_length(),
                max_negative_cross_bits=smallest.bit_length())


if __name__ == "__main__":
    print(json.dumps(check(load(sys.argv[1])), sort_keys=True))
