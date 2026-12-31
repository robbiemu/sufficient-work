"""Finite checks for ratios.md and information.md. Python 3.10+.

The projector uses only scale and edge flags. The separate cover check
adds test flags on a restricted witness family, without errors. Both
use reduced parameters and designated measurements only. No compiler or
asymptotic mixing claim. All checks are exact, with rounding for display.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import sqrt


R, L = 8, 1024  # tau = 1/L. Store entries, scales and signed grid points in ticks.
SCALES = (L//R, L//4, L//2, L)


def flag(magnitude, threshold, gray):
    return magnitude > threshold if gray else magnitude >= 2*threshold


@cache
def clear(a, b, gray):
    # Both signs on the entire nonzero grid for (a - lambda*b)/2.
    return tuple(k for k in range(-L, L+1)
                 if k and not flag(abs(L*a-k*b), 2*L, gray))


@cache
def reciprocal(c):
    # Degree 17. Telescoping gives c*p(c) = 1 - product(1-c/j, j=1..18).
    p = F()
    for j in range(18, 0, -1):
        p = (1 + (j-c)*p)/j
    return p


@cache
def ratio(left, right, direct, reverse):
    total = 0
    counts = []
    for i, j in product(range(3), repeat=2):
        weight = (left[i]-left[i+1])*(right[j]-right[j+1])
        if weight:
            offers = [F(k, L) for k in direct if k % (L//SCALES[j]) == 0]
            offers += [F(L, k) for k in reverse if k % (L//SCALES[i]) == 0]
            counts.append(len(offers))
            total += weight*sum(offers)*reciprocal(len(offers))
    return total, counts


def projector(gray, corrupt):
    # Two copies of a 32-vector, 28 XOR shifts. The 3/16 sites may go
    # either way at 1/R. Zero and 1/16 are always inactive.
    x = [a*L//16 for a in (8, -12, 16, -4, 3, 0, 1, -16)]*8
    m = len(x)
    shifts = [h for h in range(m) if (h & (h >> 1) & 21).bit_count() % 2]
    degree = len(shifts)
    assert degree == 28
    bits = [tuple(flag(abs(a), s, gray) for s in SCALES) for a in x]
    assert sum(b[0] for b in bits) == 40 + 8*gray
    assert not clear(x[0], x[3], gray)  # One order alone misses -2.
    assert -L//2 in clear(x[3], x[0], gray)
    if corrupt:
        bits[2] = (True, False, True, False)  # One forced scale bit flipped.

    def readings(i, j):
        ks = clear(x[i], x[j], gray)
        if corrupt and (i, j) == (3, 0):
            assert 12 not in ks
            return ks + (12,)  # One spurious clear, shared by both orders.
        return ks

    columns = [[] for _ in x]
    energy = 0
    for i, a in enumerate(x):
        for h in shifts:
            j = i ^ h
            r, counts = ratio(bits[i], bits[j], readings(i, j), readings(j, i))
            if not corrupt or {i, j}.isdisjoint((0, 2, 3)):
                if bits[i][0] and bits[j][0]:
                    assert len(counts) == 1 and 2 <= counts[0] <= 4
                    assert abs(r-F(a, x[j])) < F(6, 1000)
                else:
                    assert not counts and r == 0
            if (i, j) == (0, 3):
                assert r > 2*R if corrupt else abs(r+2) < F(1, 100)
            energy += r*r
            if r:
                columns[j].append((i, max(-2*R, min(2*R, r))))
    # Sparse two-step paths. Keep B *unclipped*, even on corrupted edges.
    B = F(energy, m*degree)
    gram = [[0]*m for _ in x]
    for column in columns:
        for (i, a), (j, b) in product(column, repeat=2):
            gram[i][j] += a*b
    norm2 = sum(a*a for a in x)
    err2 = sum((gram[i][j]/(degree**2*B)-F(x[i]*x[j], norm2))**2
               for i, j in product(range(m), repeat=2))
    assert err2 < F(7, 10)**2
    print("gray set, corrupted, B, projector Frobenius error",
          gray, corrupt, round(float(B), 6), round(sqrt(err2), 6))


def cover():
    # d=16, b=1/2. Witnesses have eight arbitrary leading signs and
    # eight zeros. The test is two copies of raw W8 times the signed
    # prefix, divided by 8, hence boxed on all 2^16 tables.
    rows = [sum(1 << j for j in range(8) if (i & j).bit_count() % 2)
            for i in range(8)]

    @cache
    def chains(raw):
        # One designated copy per depth, independent gray choices.
        return tuple(product(*[{flag(raw*L, 8*s, g) for g in (False, True)}
                                for s in (1 << j for j in range(11))]))

    # Adjacent unit sites on a path give forced disagreement bits at
    # lambda=1. The edge word fixes the witness up to sign in this family.
    paths = defaultdict(set)
    for v in range(256):
        paths[(v ^ (v >> 1)) & 127].add(v)
    assert all(paths[(v ^ (v >> 1)) & 127] == {v, v ^ 255} for v in range(256))
    # t is the witness XOR the hidden prefix. The last eight signs are free.
    # Additional copies can repeat these choices and cannot increase coverage.
    compatible = defaultdict(set)
    for t in range(256):
        values = [abs(8-2*(r ^ t).bit_count()) for r in rows]*2
        for word in product(*(chains(v) for v in values)):
            compatible[word].add(t)
    assert Counter(map(len, compatible.values())) == {2: 8, 8: 14, 16: 32}
    # No class contains a one-sign flip. Every prefix sign must be read
    # for a deterministic full reply. For edges alone, any fixed v works.
    assert all(t ^ (1 << j) not in group for group in compatible.values()
               for t in group for j in range(8))
    # A largest class consists of single flips of the all-plus word
    # and their reversals. Translate by Walsh rows, with or without
    # flipping the first sign, to attain the counting lower bound.
    target = {t for t in range(256) if t.bit_count() in (1, 7)}
    assert target in compatible.values()
    masks = [r ^ bit for r in rows for bit in (0, 1)]
    assert Counter(t ^ v for t in target for v in masks) == Counter(range(256))
    print("max tables per edge word, per full word, optimal cover",
          2**16, 256*len(target), len(masks))


if __name__ == "__main__":
    assert all(j*reciprocal(j) == 1 for j in range(1, 19))
    for gray, corrupt in product((False, True), repeat=2):
        projector(gray, corrupt)
    cover()
