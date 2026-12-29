"""Run python3 -B artifacts/hs-transcripts/transcript_check.py.

Integer Walsh sums and depth checks. Logarithms and score comparisons use
binary64. The two width-1024 completion tests use fixed example masks.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import cosh, fsum, isclose, log, prod, sqrt, tanh
from pathlib import Path
from random import Random


def chi(p, j):
    return (-1)**((p & j).bit_count() % 2)


def walsh(values):
    a = list(values)
    step = 1
    while step < len(a):
        for i in range(len(a)):
            if not i & step:
                x, y = a[i], a[i + step]
                a[i], a[i + step] = x + y, x - y
        step *= 2
    return a


def peak(values):
    return max(map(abs, walsh(values)))


def check_pairs():
    peaks = []
    for s in product((-1, 1), repeat=8):
        worst = max(peak(s[i ^ order[i//2]] for i in range(8))
                    for order in product((0, 1), repeat=4))
        pairs = list(zip(s[::2], s[1::2]))
        assert worst == max(peak(x+y for x, y in pairs), sum(abs(x-y) for x, y in pairs))
        peaks.append(worst)
    mean = Fraction(sum(peaks), len(peaks))
    assert min(peaks) == 4 and mean == Fraction(43, 8)
    print("d=8 pair orders, raw minimum and mean", min(peaks), mean)

    note = Path(__file__).with_name("pairs.md").read_text(encoding="utf-8")
    word = note.split("~~~text\n")[1].split("~~~")[0].replace("\n", "")
    f = [{".": 0, "+": 1, "-": -1}[c] for c in word]
    assert len(f) == 128 and f.count(0) == 16
    assert Counter(map(abs, walsh(f))) == {2: 35, 6: 21, 10: 7, 14: 65}
    f = [x*y for x in f for y in (1, 1, 1, -1)]
    budget = sqrt(1024 * log(4096))
    assert f.count(0) == 64 and peak(f) == 28
    assert peak(x or 1 for x in f) <= peak(f) + f.count(0) == 92 < budget < 93
    assert peak(chi(x & 0x55, x >> 1) for x in range(512)) == 32
    # Finite inequalities used in the exclusion of weights 442 and 443.
    gaps = {(a, c): 5*(484-a*a) - 6*c*c for a in range(2, 23, 4)
            for c in range(0, 23-a, 4)}
    assert {p for p, g in gaps.items() if not g} == {(22, 0), (2, 20)}
    assert min(g for g in gaps.values() if g) == 704
    assert 256*24//704 == 8 and 128*(1 + sqrt(128)/16) + 4 < 232
    print("d=1024 resolved pairs, worst odd peak", 512 - f.count(0), 64 + peak(f))


def swap():
    for changed in (False, True):
        labels = list(range(16))
        if changed:
            labels[0], labels[1] = labels[1], labels[0]
        contrasts = []
        for p in range(16):
            row = [chi(p, j) for j in labels]
            for i in range(16):
                if p == i >> 2 or (p in (4, 8) and not p & i):
                    assert row[i] == chi(p, i)
            assert abs(sum(x*chi(i >> 2, i) for i, x in enumerate(row))) == 4
            for t in (1, 2):
                y = sum(chi(t, j)*row[r+j]*row[r+4+j] for r in (0, 8) for j in range(4))
                assert y == (2*(chi(p, 5)-chi(p, 4)) if changed and t == 2 else 0)
                if t == 2:
                    contrasts.append(abs(y))
        assert contrasts.count(4) == 8*changed
    print("d=16 swapped labels, |8Y| for j1", dict(Counter(contrasts)), "j2 all zero")


def permutation_score():
    d, n, b = 1024, 8, 16
    lam = sqrt(2*log(4*d))
    cells = defaultdict(list)
    common = []
    for i in range(d):
        a, low = divmod(i, n*b)
        common.append(chi(a, low//b))
        cells[a, common[-1]].append(i)
    quarter = [-s if i % b < b//4 else s for i, s in enumerate(common)]
    assert Counter(map(abs, walsh(common))) == {128: 64, 0: 960} and 4 < lam
    assert Counter(map(abs, walsh(quarter))) == {64: 256, 0: 768}
    rng = Random(0)
    signs = rng.choices((-1, 1), k=d)
    for q in (0, 67):
        fixed = set(rng.sample(range(d), q))
        labels = list(range(d))
        for cell in cells.values():
            free = [i for i in cell if i not in fixed]
            for i, j in zip(sorted(free, key=signs.__getitem__), free):
                labels[i] = j
        assert sorted(labels) == list(range(d)) and all(labels[i] == i for i in fixed)
        v = [0]*d
        for i, j in enumerate(labels):
            assert i//(n*b) == j//(n*b) and common[i] == common[j]
            v[j] = signs[i]
        w = walsh(v)
        energy = sum(z*z for z in w[::b])
        assert energy == (d//b)*sum(sum(v[i:i+b])**2 for i in range(0, d, b))
        assert energy >= d*(d - 2*n*b - 4*q)
        omega = 1 - 2/n - 4*q/d
        bound = 1 + (cosh(lam*sqrt(b*omega))-1)/b
        assert fsum(cosh(lam*z/sqrt(d)) for z in w) >= d*bound
        if not q:
            lower = bound/cosh(lam/sqrt(d))**d
            assert lower > 4
            print(f"d=1024 permutation score lower bound {lower:.6f}")


def grid_score():
    d = 1024
    lam = sqrt(2*log(4*d))
    r = int(lam**2) + 1
    t = 1 << (r-1).bit_length()
    n, theta = d//t, lam/sqrt(r)
    assert (r, t) == (17, 32) and (r-2)/sqrt(r) < lam < sqrt(r)
    assert min(map(peak, product((-1, 1), repeat=4))) == 2
    # Pack each full grid row as t blocks of n sign bits, 1 for negative.
    blocks = [sum((chi(y, j) < 0) << j for j in range(n)) for y in range(n)]
    signs = [1, 1, 1, -1] + Random(1).choices((-1, 1), k=r-4)
    for q in (0, 67):
        # Fix q distinct private signs at +1. Align the rest at a=0.
        fixed = set(Random(2).sample(list(product(range(n), range(4, r))), q))
        sums, products, words = [], [], []
        for y in range(n):
            free = [b for b in range(4, r) if (y, b) not in fixed]
            aligned = 1 if sum(signs[b] for b in range(r) if b not in free) >= 0 else -1
            epsilon = [aligned*signs[b] if b in free else 1 for b in range(t)]
            for a in range(t):
                word = sum((blocks[y] ^ ((1 << n)-1 if chi(a, b)*e < 0 else 0)) << (n*b)
                           for b, e in enumerate(epsilon))
                assert all((word ^ v).bit_count() == d//2 for v in words)
                words.append(word)
                row = [s*(-1)**((word >> (n*b)) & 1) for b, s in enumerate(signs)]
                assert abs(sum(row[:4])) == 2
                assert a or abs(sum(row)) >= len(free)
                sums.append(sum(row))
                for orientation in (-1, 1):
                    products.append(prod(1 + orientation*tanh(theta)*x for x in row))
        assert max(map(abs, sums)) <= r-2
        score = fsum(cosh(theta*z) for z in sums)/(d*cosh(theta)**r)
        assert isclose(score, fsum(products)/(2*d), rel_tol=1e-12)
        lower = cosh(theta*(r-4-q/n))/(t*cosh(theta)**r)
        assert score >= lower
        if not q:
            assert max(map(abs, sums)) == r-2 and lower > 4
            print(f"d=1024 unrestricted score lower bound {lower:.6f}")


def cores():
    # Eight three-bit strings. Each bit of a reply set denotes a valid output.
    replies = [1, 2, 4, 3, 5, 6, 1, 7]
    families = range(1 << len(replies))
    queries = [sum(1 << i for i in range(8) if i & bit) for bit in (1, 2, 4)]
    depth = [0]*len(families)
    for g in families:
        common = 7
        for i, options in enumerate(replies):
            if g >> i & 1:
                common &= options
        if not common:
            depth[g] = 1 + min(max(depth[g & x], depth[g & ~x])
                               for x in queries if g & x and g & ~x)
    for q in range(max(depth)+1):
        core = [0]*len(families)
        for g in families:
            sub = [g ^ (1 << i) for i in range(8) if g >> i & 1]
            for h in sub:
                core[g] |= core[h]
            if depth[g] > q and all(depth[h] <= q for h in sub):
                core[g] = g
            assert bool(core[g]) == (depth[g] > q)
            if depth[g] > q:
                assert depth[core[g]] == depth[g]
            assert core[core[g]] == core[g]
            assert all(core[h] & ~core[g] == 0 for h in sub)
            if q:
                assert zero[core[g]] == core[g]
        if not q:
            zero = core
    print("active cores, subfamilies and maximum depth", len(families), max(depth))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_pairs()
    swap()
    permutation_score()
    grid_score()
    cores()
