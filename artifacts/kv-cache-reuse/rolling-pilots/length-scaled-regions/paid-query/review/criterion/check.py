"""A small independent published oracle for the 128-coordinate BF16 head."""
from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import struct
import sys

import numpy as np

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
from bucket import head

getcontext().prec = 110
C = 0x7f7f                         # Largest positive finite BF16
H = 1 << 263
Z = (0,)*128


def unit(w):
    # Exact widening of the input word, independent of bucket.units.
    a, b = struct.unpack("<f", struct.pack("<I", int(w) << 16))[0].as_integer_ratio()
    return (a << 133)//b


def rounded(a, b):
    # a/b measured in BF16 units. Round a scaled significand, bypassing rank search.
    target = Fraction(abs(a) << 16, b)
    shift = max(0, (target.numerator//target.denominator).bit_length()-24)
    rank = (shift << 23) + round(target/(1 << shift))
    return rank | (1 << 31) if rank and a < 0 else rank


def sign(x):
    return int(x > 0) - int(x < 0)


def publish(zeros, include_middle=False):
    """Eight rows with one variable and one enormous common key coordinate."""
    r, s = unit(0x3e00), unit(C)   # 1/8, max
    labels = (-r, 0, r) if include_middle else (-r, r)
    keys = (-r,)*3 + (0,)*zeros + (r,)*(5-zeros)
    # V = +/- (1, smallest positive, largest finite, 0, ...).
    scale = tuple(map(unit, (0x3f80, 1, C))) + Z[3:]
    values = tuple(scale if k > 0 else tuple(-x for x in scale) for k in keys)
    # Homogeneous coordinates of the corners, two planes' crossings with
    # the horizontal faces, and their common intersection. No stored raw rows.
    points = [(x, y, 1) for x, y in product((-1, 1), repeat=2)]
    points += [(x, y*r, r) for x, y in product((-1, 1), repeat=2)]
    if include_middle:
        points.extend([(-1, 0, 1), (1, 0, 1)])
    points.append((0, 0, 1))
    sig = {k: tuple(sign(k*x-y) for x, y, _ in points) for k in set(keys)}
    violations = []
    for i, j in combinations(range(len(points)), 2):
        def cut(k):
            return sig[k][i]*sig[k][j] < 0
        if not any(cut(k) for k in labels) and 6*sum(cut(k) for k in keys) > 8:
            violations.append((i, j))
    if violations:
        return None
    # Child keys are stored as the common-coordinate metadata of terminal nodes.
    children = []
    for k in sorted(set(keys)):
        group = [v for u, v in zip(keys, values) if k == u]
        children.append((sig[k], len(group), tuple(map(sum, zip(*group))), k))
    publication = s, labels, points, children
    return publication, (keys, values)


def run(publication, a, b):
    """Find the correct segment on a signed cube face and aggregate."""
    common, labels, pts, children = publication
    log = []

    def ge(q, threshold):
        u, v = 2*q[0], 2*(threshold-common*q[1])-1
        den = max(abs(u), abs(v))
        axis = int(abs(v) > abs(u))
        face = (u, v)[axis]
        allowed = [i for i, (x, y, d) in enumerate(pts)
                   if (x, y)[axis]*den == face*d and
                   all((k*u-v)*(k*x-y) >= 0 for k in labels)]
        def edge(i):
            return Fraction(pts[i][1-axis], pts[i][-1])
        lo, hi = min(allowed, key=edge), max(allowed, key=edge)
        t = Fraction((u, v)[1-axis], den)
        assert edge(lo) <= t <= edge(hi)
        if edge(lo) == t:
            hi = lo
        if edge(hi) == t:
            lo = hi
        count, sums, mixed = 0, [0]*3, 0
        for signs, amount, total, terminal in children:
            x, y = signs[lo], signs[hi]
            assert x or y
            if x*y < 0:
                mixed += amount
                take = terminal*q[0]+common*q[1] >= threshold
            else:
                take = max(x, y) > 0
            if take:
                count += amount
                for j in range(3):
                    sums[j] += total[j]
        assert mixed <= 1
        log.append((threshold, count, tuple(sums), mixed))
        return count, tuple(sums)+Z[3:]

    words = np.array((a, b)+Z[2:], dtype="<u2")
    answer, receipt = head(8, words, ge)
    return answer.view("<u4").tolist(), receipt, log


def audit(rows, a, b, answer, receipt, log):
    # The raw population enters only here after the call is over.
    keys, vs = rows
    dots = [unit(a)*k + unit(b)*unit(C) for k in keys]
    top = max(dots)
    assert int(receipt["maximum"]) == top
    assert len(log) == receipt["calls"] <= 530+96*28
    for t, count, total, _ in log:
        keep = [v for d, v in zip(dots, vs) if d >= t]
        assert count == len(keep)
        assert total == tuple(sum(v[j] for v in keep) for j in range(3))
    bins = [(top-d)//H for d in dots]
    assert all(t == top-(j+1)*H+1 for j, (t, *_) in enumerate(log[530:]))
    assert receipt["tail"] == sum(j >= 96*28 for j in bins)
    coeff = {}
    for j, count, raw in receipt["bins"]:
        assert bins.count(j) == count
        expected = (-(Dec(j+1)/(8*Dec(128).sqrt()))).exp()
        assert 0 <= expected*(1 << 28)-raw <= 2
        coeff[j] = raw
    assert sorted(coeff) == sorted({j for j in bins if j < 96*28})
    cs = [coeff.get(j, 0) for j in bins]
    assert sum(cs) == int(receipt["weighted_count"], 16)
    assert answer == [rounded(sum(c*v[i] for c, v in zip(cs, vs)), sum(cs)) for i in range(128)]
    w = [(Dec(d-top)/(Dec(1 << 266)*Dec(128).sqrt())).exp() for d in dots]
    norm2 = sum(ww*sum(x*x for x in v) for ww, v in zip(w, vs))/sum(w)
    err2 = 0
    for i in range(3):
        actual = struct.unpack("<f", struct.pack("<I", answer[i]))[0]
        mean = sum(ww*v[i] for ww, v in zip(w, vs))/sum(w)
        err2 += (Dec(actual)*(1 << 133)-mean)**2
    ratio = (err2/norm2).sqrt()
    assert ratio < Dec("0.036")
    print(f"{a:04x}/{b:04x} calls {len(log)} mixed {sum(r[3] for r in log)} "
          f"tail {receipt['tail']} first {answer[0]:08x} relative {ratio:.9E}")


def corner_cases():
    # 2^17 equal keys, one smallest positive value in the first coordinate.
    n = 1 << 17
    for units in (0, 1, -1):
        def ge(q, threshold):
            return (n, (units,)+Z[1:]) if threshold <= 0 else (0, Z)
        x, receipt = head(n, np.zeros(128, "<u2"), ge)
        assert receipt["calls"] == 531 and not x.view("<u4").any()
    print("Zero RMS and both signed halfway means passed.")


if __name__ == "__main__":
    assert publish(2) is None
    index, raw = publish(1)
    alternative, other = publish(1, include_middle=True)
    assert raw == other and len(index[2]) == 9 and len(alternative[2]) == 11
    checks = mixed = 0
    cases = [(0, 0), (1, C), (0x3eff, C), (0x3f00, C), (0x3f7f, C),
             (0x3f80, C), (0x3f81, C), (0xbf80, C | 0x8000), (0x4580, C)]
    for a, b in cases:
        one = run(index, a, b)
        two = run(alternative, a, b)
        audit(raw, a, b, *one)
        assert one[:2] == two[:2]
        assert [x[:3] for x in one[2]] == [x[:3] for x in two[2]]
        assert all(x[-1] == 0 for x in two[2])
        if a == 0x3f80:
            threshold, _, _, row_count = one[2][530]
            assert threshold == 1 + unit(C)**2 and row_count == 1
        checks += len(one[2])
        mixed += sum(x[-1] for x in one[2])
    print(f"{checks} matched replies per tree, {mixed} versus zero terminal probes.")
    corner_cases()
