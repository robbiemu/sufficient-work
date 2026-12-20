"""Disjoint Walsh switches and the two threshold guarantees in partition.md."""

from fractions import Fraction
from math import isqrt
from random import Random


def chi(x, y):
    return 1 - 2 * ((x & y).bit_count() % 2)


def walsh(values):
    result = list(values)
    step = 1
    while step < len(result):
        for start in range(0, len(result), step * 2):
            for i in range(start, start + step):
                x, y = result[i], result[i + step]
                result[i], result[i + step] = x + y, x - y
        step *= 2
    return result


def switches():
    d = 256
    mask = [chi(i >> 4, i % 16) for i in range(d)]
    assert set(map(abs, walsh(mask))) == {16}
    # Each part fixes two of the four high bits. The chosen label is in the low four.
    rows = [[chi(x, y) for y in range(d)] for x in range(d)]
    cost = 0
    changed = set()
    for tag in range(4):
        part = [y for y in range(d) if (y >> 4) % 4 == tag]
        assert sum(chi(tag, y) * mask[y] for y in part) == 16
        cols = [y for y in part if chi(tag, y) < 0]
        if not cols:
            continue
        assert changed.isdisjoint(cols)
        changed.update(cols)
        direction = {y ^ cols[0] for y in cols}
        affected = [x for x in range(d) if all(chi(x, w) > 0 for w in direction)]
        assert len(affected) * len(cols) == d
        cost += d
        for x in affected:
            for y in cols:
                rows[x][y] *= -1
    packed = [sum((a < 0) << i for i, a in enumerate(row)) for row in rows]
    assert all((a ^ b).bit_count() == d // 2 for j, a in enumerate(packed) for b in packed[:j])
    result = [sum(x * y for x, y in zip(mask, row)) for row in rows]
    assert cost == 768 and result[0] == max(map(abs, result)) == 64
    print("d=256 changed cells=768 all row products checked, peak 16 -> 64")


def split(mask, columns):
    # Work on a square order so the normalization and all thresholds are rational.
    d = len(mask)
    root = isqrt(d)
    assert root**2 == d == 1024
    unscaled = walsh(mask)
    # A conservative upper bound of 5 on the peak is enough for the splitting lemma.
    assert max(map(abs, unscaled)) <= 5 * root
    b = walsh(a if i in columns else 0 for i, a in enumerate(mask))
    assert max(map(abs, b)) <= 5 * root
    # Here epsilon=tau=1/2. Pick whichever orientation has more high labels.
    if sum(x >= root // 2 for x in b) < sum(x <= -root // 2 for x in b):
        b = [-x for x in b]
    high = [x for x in range(d) if b[x] >= root // 2]
    alpha, p = Fraction(len(high), d), Fraction(1, 80)
    assert 1 / (alpha * root) <= Fraction(1, 8)
    mass, good, triple = 0, 0, 0
    for v in range(d):
        overlap = sum(b[x ^ v] >= root // 2 for x in high)
        weak = sum(b[x ^ v] <= root // 4 for x in high)
        mass += overlap
        triple += overlap * sum(b[x ^ v] for x in high)
        if overlap >= alpha**2 * p * d / 4 and weak >= alpha * p * d / 2:
            good += 1
            # Compare the first witness to explicit parity restrictions.
            if good == 1:
                plus, minus = (
                    [a if i in columns and chi(i, v) == sign else 0 for i, a in enumerate(mask)]
                    for sign in (1, -1)
                )
                assert any(plus) and any(minus)
                orig = [x + y for x, y in zip(plus, minus)]
                sign = 1 if walsh(orig) == b else -1
                for u, w in ((plus, 1), (minus, -1)):
                    assert [2 * sign * x for x in walsh(u)] == [
                        b[x] + w * b[x ^ v] for x in range(d)
                    ]
    assert mass == len(high) ** 2
    assert abs(Fraction(triple, len(high) ** 3 * root)) <= 1 / (alpha * root)
    assert good
    return good


if __name__ == "__main__":
    switches()
    rng = Random(301)
    masks = [[chi(x >> 5, x % 32) for x in range(1024)]]
    masks += [[rng.choice((-1, 1)) for _ in range(1024)] for _ in range(4)]
    print("d=1024 valid splitting parities", [split(s, set(range(1024))) for s in masks])
    print("d=1024 one proper half", split(masks[0], set(range(512))))
