"""Exact, checked dual arrangements. No reader-side access to the build rows."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

S = 1 << 27


def solve(equations):
    """Exact square system, with augmented column. Return None if singular."""
    a = [list(map(F, row)) for row in equations]
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return None
        a[pivot], a[j] = a[j], a[pivot]
        scale = a[j][j]
        a[j] = [v/scale for v in a[j]]
        for i in range(len(a)):
            if i != j and a[i][j]:
                multiple = a[i][j]
                a[i] = [v-multiple*w for v, w in zip(a[i], a[j])]
    return tuple(row[-1] for row in a)


def vertices(sample):
    d = len(sample[0])+1
    planes = [k+(-1, 0) for k in sample]
    for i in range(d):
        normal = tuple(int(i == t) for t in range(d))
        planes.extend((normal+(-1,), normal+(1,)))
    result = set()
    for equations in combinations(planes, d):
        point = solve(equations)
        if point is not None and max(map(abs, point)) <= 1:
            result.add(point)
    return tuple(sorted(result))


def sign(k, z):
    x = sum(a*b for a, b in zip(k, z))-z[-1]
    return int(x > 0)-int(x < 0)


def attempt(hist, sample):
    """hist maps reduced key tuples to exact multiplicities."""
    sample = tuple(sorted(set(sample)))
    pts = vertices(sample)
    sig = {k: tuple(sign(k, z) for z in pts) for k in hist}
    scale = 2*comb(len(pts[0])+1, 2)
    n = sum(hist.values())
    for i, j in combinations(range(len(pts)), 2):
        def separates(k):
            return sig[k][i]*sig[k][j] < 0
        if any(map(separates, sample)):
            continue
        if scale*sum(count for k, count in hist.items() if separates(k)) > n:
            return None
    return sample, pts, sig


def certificate(keys, bits, meter):
    """Try ordered quantiles, then the bounded construction in the proof."""
    from collections import Counter

    hist = Counter(keys)
    ordered = sorted(keys)
    for number in (7, 17, 37):
        trial = tuple(ordered[(i*len(keys))//(number+1)] for i in range(1, number+1))
        meter["checks"] += 1
        answer = attempt(hist, trial)
        if answer is not None:
            return answer
    n = len(keys)
    width = (n-1).bit_length()
    for _ in range(4*(S+1)*width):
        chosen = set()
        for _ in range(S):
            for _ in range((2*S-1).bit_length()):
                meter["writer_bits"] += width
                i = bits(width)
                if i < n:
                    chosen.add(keys[i])
                    break
            else:
                break
        else:
            meter["checks"] += 1
            answer = attempt(hist, tuple(chosen))
            if answer is not None:
                return answer
    # Odometer over distinct keys avoids allocating a cartesian product.
    # Enumerating their tuples includes all possible sampled planes.
    distinct = tuple(hist)
    for chosen in product(distinct, repeat=S):
        meter["checks"] += 1
        answer = attempt(hist, chosen)
        if answer is not None:
            return answer
    raise AssertionError("sampling lemma violated")


def witness(q, threshold, sample, pts):
    """Find a simplex of the correct *closed* cell on a cube face."""
    raw = tuple(2*x for x in q)+(2*threshold-1,)
    den = max(map(abs, raw))
    target = tuple(F(x, den) for x in raw)
    axis = next(i for i, x in enumerate(raw) if abs(x) == den)
    labels = tuple(sign(k, target) for k in sample)
    assert all(labels)
    eligible = [i for i, z in enumerate(pts) if z[axis] == target[axis] and
                all(sign(k, z)*v >= 0 for k, v in zip(sample, labels))]
    if len(target) == 2:
        j = 1-axis
        lo = min(eligible, key=lambda i: pts[i][j])
        hi = max(eligible, key=lambda i: pts[i][j])
        assert pts[lo][j] <= target[j] <= pts[hi][j]
        if pts[lo][j] == target[j]:
            return (lo,)
        if pts[hi][j] == target[j]:
            return (hi,)
        return (lo, hi)
    # On one signed cube face, affine independence implies linear
    # independence and the face equation enforces a coefficient sum of one.
    dim = len(target)
    for n in range(1, min(len(eligible), dim)+1):
        for indices in combinations(eligible, n):
            equations = [tuple(pts[i][j] for i in indices)+(target[j],) for j in range(dim)]
            for rows in combinations(equations, n):
                weights = solve(rows)
                if weights is None or min(weights) <= 0 or sum(weights) != 1:
                    continue
                if all(sum(a*b for a, b in zip(row, weights)) == row[-1] for row in equations):
                    return indices
    raise AssertionError("no enclosing simplex in sample cell")
