"""Run python3 -B artifacts/hs-pair/affine.py (Python 3.10+).

Dense finite checks only. The switched examples supply the candidate row
action, regular columns and holes. No fast discovery or signing is simulated.
"""

from itertools import combinations
from math import comb


# Input integers from the supplied 3-HS-four-checks.py, bit j = negative sign.
BASE = [
    0, 3284375910, 276769206, 1205761042, 3518554740, 993155166,
    3901679758, 3073279202, 2657680644, 1960986414, 869020620, 1160084716,
    1855458804, 2215819230, 3799306680, 3050671132, 3736539780, 2313572304,
    1381748424, 3100734690, 776462964, 2031533856, 2729131576, 1768527510,
    3695975034, 2333951790, 3984269640, 267430570, 616422210, 1520805210,
    495702456, 4144065426,
]


def dephase(rows):
    """Use row 1 and column 1 as anchors."""
    full = (1 << len(rows))-1
    return [v ^ full*((v >> 1) & 1) for v in (x ^ rows[1] for x in rows)]


def validate(rows):
    n = len(rows)
    assert all(0 <= x < 1 << n for x in rows)
    assert all((x ^ y).bit_count() == n//2 for x, y in combinations(rows, 2))


def flat_counts(points):
    # Every next flat splits into a flat and a disjoint translate of it.
    S = set(points)
    assert 0 in S and {a for a in S if all(x ^ a in S for x in S)} == {0}
    flats = {frozenset([x]) for x in S}
    counts = []
    while flats:
        counts.append(len(flats))
        larger = set()
        for F in flats:
            a = min(F)
            for b in S-F:
                other = {x ^ a ^ b for x in F}
                if other <= S:
                    larger.add(F | other)
        flats = larger
    return counts


def control():
    validate(BASE)
    assert BASE[0] == 0 and all(x % 2 == 0 for x in BASE)
    cols = [sum(((x >> j) & 1) << i for i, x in enumerate(BASE)) for j in range(32)]
    for axis, points, k, counts in [
        ("rows", BASE, 3, [32, 496, 180, 3]),
        ("columns", cols, 6, [32, 496, 120]),
    ]:
        weights = []
        for X in (points, dephase(points)):
            assert flat_counts(X) == counts
            weights.append((X[0] ^ X[1] ^ X[2] ^ X[k]).bit_count())
        assert weights == [12, 20]
        print(axis, "periods {0}, flats by increasing dimension", counts, "XOR weights", weights)


def pivots(vectors):
    """Indices of a greedy binary basis, with each vector stored as an integer."""
    basis = {}
    for i, v in enumerate(vectors):
        while v:
            k = v.bit_length()
            if k not in basis:
                basis[k] = v
                yield i
                break
            v ^= basis[k]


def test_rows(rows, regular, E, degree):
    # Dense substitute for finding a spanning sample of regular columns.
    columns = [sum(((x >> j) & 1) << y for y, x in enumerate(rows)) for j in regular]
    sample = list(pivots(columns))
    masks = [m for m in range(1 << len(sample)) if m.bit_count() <= degree]
    features = []
    for x in rows:
        u = sum(((x >> regular[i]) & 1) << k for k, i in enumerate(sample))
        features.append(sum(1 << i for i, m in enumerate(masks) if u & m == m))
    tests = list(pivots(features))

    # Adjoining all indicators of E-row classes must not increase GF(2) rank.
    classes = {v: i for i, v in enumerate(sorted(set(E)))}
    augmented = [f | (1 << (len(masks)+classes[v])) for f, v in zip(features, E)]
    assert len(list(pivots(augmented))) == len(tests)
    return tests


def sign(k):
    return 1-2*(k & 1)


def check_action(M, p, holes):
    """Rows have index p*y+a. Predict slopes from the first orbit."""
    n = len(M)//p
    reps = M[::p]
    groups = [[] for _ in range(p)]
    for j in range(len(M)):
        mu = sum(a for a in range(1, p) if a.bit_count() == 1 and (M[a] ^ M[0]) >> j & 1)
        assert all(((M[a] ^ M[0]) >> j & 1) == (a & mu).bit_count() % 2 for a in range(p))
        groups[mu].append(j)

    failures = set()
    sizes = []
    for mu, group in enumerate(groups):
        assert len(group) == n
        regular = [j for j in group if j not in holes]
        mask = sum(1 << j for j in regular)
        h = n-len(regular)
        assert all((M[p*y+a] ^ reps[y]) & mask == mask*((a & mu).bit_count() % 2)
                   for y in range(n) for a in range(p))
        E = [tuple(n*(y == z)-(n-h)+2*((u ^ v) & mask).bit_count()
                   for z, v in enumerate(reps)) for y, u in enumerate(reps)]
        assert all(abs(e) <= h for row in E for e in row)

        # g stores p times the projected column, including off-label projections.
        g = {j: [sum(sign((a & mu).bit_count()+(M[p*y+a] >> j)) for a in range(p))
                 for y in range(n)] for j in holes}
        for v in g.values():
            assert all(sum(e*w for e, w in zip(row, v)) == n*u for row, u in zip(E, v))
        if not h:
            continue

        # Recover E from XOR distance modulo 2^(s-1) via parity of binomials.
        s = (2*h).bit_length()
        modulus = 1 << s
        assert n % modulus == 0
        for y, u in enumerate(reps):
            for z, v in enumerate(reps):
                w = ((u ^ v) & mask).bit_count()
                residue = sum((comb(w, 1 << i) & 1) << i for i in range(s-1))
                assert (h+2*residue) % modulus == E[y][z] % modulus

        tests = test_rows(reps, regular, E, h*(modulus//2-1))
        sizes.append((h, len(tests)))
        for j in holes.intersection(group):
            bad = {y for y, v in enumerate(g[j]) if abs(v) != p}
            assert bool(bad) == bool(bad.intersection(tests))
            if bad:
                assert bad == set(range(1, n, 2))
                failures.add(j)
    print("K", p, "N", n, "(holes, tested rows)", sizes, "failing columns", len(failures))
    return failures


def regular_flats(M, B, p, holes):
    """Check a cover of the untouched columns in block zero and sample each flat."""
    block = range(0, len(M), B)
    cols = {j: sum(((x >> j) & 1) << i for i, x in enumerate(M)) for j in block}
    bits = [j for j in block if j.bit_count() == 1]
    covered = set()
    sample = set()
    for bit in bits:
        if bit in (p//2, p):
            continue
        flat = {j for j in block if (j ^ min(holes)) & bit}
        assert len(flat)*2 == len(block) and flat.isdisjoint(holes)
        origin = min(flat)
        span = {cols[origin]}
        sample.add(origin)
        for step in bits:
            if step != bit:
                sample.add(origin ^ step)
                span |= {x ^ cols[origin] ^ cols[origin ^ step] for x in span}
        assert span == {cols[j] for j in flat}
        covered |= flat
    assert covered == set(block)-holes and sample < covered


def switched(B, t, q):
    # Switch one private block on a column plane and its fixed row pattern.
    # Each untouched column in that block lies on a disjoint half-block flat:
    # fix one bit outside the two varying positions opposite to the plane.
    d, p = B*t, B*q
    holes = {d//2 + a + b for a in (0, p//2) for b in (0, p)}
    mask = sum(1 << j for j in holes)
    M = dephase([sum(((x & j).bit_count() & 1) << j for j in range(d))
                 ^ (mask if x & p and x & (p//2) else 0) for x in range(d)])
    validate(M)
    regular_flats(M, B, p, holes)
    assert check_action(M, p, holes) == holes
    # All shifts look linear on the base orbit. One hole on the next orbit
    # eliminates bit p/2 while retaining the true outer shifts [0,B).
    j = min(holes)
    keep = [a for a in range(p) if not ((M[p+a] ^ M[p] ^ M[a] ^ M[0]) >> j & 1)]
    assert keep == list(range(p//2)) and p//2 >= B
    assert not check_action(M, len(keep), holes)
    assert all(M[x ^ a] ^ M[x] == M[a] ^ M[0] for x in range(d) for a in keep)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    control()
    for case in [(2, 32, 2), (2, 64, 4), (2, 256, 2)]:
        switched(*case)
