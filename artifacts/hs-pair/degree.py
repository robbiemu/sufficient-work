"""Small exact checks on (1) of swap.md. Bit v of f encodes D(v) = (-1)^f(v)."""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def bit(f, v):
    return f >> v & 1


def w(a, v):
    return 1 - 2 * ((a & v).bit_count() % 2)


def walsh(f, r):
    return [sum(w(a, v) * (1 - 2 * bit(f, v)) for v in range(r)) for a in range(r)]


def support(f, r):
    return r - walsh(f, r).count(0)


def first(mask):
    return (mask & -mask).bit_length() - 1


def split(f, r):
    """Clear one hyperbolic pair at a time. Alternate which phase receives it."""
    def polar(u):
        return sum((bit(f, 0) ^ bit(f, u) ^ bit(f, v) ^ bit(f, u ^ v)) << v
                   for v in range(r))

    phase = pairs = 0
    for i in range(r.bit_length() - 1):
        x = polar(1 << i)
        if x:
            term = x & polar(first(x))
            f ^= term
            if pairs % 2 == 0:
                phase ^= term
            pairs += 1
    assert support(f, r) == 1
    return phase


def fibers(s, r):
    groups = {}
    for v in range(r):
        key = tuple(w(a, v) for a in s)
        groups[key] = groups.get(key, 0) | (1 << v)
    return list(groups.values())


def projections(ell, r):
    spaces = set()
    for basis in combinations(range(1, r), ell):
        s = {0}
        for a in basis:
            s |= {a ^ b for b in s}
        if len(s) == 1 << ell:
            spaces.add(tuple(sorted(s)))
    for s in spaces:
        cells = fibers(s, r)
        yield [c ^ cells[0] for c in cells[1:]]


def exhaustive(k):
    r = 1 << k
    words = range(1 << r)
    # The ANF coefficient at u is parity on the coordinate flat v subset u.
    flats = sorted(((u.bit_count(), sum(1 << v for v in range(r) if v & u == v))
                    for u in range(1, r)), reverse=True)
    degrees = [next((h for h, c in flats if (f & c).bit_count() % 2), 0) for f in words]
    sizes = [support(f, r) for f in words]
    for f, h in enumerate(degrees):
        if h >= 2:
            assert sizes[f] >= 1 << h
            if k <= 3:
                assert all(max(sizes[g], sizes[g ^ f]) >= 1 << h for g in words)
        if h <= 2:
            g = split(f, r)
            assert sizes[g] * sizes[f ^ g] == sizes[f]
            assert max(sizes[g], sizes[f ^ g]) ** 2 <= 4 * r
    char = sum((v & 1) << v for v in range(r))
    assert degrees[char] == sizes[char] == sizes[0] == 1  # degree one exception

    rates = []
    for ell in range(1, k + 1):
        tests = list(projections(ell, r))
        full_rank = Fraction(prod(r - (1 << i) for i in range(ell)), r ** ell)
        least = len(tests)
        for f, h in enumerate(degrees):
            hits = sum(any((f & c).bit_count() % 2 for c in t) for t in tests)
            assert (hits > 0) == (h >= k - ell + 1)
            if hits:
                least = min(least, hits)
        rates.append(full_rank * least / len(tests))
        assert rates[-1] >= Fraction(1, 4)
    print("k", k, "words", len(words), "quadratics", sum(h <= 2 for h in degrees),
          "min full-rank hit rates (iid rows)", *rates)


def average(name, columns, r, s):
    """Try every requested parity pattern, checking the linear map before the mask."""
    cells = fibers(s, r)
    choices = [{(c & f).bit_count() % 2: first(c) for c in cells} for f in columns]
    active = [j for j, t in enumerate(choices) if len(t) == 2]
    reps = {min(a ^ u for u in s) for a in range(r)}
    for target in product(*choices):
        for j, f in enumerate(columns):
            t = choices[j][target[j]]
            for a, y in product(reps, range(len(columns))):
                # Private W_n[y,j] with column sign W_r[a',t] in slot a' of a+S.
                total = 0
                for v in range(r):
                    coef = sum(w(a ^ u, v) * w(y, j) * w(a ^ u, t) * bit(f, v)
                               for u in s)
                    keep = all(w(u, v ^ t) == 1 for u in s)
                    assert coef == len(s) * keep * w(y, j) * w(a, v ^ t) * bit(f, v)
                    total += coef * w(v, j + 1)
                assert total % (2 * len(s)) == len(s) * target[j]
    print(name, "selectable columns", active, "patterns", 1 << len(active))
    return active


def examples():
    r, s = 8, range(4)
    original = [sum(((j.bit_count() % 2) ^ bit(v, j % 2)) << v
                    for v in range(r)) for j in range(4)]
    edited = [f ^ (3 if j % 2 == 0 else 0) for j, f in enumerate(original)]
    assert average("original", original, r, s) == []
    assert average("swap", edited, r, s) == [0, 2]
    assert average("identical", [edited[0]] * 4, r, s) == list(range(4))
    balanced = [edited[0] ^ (255 * (j.bit_count() % 2)) for j in range(4)]
    assert all(f.bit_count() == 4 for f in balanced)
    assert all(sum(bit(f, v) for f in balanced) == 2 for v in range(r))
    assert average("balanced", balanced, r, s) == list(range(4))
    mixed = [0x01, 0x13, 0xF0, 0x55]
    assert average("non-axis", mixed, r, [0, 3, 5, 6]) == [0, 1]


def shift():
    """One block with polar ranks 0,2,4,6. Minimize weighted energy before A."""
    n, r = 4, 64
    columns = [sum((sum(bit(v, 2*i) * bit(v, 2*i + 1) for i in range(j)) % 2) << v
                   for v in range(r)) for j in range(n)]
    phases = [split(f, r) for f in columns]
    spectra = [[walsh(g ^ (i * f), r) for f, g in zip(columns, phases)] for i in range(2)]
    assert max(r - row.count(0) for bank in spectra for row in bank) == 16
    tests = list(product(range(2), range(r), range(n)))
    weights = [(5*i + 3*a + 7*y) % 11 for i, a, y in tests]
    scores = [sum(h * sum(row[a ^ p] ** 2 for row in spectra[i])
                  for h, (i, a, y) in zip(weights, tests)) for p in range(r)]
    p = scores.index(min(scores))
    assert sum(scores) == r * r * n * sum(weights)

    rows = []
    for i, a, y in tests:
        private = [w(y, j) * w(a, j) for j in range(n)]
        rows.append([private[j] * row[a ^ p] for j, row in enumerate(spectra[i])])
        energy = sum(sum(private[j] * row[a ^ q] * z[j]
                         for j, row in enumerate(spectra[i])) ** 2
                     for q in range(r) for z in product((-1, 1), repeat=n))
        assert energy == r * (1 << n) * r * n
    sums = [0] * len(rows)
    signs = []
    for j in range(n):
        slope = sum(h * x * row[j] for h, x, row in zip(weights, sums, rows))
        z = -1 if slope > 0 else 1
        signs.append(z)
        sums = [x + z * row[j] for x, row in zip(sums, rows)]
    for x, (i, a, y) in zip(sums, tests):
        assert x == sum(w(a, v) * w(y, j) * w(a, j) * w(p, v) * signs[j]
                        * (1 - 2 * bit(phases[j] ^ (i * columns[j]), v))
                        for j in range(n) for v in range(r))
    final = sum(h * x**2 for h, x in zip(weights, sums))
    assert final <= scores[p] <= r * n * sum(weights)
    print("shift", p, "tests", len(rows), "energies", r * n * sum(weights), scores[p], final)


if __name__ == "__main__":
    for dimension in range(1, 5):
        exhaustive(dimension)
    examples()
    shift()
