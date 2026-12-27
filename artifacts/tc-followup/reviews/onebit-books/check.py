"""Exact support inequalities, independent of the manuscript's convex hull code."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod


def paired(m, scaled):
    mass = defaultdict(F)
    p = [F(1, 1 + 2**i) if scaled else F(1, 2) for i in range(m)]
    for bits in product((0, 1), repeat=m):
        mass[sum(bits)] += prod(q if b else 1 - q for q, b in zip(p, bits))
    assert sum(mass[i] for i in range(0, m + 1, 2)) == F(1, 2)
    for deterministic in (False, True):
        rows = []
        for i, q in mass.items():
            z = 1 + F(2**i - 1, 16) if scaled else F(3*m + i, 4*m)
            w = 2*q * (F(1, 8) if i % 2 else F(7, 8))
            flip = F(i % 2) if deterministic else F(1, 8)
            for r, s in product((-1, 1), repeat=2):
                p = w * (flip if s < 0 else 1 - flip) / 2
                if p:
                    rows.append(((r*z, s, z if scaled else F(1)), p))
        assert sum(p for _, p in rows) == 1
        yield rows


def bounded_moments(rows, m):
    # Other entries and spectra are constants or fixed multiples of these.
    atoms = [((x, s, x*s, abs(x)), p) for (x, s, _), p in rows]
    return [sum(p * prod(a[j] for j in monomial) for a, p in atoms)
            for k in range(m)
            for monomial in combinations_with_replacement(range(4), k)]


def candidates(rows, joint, switching):
    # Direct policies on the single book ({-1,1},{1},{1}).
    levels = sorted({y for (_, s, y), _ in rows if s < 0}) if switching else []
    vertices = []
    for t in [0, *levels]:
        rule = {}
        a = b = F()
        for obs, p in rows:
            x, s, y = obs
            u = (1 if x > 0 else -1) * (s if y <= t else 1)
            assert rule.setdefault(obs if joint else x, u) == u
            a += p*(x*s-u)**2
            b += p*(x*y-u)**2
        vertices.append((a, b))
    for (a, b), (c, d), y in zip(vertices, vertices[1:], levels):
        assert d > b and (a-c)*y == d-b
    return vertices, [(1, 0), (0, 1)] + [(y, 1) for y in levels]


def check(rows, joint, switching, nearest=False):
    path, normals = candidates(rows, joint, switching)
    books = [tuple(i-1 for i in range(3) if mask >> i & 1) for mask in range(1, 8)]
    count = 0
    for book in product(books, repeat=3):
        if prod(map(len, book)) > 2:
            continue
        count += 1
        outputs = list(product(*book))
        active = next((i for i in range(3) if len(book[i]) > 1), 0)
        sums = defaultdict(lambda: [[F(), F()] for _ in outputs])
        strict = F()
        for obs, p in rows:
            x, s, y = obs
            cell = sums[obs if joint else obs[active]]
            for j, (u, v, w) in enumerate(outputs):
                cell[j][0] += p*(x*s-u*v)**2
                cell[j][1] += p*(x*y-u*w)**2
            if nearest:
                u, v, _ = (min(b, key=lambda a: abs(a-z)) for b, z in zip(book, obs))
                strict += p*(x*s-u*v)**2
        if nearest:
            assert strict >= path[0][0]
        for h, k in normals:
            lower = sum(min(h*a+k*b for a, b in cell) for cell in sums.values())
            assert lower >= min(h*a+k*b for a, b in path)
    assert count == 108
    return path


if __name__ == "__main__":
    for m, scaled in [(3, False), (6, False), (5, True)]:
        A, B = paired(m, scaled)
        if not scaled:
            moments = bounded_moments(A, m)
            assert moments == bounded_moments(B, m)
            assert len({sum(p*s*abs(x)**m for (x, s, _), p in law)
                        for law in (A, B)}) == 2
            print(f"m={m} bounded mixed moments through {m-1} matched={len(moments)}")
        aj = check(A, True, True)
        al = check(A, False, False, nearest=not scaled)
        bj = check(B, True, True)
        bl = check(B, False, True, nearest=not scaled)
        assert bj == bl and aj[0] == al[0] == bj[0]
        if scaled:
            a, b = al[0]
            for path, gain in [(aj, F(1, 8)), (bj, F(2, 17))]:
                c, d = path[1]
                assert d >= b + F(1, 8) and (a-c)/(8*(d-b)) == gain
            print(f"m={m} scaled 1/16 joint segments A={len(aj)-1} B={len(bj)-1}")
        else:
            d, c = F(m+1, 64*m), F(7, 16)
            assert aj == bj == [(d+c, d), (d, d+c)] and d+c <= F(1, 2)
            print(f"m={m} floor={d} separate gap={al[0][0]-bl[-1][0]} nearest gap=0")
    # Both sign-mass bounds C <= H1 and Q <= H2 are tight.
    edge = [((r*z, s, F(1)), p/2) for r in (-1, 1)
            for z, s, p in [(F(3, 4), -1, F(2, 7)), (F(1), 1, F(5, 7))]]
    for joint in (False, True):
        assert check(edge, joint, True) == [(F(7, 8), F(1, 56)), (F(1, 56), F(7, 8))]
    # The opposite-orientation sufficient condition 2C+Q <= 4 mu is tight.
    edge = [((F(r), s, F(6)), F(4+3*s, 16)) for r, s in product((-1, 1), repeat=2)]
    assert check(edge, True, True) == [(F(1, 2), 25), (0, 28)]
    assert check(edge, False, False) == [(F(1, 2), 25)]
    print("108 installations per law and protocol, equality examples for all three bounds passed")
